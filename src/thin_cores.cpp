#include "thin_cores.h"
#include "worker_pool.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <map>
#include <set>
#include <mutex>
#include <thread>
#include <tuple>

#include "envflags.h"
#include "kmer.h"
#include "weak_kmer.h"
#include "steady_sort.h"

namespace ts {
namespace thinp {

using weakk::kWrongJoinLoss;
using weakk::maxFalse;
using weakk::poissonUpper;

namespace {

// Chance of n or more events where `mean` are expected.
double poissonAtLeast(int n, double mean) {
    if (n <= 0) return 1.0;
    if (!(mean > 0)) return 0.0;
    double term = -mean, below = 0;
    for (int i = 0; i < n; ++i) {
        if (i > 0) term += std::log(mean) - std::log(static_cast<double>(i));
        below += std::exp(term);
    }
    return std::max(0.0, 1.0 - below);
}

constexpr int kSeed = 31;        // word that places a read; also the least sequence of its own an arm must have
constexpr int kArmWord = 21;     // shortest shared end looked up; chance decides whether it is enough
constexpr int kReach = 2000;     // no fragment is longer (see thin_pairs.cpp)

template <typename Fn>
void parallel(int threads, Fn&& fn) {
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(fn, t);
    fn(0);
    for (auto& th : pool) th.join();
}

uint64_t mix(uint64_t x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ULL; x ^= x >> 29; return x; }

std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'N' ? 'N' : codeBase(3 - baseCode(c));
    return r;
}

// Chance that a word like the last `n` bases stands at one given place, from the bases it is made of: a
// stretch of one base is no evidence at all.
double chanceOf(const std::string& s, size_t from, size_t n) {
    double count[4] = {0, 0, 0, 0}, log = 0;
    for (size_t p = from; p < from + n; ++p) { const int c = baseCode(s[p]); if (c >= 0) ++count[c]; }
    for (double c : count) if (c > 0) log += c * std::log(c / static_cast<double>(n));
    return std::exp(log);
}

// Pieces of a record between gaps.
std::vector<std::pair<uint32_t, uint32_t>> piecesOf(const std::string& s) {
    std::vector<std::pair<uint32_t, uint32_t>> out;
    size_t p = 0;
    while (p < s.size()) {
        if (baseCode(s[p]) < 0) { ++p; continue; }
        size_t e = p;
        while (e < s.size() && baseCode(s[e]) >= 0) ++e;
        out.push_back({static_cast<uint32_t>(p), static_cast<uint32_t>(e)});
        p = e;
    }
    return out;
}

template <typename Fn>
void eachWord(const std::string& s, int k, Fn&& fn) {   // fn(code, start), forward strand
    const uint64_t mask = k == 32 ? ~uint64_t{0} : (uint64_t{1} << (2 * k)) - 1;
    uint64_t x = 0;
    int run = 0;
    for (size_t p = 0; p < s.size(); ++p) {
        const int c = baseCode(s[p]);
        if (c < 0) { run = 0; x = 0; continue; }
        x = ((x << 2) | static_cast<uint64_t>(c)) & mask;
        if (++run >= k) fn(x, p + 1 - static_cast<size_t>(k));
    }
}

}  // namespace

std::vector<Arm> findArms(const std::vector<std::string>& records) {
    struct End { uint64_t word; uint32_t record, piece; bool right; std::string text; };   // text: the piece, read towards the end
    std::vector<End> ends;
    size_t total = 0;
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> pieces;
    for (size_t r = 0; r < records.size(); ++r) {
        pieces.push_back(piecesOf(records[r]));
        for (size_t q = 0; q < pieces[r].size(); ++q) {
            const auto [a, b] = pieces[r][q];
            total += b - a;
            if (b - a < static_cast<uint32_t>(kArmWord + kSeed)) continue;
            const size_t most = std::min<size_t>(b - a, 4 * kReach);
            for (int right = 0; right < 2; ++right) {
                End e{0, static_cast<uint32_t>(r), static_cast<uint32_t>(q), right == 1, right ? records[r].substr(b - most, most) : revcomp(records[r].substr(a, most))};
                eachWord(e.text.substr(e.text.size() - kArmWord), kArmWord, [&](uint64_t x, size_t) { e.word = x; });
                ends.push_back(std::move(e));
            }
        }
    }
    ::steady::sort(ends.begin(), ends.end(), [](const End& a, const End& b) { return a.word != b.word ? a.word < b.word : a.record != b.record ? a.record < b.record : a.piece != b.piece ? a.piece < b.piece : a.right < b.right; });
    std::vector<uint64_t> filter(size_t{1} << 14, 0);
    for (const End& e : ends) { const uint64_t h = mix(e.word) >> 20; filter[(h >> 6) & 0x3FFF] |= uint64_t{1} << (h & 63); }

    std::vector<Arm> out;
    for (size_t r = 0; r < records.size(); ++r) {
        for (int strand = 0; strand < 2; ++strand) {
            const std::string t = strand ? revcomp(records[r]) : records[r];
            eachWord(t, kArmWord, [&](uint64_t x, size_t at) {
                const uint64_t h = mix(x) >> 20;
                if (!((filter[(h >> 6) & 0x3FFF] >> (h & 63)) & 1)) return;
                for (auto it = std::lower_bound(ends.begin(), ends.end(), x, [](const End& e, uint64_t y) { return e.word < y; }); it != ends.end() && it->word == x; ++it) {
                    const std::string& u = it->text;
                    size_t shared = kArmWord;
                    while (shared < u.size() && at + kArmWord > shared && t[at + kArmWord - shared - 1] == u[u.size() - shared - 1]) ++shared;
                    // The arm needs sequence of its own, and the record has to go on where the arm stops and
                    // to come from somewhere else than the arm.
                    if (u.size() < shared + static_cast<size_t>(kSeed)) continue;
                    const size_t begin = at + kArmWord - shared;
                    if (at + kArmWord >= t.size() || baseCode(t[at + kArmWord]) < 0) continue;
                    bool flank = begin >= static_cast<size_t>(kSeed);   // too short to place a read there: no way in
                    for (size_t p = 1; flank && p <= static_cast<size_t>(kSeed); ++p) flank = baseCode(t[begin - p]) >= 0;
                    if (!flank) continue;
                    if (2.0 * static_cast<double>(total) * chanceOf(u, u.size() - shared, shared) > maxFalse()) continue;
                    Arm a;
                    a.record = static_cast<uint32_t>(r);
                    a.leaves = strand == 1;
                    a.edge = static_cast<uint32_t>(strand ? t.size() - begin : begin);
                    a.from = it->record;
                    a.fromEnd = it->right;
                    a.pieceFrom = pieces[it->record][it->piece].first;
                    a.pieceTo = pieces[it->record][it->piece].second;
                    a.shared = static_cast<uint32_t>(shared);
                    out.push_back(a);
                }
            });
        }
    }
    ::steady::sort(out.begin(), out.end(), [](const Arm& a, const Arm& b) {
        return a.record != b.record ? a.record < b.record : a.edge != b.edge ? a.edge < b.edge : a.leaves != b.leaves ? a.leaves > b.leaves
             : a.from != b.from ? a.from < b.from : a.pieceFrom != b.pieceFrom ? a.pieceFrom < b.pieceFrom : a.fromEnd != b.fromEnd ? a.fromEnd < b.fromEnd : a.shared < b.shared; });
    return out;
}

std::vector<Core> coresOf(const std::vector<Arm>& arms, const std::vector<std::string>& records) {
    std::vector<Core> out;
    for (size_t first = 0; first < arms.size();) {
        size_t end = first;
        while (end < arms.size() && arms[end].record == arms[first].record) ++end;
        const std::string& s = records[arms[first].record];
        // Ways in and out like brackets: the last way in meets the first way out behind it, and a stretch
        // inside another one is asked first. At one edge the ways out come first (findArms): a stretch has bases.
        std::vector<uint32_t> open;
        for (size_t i = first; i < end;) {
            size_t j = i;
            while (j < end && arms[j].edge == arms[i].edge && arms[j].leaves == arms[i].leaves) ++j;
            if (!arms[i].leaves) open.push_back(arms[i].edge);
            else if (!open.empty()) {
                Core c;
                c.record = arms[i].record; c.from = open.back(); c.to = arms[i].edge;
                open.pop_back();
                std::set<std::tuple<uint32_t, uint32_t, bool>> in, away;   // contig, piece between gaps, the end of it that meets the stretch
                bool whole = c.from < c.to;
                for (uint32_t p = c.from; p < c.to && whole; ++p) whole = baseCode(s[p]) >= 0;
                for (size_t q = first; q < end; ++q) {
                    if (!arms[q].leaves && arms[q].edge == c.from) { in.insert({arms[q].from, arms[q].pieceFrom, arms[q].fromEnd}); c.in.push_back(arms[q].from); c.sharedIn = std::max(c.sharedIn, arms[q].shared); }
                    if (arms[q].leaves && arms[q].edge == c.to) { away.insert({arms[q].from, arms[q].pieceFrom, !arms[q].fromEnd}); c.out.push_back(arms[q].from); c.sharedOut = std::max(c.sharedOut, arms[q].shared); }
                }
                for (auto* v : {&c.in, &c.out}) { ::steady::sort(v->begin(), v->end()); v->erase(std::unique(v->begin(), v->end()), v->end()); }
                c.loop = in.size() == 1 && in == away;
                if (whole) out.push_back(std::move(c));
            }
            i = j;
        }
        first = end;
    }
    return out;
}

double wiringLogOdds(int across, int rival, double reads, double bases, double perRead, double stray) {
    stray = std::min(1.0, std::max(1e-9, stray));
    // Molecules to the other arms. That a third place has that wiring too is always possible, so they never
    // speak more strongly against the contig than the loss allows.
    auto against = [](double x) { return -std::log((1.0 - maxFalse()) * std::exp(-x) + maxFalse()); };
    if (bases <= 0 || perRead <= 0) return rival > 0 ? -against(rival * std::log(1.0 / stray)) : 0.0;
    const double a = reads + 0.5;                       // Gamma(reads + 1/2, bases) for the reads per base
    // Negative binomial for the molecules across, with mean depth * perRead against depth * perRead * stray.
    const double mean = a / bases * perRead;
    double odds = (a + across) * std::log((bases + stray * perRead) / (bases + perRead)) + across * std::log(1.0 / stray);
    if (across > 0) {
        // The sequence beside the stretch can itself stand in several places, and then only an unknown share of
        // its molecules goes this way. Rare, but it explains 8 where 60 are expected, and strays do not.
        const double none = a * std::log(a / (a + stray * mean)) + across * std::log(stray * mean / (a + stray * mean)) +
                            std::lgamma(a + across) - std::lgamma(a) - std::lgamma(across + 1.0);
        const double part = std::log(maxFalse() * poissonAtLeast(across + 1, mean) / mean) - none;
        const double all = std::log(1.0 - maxFalse()) + odds, top = std::max(part, all);
        odds = top + std::log(std::exp(part - top) + std::exp(all - top));
    }
    if (rival > 0) {
        const double chance = std::max(1e-9, stray * mean);
        if (rival > chance) odds -= against(rival * std::log(rival / chance) - rival + chance);
    }
    return odds;
}

double oneCopyLogOdds(double inside, double insideBases, double reads, double bases, double armDepth, double spread) {
    if (insideBases <= 0 || bases <= 0 || armDepth <= 0) return 0;
    const double own = (reads + 0.5) / bases;
    const double x = std::log((inside + 0.5) / insideBases / own), two = std::log(1.0 + armDepth / own);
    const double var = 1.0 / (inside + 0.5) + 1.0 / (reads + 0.5) + std::max(0.0, spread);
    // The model itself fails now and then: then any depth between a seventh and seven times is as likely.
    auto density = [&](double mean) {
        return (1.0 - maxFalse()) * std::exp(-(x - mean) * (x - mean) / (2 * var)) / std::sqrt(2 * M_PI * var) + maxFalse() / 4.0; };
    return std::log(density(0) / density(two));
}

double keepLogOdds(double wiring, double oneCopy, double unrelated) { return wiring + std::log1p(2.0 * std::exp(oneCopy + unrelated)); }

double unrelatedLogOdds(double length, const std::vector<double>& lengths, double ways, double assembly) {
    if (length < 1 || ways <= 0 || assembly <= 0) return 0;
    // Classes of doubled length. An unrelated way out follows a way in at an exponential distance.
    const double low = std::exp2(std::floor(std::log2(length))), density = ways / assembly;
    const double chance = std::max(1e-9, ways * (std::exp(-density * low) - std::exp(-density * 2 * low)));
    double seen = 0;
    for (double x : lengths) seen += x >= low && x < 2 * low;
    // Half a pair more than was seen, over the ten classes from 32 bases to 32 kb: an empty class is not impossible.
    return std::log(chance / (std::max(0.0, seen - chance) + 0.05));
}

int fittingSide(const double compared[2], const double differ[2]) {
    if (compared[0] <= 0 || compared[1] <= 0) return -1;
    const int good = differ[0] / compared[0] <= differ[1] / compared[1] ? 0 : 1;
    const double rate = poissonUpper(differ[good]) / compared[good];
    return poissonAtLeast(static_cast<int>(differ[1 - good]), rate * compared[1 - good]) <= maxFalse() ? good : -1;
}

std::vector<Core> judgeCores(const std::vector<std::string>& records, const SequenceStore& reads, int threads, CoreStats& stats) {
    threads = std::max(1, threads);
    stats = CoreStats{};
    const std::vector<Arm> arms = findArms(records);
    stats.arms = arms.size();
    std::vector<Core> cores = coresOf(arms, records);
    if (cores.empty()) return cores;
    if (reads.size() == 0) { for (Core& c : cores) c.keep = true; return cores; }   // nothing speaks against any of them
    const int tie = static_cast<int>(std::ceil(std::log(1.0 / maxFalse()) / std::log(4.0)));   // bases behind an edge that chance does not give
    {
        double assembly = 0, ways = 0;
        for (const std::string& s : records) assembly += static_cast<double>(s.size());
        for (size_t i = 0; i < arms.size(); ++i)
            ways += !arms[i].leaves && (i == 0 || arms[i - 1].record != arms[i].record || arms[i - 1].edge != arms[i].edge || arms[i - 1].leaves);
        std::vector<double> lengths;
        for (const Core& c : cores) lengths.push_back(c.to - c.from);
        for (Core& c : cores) c.unrelated = unrelatedLogOdds(c.to - c.from, lengths, ways, assembly);
    }
    // The places where the copies part: a read that differs there belongs to another copy, however well the
    // rest of it fits.
    std::vector<std::vector<std::pair<int32_t, bool>>> parts(records.size());   // edge, the shared stretch ends there
    for (const Core& c : cores) { parts[c.record].push_back({static_cast<int32_t>(c.from), false}); parts[c.record].push_back({static_cast<int32_t>(c.to), true}); }
    for (auto& p : parts) { ::steady::sort(p.begin(), p.end()); p.erase(std::unique(p.begin(), p.end()), p.end()); }

    // 1. Every word of the assembly with its places.
    struct Place { uint64_t word; uint32_t record; uint32_t pos; };   // pos * 2 + strand; word: the smaller of both strands
    std::vector<Place> places;
    const uint64_t mask = (uint64_t{1} << (2 * kSeed)) - 1;
    auto flipped = [&](uint64_t x) { uint64_t r = 0; for (int i = 0; i < kSeed; ++i) { r = (r << 2) | (3 - (x & 3)); x >>= 2; } return r; };
    for (size_t r = 0; r < records.size(); ++r) {
        uint64_t f = 0, b = 0;
        int run = 0;
        const std::string& s = records[r];
        for (size_t p = 0; p < s.size(); ++p) {
            const int c = baseCode(s[p]);
            if (c < 0) { run = 0; continue; }
            f = ((f << 2) | static_cast<uint64_t>(c)) & mask;
            b = (b >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kSeed - 1)));
            if (++run < kSeed) continue;
            places.push_back({f < b ? f : b, static_cast<uint32_t>(r), static_cast<uint32_t>((p + 1 - kSeed) * 2 + (f < b ? 0 : 1))});
        }
    }
    ::steady::sort(places.begin(), places.end(), [](const Place& a, const Place& b) { return a.word != b.word ? a.word < b.word : a.record != b.record ? a.record < b.record : a.pos < b.pos; });
    constexpr int kBits = 18;
    std::vector<uint32_t> first((size_t{1} << kBits) + 1, 0);
    for (const Place& p : places) ++first[(p.word >> (2 * kSeed - kBits)) + 1];
    for (size_t i = 1; i < first.size(); ++i) first[i] += first[i - 1];

    // 2. Every read at its best place, without gaps. Two equally good places: none.
    struct Hit { uint32_t record = 0xFFFFFFFFu; int32_t from = 0, to = 0; bool back = false; int64_t diagonal = 0; int32_t differ = 0;   // bases the read vouches for
                 std::tuple<uint32_t, int32_t, int32_t, bool> key() const { return {record, from, to, back}; } };
    // A molecule: a pair that stands as one fragment, or a read whose mate does not stand with it. `second`: where
    // the other read of a fragment starts, -1 for a single read.
    struct Molecule { uint32_t record; int32_t from, to, second;
                      bool operator<(const Molecule& o) const { return record != o.record ? record < o.record : from != o.from ? from < o.from : to != o.to ? to < o.to : second < o.second; }
                      bool same(const Molecule& o) const { return record == o.record && from == o.from && to == o.to && (second < 0) == (o.second < 0); } };
    struct Split { Hit a, b; bool operator<(const Split& o) const { return a.key() != o.a.key() ? a.key() < o.a.key() : b.key() < o.b.key(); }
                   bool operator==(const Split& o) const { return a.key() == o.a.key() && b.key() == o.b.key(); } };
    std::vector<Molecule> molecules;
    std::vector<Split> splits;                           // mates that do not stand as one fragment, the smaller place first
    std::vector<Split> besides;                          // fragments that reach over the edge of a core, left mate first
    std::mutex mu;
    std::atomic<size_t> next{0};
    const bool paired = reads.size() > 1 && reads.hasMate(0);
    parallel(threads, [&](int) {
        std::vector<Molecule> lm;
        size_t placed = 0;
        std::vector<Split> lx, lb;
        std::vector<int> code;
        struct Way { uint32_t record; int64_t diagonal; bool back; bool operator<(const Way& o) const { return record != o.record ? record < o.record : diagonal != o.diagonal ? diagonal < o.diagonal : back < o.back; }
                     bool operator==(const Way& o) const { return record == o.record && diagonal == o.diagonal && back == o.back; } };
        std::vector<Way> ways;
        auto place = [&](size_t rd) {
            Hit best;
            const int len = static_cast<int>(reads.length(rd));
            if (len < kSeed) return best;
            code.assign(static_cast<size_t>(len), -1);
            for (int p = 0; p < len; ++p) code[static_cast<size_t>(p)] = reads.baseAt(rd, static_cast<uint32_t>(p));
            ways.clear();
            uint64_t f = 0;
            int run = 0;
            constexpr int kStep = 8;       // a read is long against the step: every place is met several times
            for (int p = 0; p < len; ++p) {
                const int c = code[static_cast<size_t>(p)];
                if (c < 0) { run = 0; continue; }
                f = ((f << 2) | static_cast<uint64_t>(c)) & mask;
                if (++run < kSeed || ((p + 1 - kSeed) % kStep != 0 && p + 1 != len)) continue;
                const uint64_t b = flipped(f), x = f < b ? f : b;
                const auto lo = places.begin() + first[x >> (2 * kSeed - kBits)], hi = places.begin() + first[(x >> (2 * kSeed - kBits)) + 1];
                int n = 0;
                for (auto it = std::lower_bound(lo, hi, x, [](const Place& a, uint64_t y) { return a.word < y; }); it != hi && it->word == x && n < 16; ++it, ++n) {
                    const bool back = ((it->pos & 1) != 0) != !(f < b);
                    const int64_t at = it->pos >> 1;      // of the word in the record
                    ways.push_back({it->record, back ? at + (p + 1) : at - (p + 1 - kSeed), back});   // record position of read base 0 (back: one behind it)
                }
            }
            ::steady::sort(ways.begin(), ways.end());
            ways.erase(std::unique(ways.begin(), ways.end()), ways.end());
            int top = 0, second = 0;
            for (const Way& w : ways) {
                const std::string& s = records[w.record];
                int score = 0, start = 0, most = 0, a = 0, z = 0;
                for (int p = 0; p < len; ++p) {
                    const int64_t q = w.back ? w.diagonal - 1 - p : w.diagonal + p;
                    const int have = q < 0 || q >= static_cast<int64_t>(s.size()) ? -1 : baseCode(s[static_cast<size_t>(q)]);
                    const int c = code[static_cast<size_t>(p)];
                    if (have < 0) score = -1;               // the end of the known sequence
                    else if (c < 0) continue;
                    else score += c == (w.back ? 3 - have : have) ? 1 : -4;
                    if (score < 0) { score = 0; start = p + 1; }
                    else if (score > most) { most = score; a = start; z = p + 1; }
                }
                if (most > top) {
                    second = top; top = most;
                    best.record = w.record; best.back = w.back; best.diagonal = w.diagonal; best.differ = (z - a - most) / 5;
                    best.from = static_cast<int32_t>(w.back ? w.diagonal - z : w.diagonal + a);
                    best.to = static_cast<int32_t>(w.back ? w.diagonal - a : w.diagonal + z);
                } else second = std::max(second, most);
            }
            if (top < kSeed || second >= top) best.record = 0xFFFFFFFFu;
            if (best.record == 0xFFFFFFFFu || parts[best.record].empty()) return best;
            const std::string& s = records[best.record];
            const int64_t diagonal = best.diagonal;
            auto differs = [&](int32_t from, int32_t to) {   // record positions
                for (int32_t q = std::max(from, best.from); q < std::min(to, best.to); ++q) {
                    const int c = code[static_cast<size_t>(best.back ? diagonal - 1 - q : q - diagonal)];
                    if (c >= 0 && c != (best.back ? 3 - baseCode(s[static_cast<size_t>(q)]) : baseCode(s[static_cast<size_t>(q)]))) return true;
                }
                return false;
            };
            const Hit whole = best;
            for (const auto& [edge, ends] : parts[best.record]) {
                if (edge <= whole.from || edge >= whole.to) continue;
                if (ends ? differs(edge, edge + tie) : differs(edge - tie, edge)) { if (ends) best.to = std::min(best.to, edge); else best.from = std::max(best.from, edge); }
            }
            if (best.from >= best.to) best.record = 0xFFFFFFFFu;
            return best;
        };
        constexpr size_t kBlock = 1024;   // work hand-out only, even: mates stay together
        for (;;) {
            const size_t from = next.fetch_add(kBlock);
            if (from >= reads.size()) break;
            const size_t to = std::min(reads.size(), from + kBlock);
            for (size_t rd = from; rd < to; ++rd) {
                const Hit a = place(rd);
                const bool alone = !paired || !reads.hasMate(rd) || rd + 1 >= to;
                const Hit b = alone ? Hit() : place(++rd);
                const bool onA = a.record != 0xFFFFFFFFu, onB = b.record != 0xFFFFFFFFu;
                placed += onA + onB;
                const auto single = [&](const Hit& h) { lm.push_back({h.record, h.from, h.to, -1}); };
                if (!onA || !onB) { if (onA) single(a); if (onB) single(b); continue; }
                // A fragment shorter than its reads: both run into the adapter, whose first bases may fit by chance.
                const Hit &l = a.back ? b : a, &r = a.back ? a : b;
                if (a.record == b.record && a.back != b.back && l.from <= r.from + tie && r.to + tie >= l.to && r.to > l.from && r.to - l.from <= kReach) {
                    lm.push_back({a.record, l.from, r.to, std::max(l.from, r.from)});
                    const auto& p = parts[a.record];
                    const auto it = std::upper_bound(p.begin(), p.end(), std::pair<int32_t, bool>(l.from, true));
                    if (it != p.end() && it->first < r.to) lb.push_back({l, r});
                    continue;
                }
                if (a.key() < b.key()) lx.push_back({a, b}); else lx.push_back({b, a});
                // One molecule at two places. Where both reads lie on the same bases it is still one.
                if (a.record == b.record && a.from < b.to && b.from < a.to) single(a.to - a.from >= b.to - b.from ? a : b);
                else { single(a); single(b); }
            }
        }
        std::lock_guard<std::mutex> lock(mu);
        molecules.insert(molecules.end(), lm.begin(), lm.end());
        stats.placedReads += placed;
        splits.insert(splits.end(), lx.begin(), lx.end());
        besides.insert(besides.end(), lb.begin(), lb.end());
    });
    // Where a read that starts inside a stretch meets a word of its own: elsewhere in the stretch another contig
    // holds the same bases, the read has two places, and the depth would look lower than it is.
    std::vector<std::vector<char>> own(cores.size());
    double letters = 0;
    for (size_t rd = 0; rd < reads.size(); ++rd) letters += reads.length(rd);
    const int words = std::max(1, static_cast<int>(letters / static_cast<double>(reads.size())) - kSeed + 1);
    for (size_t i = 0; i < cores.size(); ++i) {
        const Core& c = cores[i];
        const uint32_t end = std::min<uint32_t>(c.to + static_cast<uint32_t>(words + kSeed), static_cast<uint32_t>(records[c.record].size()));
        own[i].assign(c.to - c.from, 0);
        eachWord(records[c.record].substr(c.from, end - c.from), kSeed, [&](uint64_t f, size_t at) {
            const uint64_t b = flipped(f), x = f < b ? f : b;
            const auto lo = places.begin() + first[x >> (2 * kSeed - kBits)], hi = places.begin() + first[(x >> (2 * kSeed - kBits)) + 1];
            const auto it = std::lower_bound(lo, hi, x, [](const Place& a, uint64_t y) { return a.word < y; });
            if (it != hi && it->word == x && (it + 1 == hi || (it + 1)->word != x) && at < own[i].size() + static_cast<size_t>(words))
                for (size_t p = at + 1 > static_cast<size_t>(words) ? at + 1 - static_cast<size_t>(words) : 0; p <= at && p < own[i].size(); ++p) own[i][p] = 1;
        });
    }
    places.clear(); places.shrink_to_fit();
    // Copies of one molecule count once, here and in everything that is derived from these lists: what stands
    // over a stretch and what is expected there have to be counted in the same way.
    ::steady::sort(molecules.begin(), molecules.end());
    molecules.erase(std::unique(molecules.begin(), molecules.end(), [](const Molecule& a, const Molecule& b) { return a.same(b); }), molecules.end());
    for (auto* v : {&splits, &besides}) { ::steady::sort(v->begin(), v->end()); v->erase(std::unique(v->begin(), v->end()), v->end()); }
    size_t fragments = 0;
    for (const Molecule& m : molecules) fragments += m.second >= 0;

    // 3. The library: lengths, and how often two mates do not belong together.
    std::vector<size_t> length(static_cast<size_t>(kReach) + 1, 0);
    for (const Molecule& m : molecules) if (m.second >= 0) ++length[static_cast<size_t>(m.to - m.from)];
    size_t seen = 0;
    for (size_t l = 0; l < length.size(); ++l) {
        seen += length[l];
        if (stats.median < 0 && 2 * seen >= fragments && seen) stats.median = static_cast<int>(l);
        if (stats.longest < 0 && static_cast<double>(fragments - seen) <= maxFalse() * static_cast<double>(fragments) && seen) stats.longest = static_cast<int>(l);
    }
    const int room = std::max(stats.longest, 0);
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> pieces;
    for (const std::string& r : records) pieces.push_back(piecesOf(r));
    auto roomy = [&](uint32_t record, int64_t from, int64_t to) {   // the window lies between two gaps
        const auto& p = pieces[record];
        if (from < 0) return false;
        const auto it = std::upper_bound(p.begin(), p.end(), from, [](int64_t x, const std::pair<uint32_t, uint32_t>& q) { return x < static_cast<int64_t>(q.first); });
        return it != p.begin() && to <= static_cast<int64_t>((it - 1)->second);
    };
    std::vector<std::vector<uint32_t>> edges(records.size());
    for (const Arm& a : arms) edges[a.record].push_back(a.edge);
    for (auto& e : edges) ::steady::sort(e.begin(), e.end());
    auto clear = [&](uint32_t record, int64_t from, int64_t to) {   // and no other place meets the sequence on the way
        const auto it = std::lower_bound(edges[record].begin(), edges[record].end(), from, [](uint32_t e, int64_t x) { return static_cast<int64_t>(e) < x; });
        return it == edges[record].end() || static_cast<int64_t>(*it) > to;
    };
    // Its mate should stand here. Both mates have to have room, or an open end would count as a stray mate; and
    // the pairs that do stand together are asked the same, or the share of strays would come out too low.
    auto expects = [&](uint32_t record, int64_t from, int64_t to, bool back) {
        const int64_t a = back ? to - room : from, b = back ? to : from + room;
        return roomy(record, a, b) && clear(record, a, b);
    };
    for (const Molecule& m : molecules) stats.pairs += m.second >= 0 && expects(m.record, m.from, m.to, false) && expects(m.record, m.from, m.to, true);
    for (const Split& x : splits) if (expects(x.a.record, x.a.from, x.a.to, x.a.back) && expects(x.b.record, x.b.from, x.b.to, x.b.back)) { ++stats.strayPairs; ++stats.pairs; }
    stats.stray = stats.pairs ? std::min(1.0, poissonUpper(static_cast<double>(stats.strayPairs)) / static_cast<double>(stats.pairs)) : 1.0;
    if (!paired) stats.stray = maxFalse();   // reads only: a chimeric read is as rare as the loss assumes, not measured

    // 4. What stands where.
    std::vector<double> spans(static_cast<size_t>(kReach) + 2, 0);     // molecules by length
    std::vector<uint32_t> firstOf(records.size() + 1, 0);
    std::vector<std::pair<uint32_t, int32_t>> starts;                  // record, first base of a read
    starts.reserve(molecules.size() + fragments);
    for (const Molecule& m : molecules) {
        ++spans[static_cast<size_t>(std::min(kReach, m.to - m.from))];
        ++firstOf[m.record + 1];
        starts.push_back({m.record, m.from});
        if (m.second >= 0) starts.push_back({m.record, m.second});
    }
    for (size_t i = 1; i < firstOf.size(); ++i) firstOf[i] += firstOf[i - 1];
    ::steady::sort(starts.begin(), starts.end());
    auto startsIn = [&](uint32_t record, int64_t from, int64_t to) {   // reads that start there
        if (from >= to) return 0.0;
        const auto at = [&](int64_t x) { return std::lower_bound(starts.begin(), starts.end(), std::pair<uint32_t, int32_t>(record, static_cast<int32_t>(x))); };
        return static_cast<double>(at(to) - at(from));
    };
    // How much the depth changes from one window to the next, beyond counting noise.
    {
        const int w = std::max(room, 500);
        double sum = 0, n = 0;
        for (size_t r = 0; r < records.size(); ++r) {
            double before = -1;
            for (int64_t p = 0; p + w <= static_cast<int64_t>(records[r].size()); p += w) {
                const double now = startsIn(static_cast<uint32_t>(r), p, p + w);
                if (before > 0 && now > 0) { const double d = std::log(now / before); sum += d * d - 1.0 / now - 1.0 / before; ++n; }
                before = now;
            }
        }
        stats.spread = n > 0 ? std::max(0.0, sum / n) : 1.0;
    }
    for (Core& c : cores) {
        const int a = static_cast<int>(c.from) - tie, b = static_cast<int>(c.to) + tie;
        for (uint32_t i = firstOf[c.record]; i < firstOf[c.record + 1]; ++i) {
            const Molecule& f = molecules[i];
            if (f.from > a) break;
            c.across += f.to >= b;
        }
        // Depth beside the stretch, up to the longest fragment away.
        const std::string& s = records[c.record];
        const int near = std::max(room, kSeed);
        for (int right = 0; right < 2; ++right) {
            int lo = right ? static_cast<int>(c.to) : static_cast<int>(c.from) - 1, n = 0;
            const int step = right ? 1 : -1;
            while (n < near && lo + step * n >= 0 && lo + step * n < static_cast<int>(s.size()) && baseCode(s[static_cast<size_t>(lo + step * n)]) >= 0) ++n;
            const int from = right ? lo : lo - n + 1, to = from + n;
            c.reads += startsIn(c.record, from, to);
            c.bases += n;
        }
        // The arms cover the ends of the stretch as well as the contig does: reads there have no single place.
        const int64_t in0 = static_cast<int64_t>(c.from) + c.sharedIn, in1 = static_cast<int64_t>(c.to) - c.sharedOut;
        for (int64_t p = in0; p < in1; ++p) c.insideBases += own[static_cast<size_t>(&c - cores.data())][static_cast<size_t>(p - c.from)];
        if (in1 > in0)
            for (auto it = std::lower_bound(starts.begin(), starts.end(), std::pair<uint32_t, int32_t>(c.record, static_cast<int32_t>(in0))); it != starts.end() && it->first == c.record && it->second < in1; ++it)
                c.inside += own[static_cast<size_t>(&c - cores.data())][static_cast<size_t>(it->second) - c.from];
        std::vector<const Arm*> mine;
        for (const Arm& arm : arms) {
            if (arm.record != c.record || (arm.leaves ? arm.edge != c.to : arm.edge != c.from)) continue;
            mine.push_back(&arm);
            const int64_t size = static_cast<int64_t>(arm.pieceTo) - arm.pieceFrom, beside = std::min<int64_t>(near, size - arm.shared);
            const int64_t lo = arm.fromEnd ? static_cast<int64_t>(arm.pieceTo) - arm.shared - beside : static_cast<int64_t>(arm.pieceFrom) + arm.shared;
            c.armDepth += 0.5 * startsIn(arm.from, lo, lo + beside) / static_cast<double>(beside);
        }
        double sum = 0;
        for (int l = b - a; l <= kReach; ++l) sum += spans[static_cast<size_t>(l)] * (l - (b - a) + 1);
        const double perRead = starts.empty() ? 0 : sum / static_cast<double>(starts.size());
        // A molecule of the other wiring: it leaves one side towards the stretch, and its mate stands on an arm of the
        // other side, looks back at the stretch, and the way between them is no longer than a fragment.
        auto ties = [&](const Hit& h, const Hit& o) {
            if (h.record != c.record) return false;
            const bool before = !h.back && h.from <= a, behind = h.back && h.to >= b;
            for (const Arm* arm : mine) {
                if (arm->from != o.record || !(arm->leaves ? before : behind) || o.back == arm->fromEnd) continue;
                const int64_t edge = arm->fromEnd ? static_cast<int64_t>(arm->pieceTo) - arm->shared : static_cast<int64_t>(arm->pieceFrom) + arm->shared;
                const int64_t there = arm->fromEnd ? edge - o.from : o.to - edge, here = arm->leaves ? static_cast<int64_t>(c.to) - h.from : h.to - static_cast<int64_t>(c.from);
                if (there >= tie && here + there <= room && (arm->fromEnd ? o.to <= static_cast<int64_t>(arm->pieceTo) : o.from >= static_cast<int64_t>(arm->pieceFrom))) return true;
            }
            return false;
        };
        for (const Split& x : splits) c.rival += ties(x.a, x.b) || ties(x.b, x.a);
        c.expected = c.bases > 0 ? (c.reads + 0.5) / c.bases * perRead : 0;
        c.logOdds = wiringLogOdds(c.across, c.rival, c.reads, c.bases, perRead, stats.stray);
        c.oneCopy = oneCopyLogOdds(c.inside, c.insideBases, c.reads, c.bases, c.armDepth, stats.spread);
        c.logOdds = keepLogOdds(c.logOdds, c.oneCopy, c.unrelated);
        // The engine had its reasons for this way, and they are not known here. So silence is no reason to cut: at
        // least one molecule has to tie the arms the other way, and all evidence together has to be against the contig.
        c.open = !c.loop && c.logOdds < std::log(kWrongJoinLoss);
        c.keep = !c.open || c.rival == 0 || c.logOdds >= 0;
        // A cut inside this stretch, made a moment ago, has parted its two sides already.
        for (const Core& d : cores) {
            if (&d == &c) break;
            c.keep = c.keep || (!d.keep && d.record == c.record && d.cutAt >= c.from && d.cutAt <= c.to);
        }
        for (const Split& x : besides) {
            if (x.a.record != c.record) continue;
            const int from = static_cast<int>(c.from), to = static_cast<int>(c.to);
            const auto add = [&](int side, const Hit& h) { c.compared[side] += h.to - h.from; c.differ[side] += h.differ; };
            if (x.a.from <= from - tie && x.b.from >= from && x.b.to <= to) add(0, x.b);       // from the left into the stretch
            if (x.b.to >= to + tie && x.a.from >= from && x.a.to <= to) add(1, x.a);           // from the right
        }
        const int side = fittingSide(c.compared, c.differ);
        c.cutAt = side == 0 || (side < 0 && c.from > s.size() - c.to) ? c.to : c.from;   // no difference: with the longer half
    }
    return cores;
}

size_t cutCores(std::vector<std::string>& records, const std::vector<Core>& cores, std::vector<size_t>& origin, size_t minLength, std::vector<size_t>* start) {
    std::map<size_t, std::vector<uint32_t>> at;
    for (const Core& c : cores) if (!c.keep && c.cutAt > 0 && c.cutAt < records[c.record].size()) at[c.record].push_back(c.cutAt);
    origin.resize(records.size());
    for (size_t i = 0; i < origin.size(); ++i) origin[i] = i;
    if (start) start->assign(records.size(), 0);
    size_t cuts = 0;
    for (auto& [r, v] : at) {
        ::steady::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        cuts += v.size();
        std::vector<std::string> kept;
        std::vector<size_t> begins;
        std::string longest;
        size_t longestAt = 0;
        for (size_t i = 0; i <= v.size(); ++i) {
            const uint32_t from = i ? v[i - 1] : 0, to = i < v.size() ? v[i] : static_cast<uint32_t>(records[r].size());
            std::string piece = records[r].substr(from, to - from);
            if (piece.size() > longest.size()) { longest = piece; longestAt = from; }
            if (piece.size() >= minLength) { kept.push_back(std::move(piece)); begins.push_back(from); }
        }
        if (kept.empty()) { kept.push_back(std::move(longest)); begins.push_back(longestAt); }
        records[r] = std::move(kept[0]);
        for (size_t i = 1; i < kept.size(); ++i) { records.push_back(std::move(kept[i])); origin.push_back(r); }
        if (start) { (*start)[r] = begins[0]; start->insert(start->end(), begins.begin() + 1, begins.end()); }
    }
    return cuts;
}

int thinCoresMode() { return static_cast<int>(env::integer("TESSERACT_THIN_CORES", 0)); }

}  // namespace thinp
}  // namespace ts
