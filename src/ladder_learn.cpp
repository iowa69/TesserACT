#include "ladder_learn.h"
#include "worker_pool.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <thread>

#include "kmer.h"
#include "steady_sort.h"

namespace ts { namespace ladder {

namespace {

constexpr int kSeed = 25;                    // exact word that ties a read to a window
constexpr double kBar = 100.0;               // a wrong join costs 100 missed ones
constexpr double kNeighbourShare = 0.3;      // share of false junctions between neighbouring copies (pairs straddle them too)
constexpr size_t kPlaces = 600;              // known joins and splices looked at
constexpr size_t kMinPlaces = 100, kMinVotes = 200;
const double kNever = -std::numeric_limits<double>::infinity();

int code(char c) {
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; }
}
constexpr int kAround = 7;                   // bases on either side that make the surroundings

struct Seed {
    uint64_t word;
    uint32_t window, pos;   // forward position of the word in the window
    bool reverse;
    bool operator<(const Seed& o) const {
        return word != o.word ? word < o.word : window != o.window ? window < o.window : pos != o.pos ? pos < o.pos : reverse < o.reverse;
    }
};

struct Aligned {   // one mate on one window, forward coordinates
    uint32_t window;
    bool reverse;
    long start;
    uint32_t seeds;
};

using Bases = std::vector<std::pair<bool, int>>;

// The two ends of a molecule, the left one on the window first: where the mate starts, if it lies on the window, and the
// first 32 bases it shows.
struct Molecule {
    long at[2] = {0, 0};
    bool placed[2] = {false, false}, read[2] = {false, false};
    uint64_t word[2] = {0, 0};
};
constexpr int kWordDiffers = 12;   // of 32: half of what unrelated words show, so that a failing read still counts as a copy
// Copies of one molecule start and end at the same base. An end that was not read says nothing against it.
bool sameMolecule(const Molecule& a, const Molecule& b) {
    for (int i = 0; i < 2; ++i) {
        if (!a.read[i] || !b.read[i]) continue;
        if (a.placed[i] && b.placed[i]) { if (a.at[i] != b.at[i]) return false; continue; }
        const uint64_t x = a.word[i] ^ b.word[i];
        if (__builtin_popcountll((x | (x >> 1)) & 0x5555555555555555ULL) > kWordDiffers) return false;
    }
    return true;
}
// How many molecules the fragments come from.
uint32_t molecules(const std::vector<Molecule>& all) {
    std::map<std::pair<int, long>, std::vector<uint32_t>> at;   // molecules seen, by an end that lies on the window
    uint32_t n = 0;
    for (uint32_t f = 0; f < all.size(); ++f) {
        bool known = false;
        for (int i = 0; i < 2 && !known; ++i) {
            if (!all[f].placed[i]) continue;
            const auto it = at.find({i, all[f].at[i]});
            if (it != at.end()) for (uint32_t o : it->second) if (sameMolecule(all[f], all[o])) { known = true; break; }
        }
        if (known) continue;
        ++n;
        for (int i = 0; i < 2; ++i) if (all[f].placed[i]) at[{i, all[f].at[i]}].push_back(f);
    }
    return n;
}

// The bases whose votes are kept: the shared word and what the withheld words of the widest rung reach beyond it.
long columnBegin(const Junction& j) { return std::max(0L, static_cast<long>(j.wBegin) - kMaxK); }
long columnEnd(const Junction& j) { return std::min(static_cast<long>(j.seq.size()), static_cast<long>(j.wEnd) + kMaxK); }

// P(observed | another base than the carried one) / P(observed | the carried one).
double otherOverSame(bool match, double e) { return match ? e / 3 / (1 - e) : (1 - e / 3) / e; }

double logMean(const std::vector<double>& v) {
    const double m = *std::max_element(v.begin(), v.end());
    double s = 0;
    for (double x : v) s += std::exp(x - m);
    return m + std::log(s / static_cast<double>(v.size()));
}

double logBinomial(double y, double n, double p) {
    return std::lgamma(n + 1) - std::lgamma(y + 1) - std::lgamma(n - y + 1) + y * std::log(p) + (n - y) * std::log1p(-p);
}

}  // namespace

int errorKey(int quality, double around, int letter) {
    const int q = std::min(static_cast<int>(kQualities) - 1, std::max(1, quality));
    const int c = std::min(static_cast<int>(kSurroundings) - 1, std::max(0, static_cast<int>(around / 4)));
    return (std::max(0, letter) * static_cast<int>(kSurroundings) + c) * static_cast<int>(kQualities) + q;
}

ErrorModel::ErrorModel() {
    for (size_t i = 0; i < wrong.size(); ++i) wrong[i] = std::min(0.75, std::max(1e-4, std::pow(10.0, -static_cast<double>(i % kQualities) / 10.0)));
}

void ErrorModel::learn(const Tally& bases, const Tally& errors) {
    const ErrorModel phred;
    for (size_t q = 0; q < wrong.size(); ++q)
        wrong[q] = std::min(0.75, std::max(1e-5, (static_cast<double>(errors[q]) + 10 * phred.wrong[q]) / (static_cast<double>(bases[q]) + 10)));
}

double sideLogOdds(const Bases& bases, const ErrorModel& err) {
    double s = 0;
    for (const auto& b : bases) {
        const double e = err.wrong[static_cast<size_t>(b.second)];
        s += std::log((b.first ? 1 - e : e / 3) / 0.25);
    }
    return s;
}

double copyLogOdds(const Bases& bases, const ErrorModel& err) {
    static const double kDiffers[] = {0.01, 0.03, 0.1, 0.3};
    std::vector<double> s(4, 0.0);
    for (const auto& b : bases) {
        const double other = otherOverSame(b.first, err.wrong[static_cast<size_t>(b.second)]);
        for (size_t i = 0; i < 4; ++i) s[i] += std::log((1 - kDiffers[i]) + kDiffers[i] * other);
    }
    return logMean(s);
}

double junctionLogOdds(const Evidence& e, const Model& m) {
    if (!m.ready || e.baseDoubt) return kNever;
    const double vote = std::log((1 - m.eta) / std::max(m.eta, m.chance));
    // One agreeing fragment may be the molecule that made the junction at the smaller k: it does not testify for itself.
    const double votes = (std::max(1.0, static_cast<double>(e.agree)) - 1 - static_cast<double>(e.contra)) * vote;
    const double pairs = e.straddle, across = static_cast<double>(e.agree) + e.contra;
    const double far = std::log(1 - kNeighbourShare) - votes - pairs * std::log((1 - m.eta) / std::max(m.eta, std::min(0.5, m.accident)));
    // Fragments across W, given the pairs that straddle it, are negative binomial; two neighbours send twice as many.
    // Too few across for the pairs is no sign of one place: a stretch that is hard to read shows the same, and there the
    // fragments that do cross are the ones that lost it. So the pairs only ever speak against; the votes must decide.
    const double c = m.crossing, seen = (across > 0 && c > 0 ? across * std::log((1 + 2 * c) / (2 + 2 * c)) : 0) + (pairs > 0 ? (pairs + 1) * std::log((1 + 2 * c) / (1 + c)) : 0);
    const double once = std::min(0.0, seen);
    const double near = std::log(kNeighbourShare) - votes - once;
    const double s = -(std::max(far, near) + std::log1p(std::exp(-std::fabs(far - near))));
    // A place that carries reads of another copy is not decided by votes: there the odds are 1:1.
    const double n = std::max(e.fragments, e.otherCopy), y = e.otherCopy;
    const double r = std::log(m.repeatShare) + logBinomial(y, n, m.repeatRate);
    const double u = std::log1p(-m.repeatShare) + logBinomial(y, n, m.stray);
    const double repeated = 1 / (1 + std::exp(u - r));
    const double wrong = 0.5 * repeated + (1 - repeated) / (1 + std::exp(s));
    return wrong <= 0 ? 700.0 : std::log((1 - wrong) / wrong);
}

bool keeps(const Evidence& e, const Model& m) { return junctionLogOdds(e, m) >= std::log(kBar); }

std::vector<Evidence> collect(const SequenceStore& reads, const std::vector<Junction>& js, const ErrorModel& err, int threads,
                              Tally* bases, Tally* errors) {
    std::vector<Evidence> out(js.size());
    if (js.empty() || !reads.hasSequencedQualities()) return out;
    const uint64_t mask = (1ULL << (2 * kSeed)) - 1;
    std::vector<Seed> seeds;
    for (uint32_t w = 0; w < js.size(); ++w) {
        const std::string& s = js[w].seq;
        uint64_t f = 0, r = 0;
        int valid = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            const int b = code(s[p]);
            if (b < 0) { valid = 0; continue; }
            f = ((f << 2) | static_cast<uint64_t>(b)) & mask;
            r = (r >> 2) | (static_cast<uint64_t>(3 - b) << (2 * (kSeed - 1)));
            if (++valid < kSeed) continue;
            const uint32_t at = static_cast<uint32_t>(p + 1 - kSeed);
            seeds.push_back({f, w, at, false});
            seeds.push_back({r, w, at, true});
        }
    }
    ::steady::sort(seeds.begin(), seeds.end());
    constexpr uint64_t kBits = 1ULL << 26;
    std::vector<uint64_t> seen(kBits / 64, 0);
    auto slot = [](uint64_t w) { return (w * 0x9E3779B97F4A7C15ULL) >> 38; };
    for (const Seed& s : seeds) seen[slot(s.word) >> 6] |= 1ULL << (slot(s.word) & 63);

    const size_t paired = reads.pairedReads(), fragments = paired / 2 + (reads.size() - paired);
    const size_t nt = static_cast<size_t>(std::max(1, threads));
    const double bar = std::log(kBar);
    struct Local {
        std::vector<Evidence> ev;
        std::vector<std::vector<std::array<int64_t, 4>>> columns;   // thousandths of a log, so that the sum does not depend on the threads
        Tally bases{}, errors{};
        std::vector<std::vector<Molecule>> agree;                 // per window: the ends of the agreeing fragments
        std::vector<std::vector<std::vector<uint32_t>>> copies;   // per window, per fragment like another copy: its sure differences
    };
    std::vector<Local> locals(nt);
    auto work = [&](size_t t) {
        Local& me = locals[t];
        me.ev.resize(js.size());
        me.columns.resize(js.size());
        me.copies.resize(js.size());
        me.agree.resize(js.size());
        std::string base[2];
        std::vector<int> qual[2], around;
        std::vector<Aligned> hits[2];
        Bases left, right, all;
        std::vector<uint32_t> differs;
        for (size_t f = fragments * t / nt; f < fragments * (t + 1) / nt; ++f) {
            const bool pair = f < paired / 2;
            const size_t first = pair ? 2 * f : paired + (f - paired / 2);
            for (int m = 0; m < 2; ++m) {
                hits[m].clear();
                if (m == 1 && !pair) break;
                const size_t read = first + static_cast<size_t>(m);
                const uint32_t len = reads.length(read);
                base[m].resize(len);
                uint64_t w = 0;
                int valid = 0;
                for (uint32_t p = 0; p < len; ++p) {
                    const int b = reads.sequencedBaseAt(read, p);
                    base[m][p] = b < 0 ? 'N' : "ACGT"[b];
                    if (b < 0) { valid = 0; continue; }
                    w = ((w << 2) | static_cast<uint64_t>(b)) & mask;
                    if (++valid < kSeed || !((seen[slot(w) >> 6] >> (slot(w) & 63)) & 1)) continue;
                    for (auto it = std::lower_bound(seeds.begin(), seeds.end(), Seed{w, 0, 0, false}); it != seeds.end() && it->word == w; ++it) {
                        const long at = static_cast<long>(p) + 1 - kSeed;   // of the word in the read
                        const long start = it->reverse ? static_cast<long>(it->pos) - (static_cast<long>(len) - at - kSeed) : static_cast<long>(it->pos) - at;
                        bool found = false;
                        for (Aligned& a : hits[m])
                            if (a.window == it->window && a.reverse == it->reverse && a.start == start) { ++a.seeds; found = true; break; }
                        if (!found) hits[m].push_back({it->window, it->reverse, start, 1});
                    }
                }
                if (hits[m].empty()) continue;
                qual[m].resize(len);
                {
                    std::vector<int>& q = around;
                    q.assign(len + 1, 0);
                    for (uint32_t p = 0; p < len; ++p) q[p + 1] = q[p] + std::max(0, reads.sequencedQualityAt(read, p));
                    for (uint32_t p = 0; p < len; ++p) {
                        const uint32_t lo = p > static_cast<uint32_t>(kAround) ? p - kAround : 0, hi = std::min(len, p + kAround + 1);
                        qual[m][p] = errorKey(reads.sequencedQualityAt(read, p), static_cast<double>(q[hi] - q[lo]) / (hi - lo), code(base[m][p]));
                    }
                }
                // One place per window: the diagonal with the most exact words. Two equally good ones: the read does not know.
                ::steady::sort(hits[m].begin(), hits[m].end(), [](const Aligned& a, const Aligned& b) {
                    return a.window != b.window ? a.window < b.window : a.seeds != b.seeds ? a.seeds > b.seeds
                         : a.start != b.start ? a.start < b.start : a.reverse < b.reverse; });
                size_t kept = 0;
                for (size_t h = 0; h < hits[m].size();) {
                    size_t next = h + 1;
                    const bool tie = next < hits[m].size() && hits[m][next].window == hits[m][h].window && hits[m][next].seeds == hits[m][h].seeds;
                    while (next < hits[m].size() && hits[m][next].window == hits[m][h].window) ++next;
                    if (!tie) hits[m][kept++] = hits[m][h];
                    h = next;
                }
                hits[m].resize(kept);
            }
            size_t x = 0, y = 0;
            while (x < hits[0].size() || y < hits[1].size()) {
                const uint32_t win = std::min(x < hits[0].size() ? hits[0][x].window : UINT32_MAX, y < hits[1].size() ? hits[1][y].window : UINT32_MAX);
                const Aligned* mate[2] = {x < hits[0].size() && hits[0][x].window == win ? &hits[0][x++] : nullptr,
                                          y < hits[1].size() && hits[1][y].window == win ? &hits[1][y++] : nullptr};
                const Junction& j = js[win];
                const long wb = static_cast<long>(j.wBegin), we = static_cast<long>(j.wEnd), n = static_cast<long>(j.seq.size());
                // Mates of one molecule face each other; if they do not, the better one speaks alone, if there is one.
                if (mate[0] && mate[1] && mate[0]->reverse == mate[1]->reverse) {
                    const uint32_t s0 = mate[0]->seeds, s1 = mate[1]->seeds;
                    if (s0 <= s1) mate[0] = nullptr;
                    if (s1 <= s0) mate[1] = nullptr;
                    if (!mate[0] && !mate[1]) continue;
                }
                // Two mates bound their molecule: what a read shows beyond the start of the other one is adapter.
                long from = 0, to = n;
                if (mate[0] && mate[1]) {
                    const int a = mate[0]->reverse ? 1 : 0;
                    const long end = mate[1 - a]->start + static_cast<long>(base[1 - a].size());
                    if (end > mate[a]->start) { from = std::max(from, mate[a]->start); to = std::min(to, end); }
                }
                left.clear();
                right.clear();
                differs.clear();
                bool cross = false, across = false, copy = false, near = false;
                double besideLeft = 0, besideRight = 0;   // W is the longest word the flanks share: a read of the other place differs right beside it
                bool sideOnly[2][2] = {{false, false}, {false, false}};
                for (int m = 0; m < 2; ++m) {
                    if (!mate[m]) continue;
                    const long len = static_cast<long>(base[m].size()), lo = std::max(from, mate[m]->start), hi = std::min(to, mate[m]->start + len);
                    all.clear();
                    size_t wrong = 0;
                    const size_t l0 = left.size(), r0 = right.size();
                    for (long p = lo; p < hi; ++p) {
                        const long i = mate[m]->reverse ? len - 1 - (p - mate[m]->start) : p - mate[m]->start;
                        const int b = code(base[m][static_cast<size_t>(i)]), c = code(j.seq[static_cast<size_t>(p)]);
                        if (b < 0 || c < 0) continue;
                        const int read = mate[m]->reverse ? 3 - b : b;
                        const bool same = read == c;
                        const std::pair<bool, int> o(same, qual[m][static_cast<size_t>(i)]);
                        wrong += !same;
                        if (!same && err.wrong[static_cast<size_t>(o.second)] <= 0.05) differs.push_back(static_cast<uint32_t>(p * 4 + read));
                        all.push_back(o);
                        if (p == wb - 1) besideLeft += std::log(otherOverSame(same, err.wrong[static_cast<size_t>(o.second)]));
                        if (p == we) besideRight += std::log(otherOverSame(same, err.wrong[static_cast<size_t>(o.second)]));
                        if (p < wb) left.push_back(o);
                        else if (p >= we) right.push_back(o);
                    }
                    if (lo < wb && hi > we) {
                        cross = true;
                        across |= sideLogOdds(Bases(left.begin() + static_cast<long>(l0), left.end()), err) >= bar &&
                                  sideLogOdds(Bases(right.begin() + static_cast<long>(r0), right.end()), err) >= bar;
                    }
                    near |= hi > wb && lo < we;
                    sideOnly[m][0] = left.size() > l0 && right.size() == r0;
                    sideOnly[m][1] = right.size() > r0 && left.size() == l0;
                    if (sideLogOdds(all, err) >= bar && copyLogOdds(all, err) >= bar) copy = true;
                    if (bases && all.size() >= 50 && wrong * 5 <= all.size() && !copy)
                        for (const auto& o : all) { ++me.bases[static_cast<size_t>(o.second)]; me.errors[static_cast<size_t>(o.second)] += !o.first; }
                }
                const double l = sideLogOdds(left, err), r = sideLogOdds(right, err);
                Evidence& e = me.ev[win];
                if (near) ++e.fragments;
                const bool contra = cross && ((l >= bar && r <= -bar) || (r >= bar && l <= -bar));
                if (contra) { ++e.contra; continue; }
                if (copy || (cross && l <= -bar && r <= -bar)) { if (near) me.copies[win].push_back(differs); continue; }
                const double otherLeft = left.empty() ? 0 : besideLeft + copyLogOdds(left, err), otherRight = right.empty() ? 0 : besideRight + copyLogOdds(right, err);
                if (std::max(otherLeft, otherRight) >= bar) { if (near) me.copies[win].push_back(differs); continue; }
                // It may as well come from the other place; or the read that crosses does not itself show both sides. (Its mate
                // shows only that the flanks are near each other, and so are two neighbours.)
                if (std::max(otherLeft, otherRight) > 0 || (cross && l >= bar && r >= bar && !across)) { if (near) ++e.unsure; continue; }
                if (cross && l >= bar && r >= bar) {
                    Molecule o;
                    for (int m = 0; m < 2; ++m) {
                        if (base[m].empty() || (m == 1 && !pair)) continue;
                        const int side = mate[m] ? (mate[m]->reverse ? 1 : 0) : (mate[1 - m]->reverse ? 0 : 1);
                        o.read[side] = true;
                        if (mate[m]) { o.placed[side] = true; o.at[side] = mate[m]->reverse ? mate[m]->start + static_cast<long>(base[m].size()) : mate[m]->start; }
                        for (size_t p = 0; p < 32; ++p) o.word[side] = (o.word[side] << 2) | static_cast<uint64_t>(p < base[m].size() ? std::max(0, code(base[m][p])) : 0);
                    }
                    me.agree[win].push_back(o);
                }
                else if (!cross && mate[0] && mate[1] && l >= bar && r >= bar) {
                    // The left mate runs forward and the right one back.
                    const int a = mate[0]->reverse ? 1 : 0;
                    if (sideOnly[a][0] && sideOnly[1 - a][1]) ++e.straddle;
                }
                if (bases) continue;
                auto& col = me.columns[win];
                const long c0 = columnBegin(j), c1 = columnEnd(j);
                if (col.empty()) col.assign(static_cast<size_t>(c1 - c0), {{0, 0, 0, 0}});
                for (int m = 0; m < 2; ++m) {
                    if (!mate[m]) continue;
                    const long len = static_cast<long>(base[m].size()), lo = std::max({c0, from, mate[m]->start}), hi = std::min({c1, to, mate[m]->start + len});
                    for (long p = lo; p < hi; ++p) {
                        const long i = mate[m]->reverse ? len - 1 - (p - mate[m]->start) : p - mate[m]->start;
                        int b = code(base[m][static_cast<size_t>(i)]);
                        if (b < 0) continue;
                        if (mate[m]->reverse) b = 3 - b;
                        const double q = err.wrong[static_cast<size_t>(qual[m][static_cast<size_t>(i)])];
                        if (const Aligned* o = mate[1 - m]) {   // both mates show it: one molecule, one vote, by the better base
                            const long on = static_cast<long>(base[1 - m].size()), oi = o->reverse ? on - 1 - (p - o->start) : p - o->start;
                            const int ob = oi >= 0 && oi < on ? code(base[1 - m][static_cast<size_t>(oi)]) : -1;
                            if (ob >= 0) {
                                const double oq = err.wrong[static_cast<size_t>(qual[1 - m][static_cast<size_t>(oi)])];
                                if (oq < q || (oq == q && (m == 1 || (o->reverse ? 3 - ob : ob) != b))) continue;
                            }
                        }
                        const int64_t same = std::lround(1000 * std::log(1 - q)), other = std::lround(1000 * std::log(q / 3));
                        for (int c = 0; c < 4; ++c) col[static_cast<size_t>(p - c0)][static_cast<size_t>(c)] += c == b ? same : other;
                    }
                }
            }
        }
    };
    WorkerPool pool;
    for (size_t t = 1; t < nt; ++t) pool.emplace_back(work, t);
    work(0);
    for (auto& th : pool) th.join();
    for (size_t w = 0; w < js.size(); ++w) {
        std::vector<std::array<int64_t, 4>> col(bases ? 0 : static_cast<size_t>(columnEnd(js[w]) - columnBegin(js[w])), {{0, 0, 0, 0}});
        std::vector<std::vector<uint32_t>> copies;
        std::vector<Molecule> agree;
        for (const Local& me : locals) {
            Evidence& e = out[w];
            const Evidence& o = me.ev[w];
            e.contra += o.contra; e.straddle += o.straddle; e.fragments += o.fragments; e.unsure += o.unsure;
            agree.insert(agree.end(), me.agree[w].begin(), me.agree[w].end());
            for (const auto& c : me.copies[w]) copies.push_back(c);
            for (size_t p = 0; p < me.columns[w].size(); ++p) for (size_t c = 0; c < 4; ++c) col[p][c] += me.columns[w][p][c];
        }
        out[w].agree = molecules(agree);
        out[w].duplicates = static_cast<uint32_t>(agree.size()) - out[w].agree;
        // Another copy is a sequence: two fragments show the same differences. What one read shows alone is a failing read.
        std::vector<uint32_t> shown;
        for (auto& c : copies) {
            ::steady::sort(c.begin(), c.end());
            c.erase(std::unique(c.begin(), c.end()), c.end());
            shown.insert(shown.end(), c.begin(), c.end());
        }
        ::steady::sort(shown.begin(), shown.end());
        for (const auto& c : copies) {
            size_t twice = 0;
            for (uint32_t d : c)
                if (std::upper_bound(shown.begin(), shown.end(), d) - std::lower_bound(shown.begin(), shown.end(), d) >= 2)
                    twice += d / 4 + 1 == js[w].wBegin || d / 4 == js[w].wEnd ? 2 : 1;   // beside W one difference is enough
            if (twice >= 2) ++out[w].otherCopy;
        }
        for (size_t p = 0; p < col.size(); ++p) {
            const int c = code(js[w].seq[static_cast<size_t>(columnBegin(js[w])) + p]);
            if (c >= 0 && *std::max_element(col[p].begin(), col[p].end()) > col[p][static_cast<size_t>(c)]) out[w].baseDoubt = true;
        }
    }
    if (bases) for (const Local& me : locals) for (size_t q = 0; q < bases->size(); ++q) { (*bases)[q] += me.bases[q]; (*errors)[q] += me.errors[q]; }
    return out;
}

Model learn(const SequenceStore& reads, const std::vector<std::string>& carry, size_t w, int threads) {
    Model m;
    if (!reads.hasSequencedQualities() || w == 0) return m;
    bool qualities = false;   // reads from a FASTA file have none, and a guessed error rate decides no join
    for (size_t r = 0; r < reads.size() && !qualities; ++r) qualities = reads.length(r) > 0 && reads.sequencedQualityAt(r, 0) >= 0;
    if (!qualities) return m;
    const size_t flank = reads.maxReadLength(), need = w + 4 * flank;
    size_t total = 0;
    for (const std::string& c : carry) if (c.size() >= need) total += c.size() - need + 1;
    if (total == 0) return m;
    std::vector<Junction> known, splice;
    const double step = std::max(static_cast<double>(w + 2 * flank), static_cast<double>(total) / static_cast<double>(kPlaces));
    size_t before = 0;
    double next = step / 2;
    for (const std::string& c : carry) {
        if (c.size() < need) continue;
        const size_t room = c.size() - need + 1;
        for (; next < static_cast<double>(before + room); next += step) {
            const size_t at = static_cast<size_t>(next) - before + flank;   // one read length away from the contig end
            known.push_back({c.substr(at, w + 2 * flank), flank, flank + w});
        }
        before += room;
    }
    for (size_t i = 0; i < known.size(); ++i) {
        const Junction& a = known[i];
        const Junction& b = known[(i + known.size() / 2) % known.size()];
        splice.push_back({a.seq.substr(0, a.wEnd) + b.seq.substr(b.wEnd), a.wBegin, a.wEnd});
    }
    m.controls = known.size();
    m.decoys = splice.size();
    if (m.controls < kMinPlaces) return m;
    Tally bases{}, errors{};
    collect(reads, known, ErrorModel(), threads, &bases, &errors);
    m.err.learn(bases, errors);
    Tally unused{}, unusedErrors{};
    const std::vector<Evidence> k = collect(reads, known, m.err, threads, &unused, &unusedErrors),
                                d = collect(reads, splice, m.err, threads, &unused, &unusedErrors);

    // Two kinds of known places: without and with reads of another copy.
    double lowRate = 0.005, highRate = 0.5, share = 0.05;
    std::vector<double> repeated(k.size(), 0.0);
    for (int round = 0; round < 60; ++round) {
        double sy = 1, sn = 2 / 0.01, hy = 1, hn = 2, hs = 1;
        for (size_t i = 0; i < k.size(); ++i) {
            const double n = std::max(k[i].fragments, k[i].otherCopy), y = k[i].otherCopy;
            const double h = std::log(share) + logBinomial(y, n, highRate), l = std::log1p(-share) + logBinomial(y, n, lowRate);
            const double p = 1 / (1 + std::exp(l - h));
            repeated[i] = p;
            hs += p; hy += p * y; hn += p * n; sy += (1 - p) * y; sn += (1 - p) * n;
        }
        share = hs / (static_cast<double>(k.size()) + 2);
        lowRate = sy / sn;
        highRate = std::max(0.05, std::min(0.95, hy / hn));
    }
    double contra = 1, votes = 2, across = 0, pairs = 0;
    for (size_t i = 0; i < k.size(); ++i) {
        const double n = k[i].agree + k[i].contra;
        contra += (1 - repeated[i]) * k[i].contra;
        votes += (1 - repeated[i]) * n;
        across += (1 - repeated[i]) * n;
        pairs += (1 - repeated[i]) * k[i].straddle;
        m.controlVotes += k[i].agree + k[i].contra;
    }
    m.eta = contra / votes;
    m.stray = lowRate;
    m.crossing = pairs >= static_cast<double>(kMinVotes) ? across / pairs : 0;
    double agree = 1, dv = 2, accidents = 1;
    for (const Evidence& e : d) { agree += e.agree; accidents += e.straddle; dv += e.agree + e.contra; m.decoyVotes += e.agree + e.contra; }
    m.chance = agree / dv;
    m.accident = accidents / static_cast<double>(d.size() + 1);
    m.repeatShare = share;
    m.repeatRate = highRate;
    m.ready = m.controlVotes >= kMinVotes && m.decoyVotes >= kMinVotes && m.eta < 0.2 && m.chance < 0.2;
    for (const Evidence& e : k) m.controlsKept += keeps(e, m);
    for (const Evidence& e : d) m.decoysKept += keeps(e, m);
    // The rule is tried on what is known to be wrong: more than one splice in a hundred kept, and it does not act.
    if (m.decoysKept * 100 > m.decoys) m.ready = false;
    return m;
}

std::vector<char> judge(const SequenceStore& reads, const std::vector<std::string>& carry, const std::vector<CarryRun>& runs, int k,
                        int widestK, int threads, bool act, bool verbose, Model& m) {
    std::vector<char> keep(runs.size(), 0);
    if (runs.empty()) return keep;
    const size_t K = static_cast<size_t>(k);
    std::vector<size_t> shared;
    for (const CarryRun& r : runs) shared.push_back(K - 1 - (r.last - r.first + 1));
    if (!m.ready) {
        // The widest word of the run: there the fewest fragments cross per straddling pair, so smaller words are judged with care.
        m = learn(reads, carry, static_cast<size_t>(std::max(k, widestK)) - 1, threads);
        if (verbose)
            std::fprintf(stderr, "  k=%-3d [ladder-learn] ready=%d eta=%.5f chance=%.5f stray=%.5f repeat_share=%.3f repeat_rate=%.3f accident=%.4f crossing=%.2f known=%zu/%zu votes=%zu "
                         "splices=%zu/%zu votes=%zu\n", k, m.ready ? 1 : 0, m.eta, m.chance, m.stray, m.repeatShare, m.repeatRate, m.accident, m.crossing,
                         m.controlsKept, m.controls, m.controlVotes, m.decoysKept, m.decoys, m.decoyVotes);
    }
    if (!m.ready) return keep;
    const size_t flank = reads.maxReadLength();
    constexpr size_t kBatch = 1000;   // junctions per pass, for the memory of the base votes
    size_t kept = 0;
    for (size_t b = 0; b < runs.size(); b += kBatch) {
        std::vector<Junction> js;
        const size_t end = std::min(runs.size(), b + kBatch);
        for (size_t i = b; i < end; ++i) {
            const std::string& c = carry[runs[i].contig];
            const size_t w0 = runs[i].last + 1, w1 = runs[i].first + K - 1;   // the shared word (empty for a run of k-1)
            const size_t from = w0 > flank ? w0 - flank : 0, to = std::min(c.size(), w1 + flank);
            js.push_back({c.substr(from, to - from), w0 - from, w1 - from});
        }
        const std::vector<Evidence> ev = collect(reads, js, m.err, threads);
        for (size_t i = b; i < end; ++i) {
            const Evidence& e = ev[i - b];
            const bool yes = keeps(e, m);
            keep[i] = yes && act;
            kept += yes;
            if (verbose)
                std::fprintf(stderr, "  k=%-3d [ladder-run] %s shared=%zu agree=%u duplicates=%u contra=%u straddle=%u unsure=%u other_copy=%u fragments=%u base_doubt=%d log_odds=%.2f "
                             "contig_length=%zu at=%zu left=%s right=%s\n", k, yes ? "keep" : "withhold", shared[i], e.agree, e.duplicates, e.contra, e.straddle, e.unsure, e.otherCopy,
                             e.fragments, e.baseDoubt ? 1 : 0, junctionLogOdds(e, m), carry[runs[i].contig].size(), runs[i].last + 1,
                             js[i - b].seq.substr(js[i - b].wBegin > 60 ? js[i - b].wBegin - 60 : 0, std::min<size_t>(60, js[i - b].wBegin)).c_str(), js[i - b].seq.substr(js[i - b].wEnd, 60).c_str());
        }
    }
    if (verbose) std::fprintf(stderr, "  k=%-3d [ladder] runs=%zu kept=%zu acts=%d\n", k, runs.size(), kept, act ? 1 : 0);
    return keep;
}

}}  // namespace ts::ladder
