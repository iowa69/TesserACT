#include "lost_arms.h"

#include "sorted_parts.h"
#include "steady_sort.h"
#include "word_tables.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace ts {
namespace lostarms {

namespace {

constexpr int kWord = 31;       // the anchoring word of the resolver
constexpr uint64_t kMask = (uint64_t{1} << (2 * kWord)) - 1;

// one(canonical word, its first letter, the word itself is the canonical one)
template <typename S, typename F> void wordsOf(const S& s, F one) {
    uint64_t f = 0, r = 0;
    int have = 0;
    for (size_t p = 0; p < s.size(); ++p) {
        const int c = s[p] < 4 ? s[p] : baseCode(static_cast<char>(s[p]));
        if (c < 0) { have = 0; continue; }
        f = ((f << 2) | static_cast<uint64_t>(c)) & kMask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kWord - 1)));
        if (++have >= kWord) one(std::min(f, r), p + 1 - kWord, f <= r);
    }
}

using Codes = std::vector<int8_t>;      // a read, 0..3 or -1

// A stretch of a read that is letter for letter the unitig's own: [from, to) of the unitig, beginning at `at` of the read.
struct Run {
    uint32_t unitig, from, to, at;
    uint32_t end() const { return at + (to - from); }
};

// The stretches of `s` that hold a word standing at one place of the graph, in the unitig's own direction only.
void runsOf(const UnitigGraph& g, const UniqueWords& idx, const Codes& s, std::vector<Run>& out) {
    out.clear();
    const uint32_t n = static_cast<uint32_t>(s.size());
    uint32_t turned = 0;                                                            // words that begin before this letter stand in the other direction, or at several places
    wordsOf(s, [&](uint64_t w, size_t start, bool forward) {
        const uint32_t rp = static_cast<uint32_t>(start);
        if (rp < turned || (!out.empty() && rp + kWord <= out.back().end())) return;     // ... inside the last stretch
        const uint64_t at = idx.find(w);
        if (at == UniqueWords::kNone) return;
        const uint32_t u = static_cast<uint32_t>(at >> 33), pos = static_cast<uint32_t>((at >> 1) & 0xffffffffu);
        const std::string& q = g.nodes[u].seq;
        if (((at & 1) == 0) != forward) {                                           // the other direction has its own turn,
            uint32_t end = rp + kWord;                                              // and as far as the read goes on like this unitig, so have its words
            for (uint32_t left = pos; left > 0 && end < n && s[end] >= 0 && baseCode(q[left - 1]) == 3 - s[end]; --left) ++end;
            turned = end - kWord + 1;
            return;
        }
        uint32_t least = 0, leastRead = 0;                                          // where the stretch before it ends
        if (!out.empty() && out.back().unitig == u) {
            least = out.back().to; leastRead = out.back().end();
            if (rp < leastRead || pos < least) return;                              // they overlap in one of the two: says nothing
        }
        Run x{u, pos, pos + kWord, rp};
        while (x.from > least && x.at > leastRead && s[x.at - 1] >= 0 && baseCode(q[x.from - 1]) == s[x.at - 1]) { --x.from; --x.at; }
        uint32_t e = rp + kWord;
        while (x.to < q.size() && e < n && s[e] >= 0 && baseCode(q[x.to]) == s[e]) { ++x.to; ++e; }
        out.push_back(x);
    });
}

bool oneLetter(const Place& p) { return p.to - p.from == 1 && p.letters.size() == 1; }
auto keyOf(const Place& p) { return std::tie(p.unitig, p.from, p.to, p.letters); }
bool before(const Place& a, const Place& b) { return keyOf(a) < keyOf(b); }

// one(part, read, turned) for every read in both directions, and ended(part, template) after each template
template <typename F, typename E> void eachTemplate(const SequenceStore& reads, size_t parts, int threads, F one, E ended) {
    const size_t paired = reads.paired() ? reads.pairedReads() : 0, total = paired / 2 + (reads.size() - paired);
    shareOut(parts, threads, [&](size_t part) {
        Codes s, t;
        for (size_t q = total * part / parts; q < total * (part + 1) / parts; ++q) {
            const size_t first = q < paired / 2 ? 2 * q : paired + (q - paired / 2), last = q < paired / 2 ? first + 1 : first;
            for (size_t r = first; r <= last; ++r) {
                const uint32_t n = reads.length(r);
                s.resize(n); t.resize(n);
                for (uint32_t p = 0; p < n; ++p) {
                    const int c = reads.baseAt(r, p);
                    s[p] = static_cast<int8_t>(c);
                    t[n - 1 - p] = static_cast<int8_t>(c < 0 ? -1 : 3 - c);
                }
                one(part, s, false);
                one(part, t, true);
            }
            ended(part, static_cast<uint32_t>(q));
        }
    });
}

// The letters a place would have, going away from its left side or, with `back`, from its right side.
int ownAt(const std::string& q, const Place& p, size_t i, bool back) {
    if (!back) return p.from + i < q.size() ? baseCode(q[p.from + i]) : -1;
    return i < p.to ? baseCode(q[p.to - 1 - i]) : -1;
}
int otherAt(const std::string& q, const Place& p, size_t i, bool back) {
    const size_t n = p.letters.size();
    if (i < n) return baseCode(back ? p.letters[n - 1 - i] : p.letters[i]);
    i -= n;
    if (!back) return p.to + i < q.size() ? baseCode(q[p.to + i]) : -1;
    return i < p.from ? baseCode(q[p.from - 1 - i]) : -1;
}
// Letters behind the place, back from its right side, that both readings share: the place could as well end that much earlier.
size_t sharedTail(const std::string& q, const Place& p) {
    size_t i = 0;
    for (int a; (a = ownAt(q, p, i, true)) >= 0 && a == otherAt(q, p, i, true);) ++i;
    return i;
}

// What a stretch of a read says at a place: 1 the unitig's own letters, 2 the other ones, all of them, 0 nothing.
int says(const std::string& q, const Place& p, size_t tail, const Run& x, const Codes& s) {
    const bool back = p.from <= x.from;                      // letters won begin where the stretch behind them does
    size_t i = 0;
    int64_t at;
    if (!back) {
        if (p.from > x.to) return 0;
        if (p.from < x.to) return 1;                         // the first letter differs, and the read holds the unitig's
        at = x.end();
    } else {
        if (x.from + tail > p.to || x.to + tail < p.to) return 0;
        if (x.from + tail < p.to) return 1;
        i = tail;
        at = static_cast<int64_t>(x.at) - 1;
    }
    const size_t first = i;
    for (; i < std::max<size_t>(p.letters.size(), first + 1); ++i, at += back ? -1 : 1) {
        if (at < 0 || at >= static_cast<int64_t>(s.size()) || s[static_cast<size_t>(at)] < 0 || s[static_cast<size_t>(at)] != otherAt(q, p, i, back)) return 0;
    }
    return 2;
}

// The letters of a read beyond a stretch whose other side no word anchors, against the unitig's, letter for letter: one(place in the read, place in
// the unitig) where they differ. Only as far as the read is seen to lie there: the last difference is followed by letters that agree, so many that
// chance does not do it at any place a read could take (`enough`), and that agree nowhere near by when shifted, as they would behind a lost or
// won letter in a tandem.
template <typename F> void beyond(const std::string& q, const Run& x, const Codes& s, int step, size_t enough, F one) {
    std::vector<std::pair<int64_t, int64_t>> differ;
    int64_t at = step > 0 ? x.end() : static_cast<int64_t>(x.at) - 1, pos = step > 0 ? x.to : static_cast<int64_t>(x.from) - 1;
    const auto letter = [&](int64_t i) { return i >= 0 && i < static_cast<int64_t>(q.size()) ? baseCode(q[static_cast<size_t>(i)]) : -1; };
    const auto inside = [&](int64_t a, int64_t b) { return a >= 0 && a < static_cast<int64_t>(s.size()) && b >= 0 && b < static_cast<int64_t>(q.size()) && s[static_cast<size_t>(a)] >= 0; };
    size_t good = 0;
    int64_t run = 0;                                         // letters that agree, up to here
    const auto settle = [&](int64_t end) {                   // `end`: behind the last of them, in the read
        if (differ.empty() || run < static_cast<int64_t>(enough)) return;
        const int64_t shift = pos - at;                      // the same all along
        for (int64_t d = 1; d < run; ++d) for (const int64_t by : {d, -d}) {
            int64_t i = 1;
            while (i <= run && s[static_cast<size_t>(end - step * i)] == letter(end - step * i + shift + by)) ++i;
            if (i > run) return;
        }
        good = differ.size();
    };
    for (; inside(at, pos); at += step, pos += step) {
        if (s[static_cast<size_t>(at)] == letter(pos)) { ++run; continue; }
        settle(at);
        differ.push_back({at, pos});
        run = 0;
    }
    settle(at);
    for (size_t i = 0; i < good; ++i) one(static_cast<size_t>(differ[i].first), static_cast<uint32_t>(differ[i].second));
}

double logChoose(double n, double k) { return std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1); }
double logErrors(double n, double m) { return -m + n * std::log(m) - std::lgamma(n + 1); }      // n single errors where m are expected
// The three readings of a place, in logarithm and without their shares: single errors, one strand misread, another genome.
struct Readings { double error, strand, real; };
Readings readingsOf(double of, double ob, double nf, double nb, const Rates& r) {      // other letters forward and back, all templates forward and back
    const double e = r.error / 3, floor = 1e-3;                                         // to one of three other letters
    const double ef = logErrors(of, std::max(nf, floor) * e), eb = logErrors(ob, std::max(nb, floor) * e);
    const double sf = -std::log(nf + 1) + eb, sb = -std::log(nb + 1) + ef, top = std::max(sf, sb);
    const double n = nf + nb, o = of + ob;
    return {ef + eb, top + std::log(std::exp(sf - top) + std::exp(sb - top)) - std::log(2.0), logChoose(nf, of) + logChoose(nb, ob) - logChoose(n, o) - std::log(n + 1)};
}

}  // namespace

double chanceReal(const uint32_t other[2], const uint32_t own[2], const Rates& r) {
    if (other[0] + other[1] == 0) return 0;
    const Readings x = readingsOf(other[0], other[1], other[0] + own[0], other[1] + own[1], r);
    const double a = std::log(r.real) + x.real, b = std::log(r.strand) + x.strand, c = std::log1p(-r.real - r.strand) + x.error;
    return 1 / (1 + std::exp(b - a) + std::exp(c - a));
}

Rates learn(const std::vector<Place>& places, const std::vector<std::pair<double, double>>& letters, double error) {
    Rates r;
    if (error > 0) r.error = error;
    struct Case { Readings is; double count, real, strand; };
    std::vector<Case> cases;                                 // most places are misread letters: millions with a few thousand different counts
    std::vector<uint32_t> caseOf;                            // of the places and the depths, in order
    std::unordered_map<uint64_t, uint32_t> known;
    for (const Place& p : places) if (p.other[0] + p.other[1] > 0) {
        const uint32_t most = std::max({p.other[0], p.other[1], p.own[0], p.own[1]});
        const uint64_t key = uint64_t{p.other[0]} << 48 | uint64_t{p.other[1]} << 32 | uint64_t{p.own[0]} << 16 | p.own[1];
        const uint32_t next = static_cast<uint32_t>(cases.size()), at = most < (1u << 16) ? known.emplace(key, next).first->second : next;
        if (at == next) cases.push_back({readingsOf(p.other[0], p.other[1], p.other[0] + p.own[0], p.other[1] + p.own[1], r), 1.0, 0, 0});
        caseOf.push_back(at);
    }
    if (cases.empty()) return r;
    std::map<long, double> same;                             // stretches of equal depth together
    for (const auto& l : letters) same[std::lround(l.first)] += l.second;
    for (const auto& l : same) {
        caseOf.push_back(static_cast<uint32_t>(cases.size()));
        cases.push_back({readingsOf(0, 0, 0.5 * static_cast<double>(l.first), 0.5 * static_cast<double>(l.first), r), l.second, 0, 0});
    }
    for (int it = 0; it < 1000; ++it) {                      // the shares under which the sample is most probable
        for (Case& c : cases) {
            const double a = std::log(r.real) + c.is.real, b = std::log(r.strand) + c.is.strand, e = std::log1p(-r.real - r.strand) + c.is.error;
            const double top = std::max({a, b, e}), x = std::exp(a - top), y = std::exp(b - top), z = std::exp(e - top);
            c.real = c.count * x / (x + y + z);
            c.strand = c.count * y / (x + y + z);
        }
        double real = 0, strand = 0, all = 0;                // one by one: sums of rounded numbers depend on their order
        for (const uint32_t at : caseOf) {
            real += cases[at].real;
            strand += cases[at].strand;
            all += cases[at].count;
        }
        const double nextReal = (real + 1) / (all + 3), nextStrand = (strand + 1) / (all + 3);
        const bool still = std::fabs(nextReal / r.real - 1) + std::fabs(nextStrand / r.strand - 1) < 1e-6;
        r.real = nextReal;
        r.strand = nextStrand;
        if (still) break;
    }
    return r;
}

// The other letters of a place and of the next one: on the same genome (a read that shows one alone has lost the other: `alone`), or not always (any share).
static std::pair<double, double> togetherOrNot(const Place& p, const Rates& r) {
    const double a = p.both + p.first, b = p.both + p.second;
    return {(a > 0 ? logErrors(p.first, a * r.alone) : 0) + (b > 0 ? logErrors(p.second, b * r.alone) : 0), -std::log(a + 1) - std::log(b + 1)};
}
double chanceTogether(const Place& p, const Rates& r) {
    const auto x = togetherOrNot(p, r);
    return 1 / (1 + std::exp(std::log1p(-r.together) + x.second - std::log(r.together) - x.first));
}

std::vector<Place> find(const UnitigGraph& g, const SequenceStore& reads, int threads, double error, double bar, Rates& rates, std::vector<Voice>* voices) {
    const UniqueWords idx(g, kWord, threads);
    const size_t parts = static_cast<size_t>(std::max(1, threads)) * 8;
    std::vector<std::vector<Place>> seen(parts);
    std::vector<std::vector<Run>> runs(parts);
    eachTemplate(reads, parts, threads, [&](size_t part, const Codes& s, bool) {
        runsOf(g, idx, s, runs[part]);
        size_t enough = 1;                                   // a read can take any place within its own length of the right one, on either side
        for (double chance = 2.0 * static_cast<double>(s.size()) / 4; chance > 1 - bar; chance /= 4) ++enough;
        for (size_t i = 0; i < runs[part].size(); ++i) {
            const Run& x = runs[part][i];
            const auto one = [&](size_t at, uint32_t pos) {
                Place p;
                p.unitig = x.unitig; p.from = pos; p.to = pos + 1; p.letters = "ACGT"[s[at]];
                seen[part].push_back(std::move(p));
            };
            if (i == 0 || runs[part][i - 1].unitig != x.unitig) beyond(g.nodes[x.unitig].seq, x, s, -1, enough, one);
            if (i + 1 == runs[part].size() || runs[part][i + 1].unitig != x.unitig) beyond(g.nodes[x.unitig].seq, x, s, 1, enough, one);
        }
        for (size_t i = 1; i < runs[part].size(); ++i) {
            const Run &a = runs[part][i - 1], &b = runs[part][i];
            if (a.unitig != b.unitig) continue;
            Place x;
            x.unitig = a.unitig; x.from = a.to; x.to = b.from;
            bool clear = true;
            for (uint32_t p = a.end(); p < b.at && clear; ++p) {
                clear = s[p] >= 0;
                if (clear) x.letters += "ACGT"[s[p]];
            }
            if (!clear) continue;
            if (x.to - x.from != x.letters.size()) { seen[part].push_back(std::move(x)); continue; }
            // letters in place of letters: each has to be proven by itself, a misread one beside a real one is not real
            for (uint32_t i = 0; i < x.letters.size(); ++i) if (x.letters[i] != g.nodes[x.unitig].seq[x.from + i]) {
                Place one;
                one.unitig = x.unitig; one.from = x.from + i; one.to = one.from + 1; one.letters = x.letters[i];
                seen[part].push_back(std::move(one));
            }
        }
    }, [](size_t, uint32_t) {});
    std::vector<Place> all = sortedParts(seen, threads, before, true);

    // What every template says at each of them.
    std::vector<size_t> first(g.nodes.size() + 1, 0);
    for (const Place& p : all) ++first[p.unitig + 1];
    for (size_t u = 0; u < g.nodes.size(); ++u) first[u + 1] += first[u];
    std::vector<size_t> tail(all.size()), longest(g.nodes.size(), 0);
    const auto eachPlace = [&](auto one) { shareOut((all.size() + 4095) / 4096, threads, [&](size_t b) { for (size_t i = b * 4096; i < std::min(all.size(), (b + 1) * 4096); ++i) one(i); }); };
    eachPlace([&](size_t i) { tail[i] = sharedTail(g.nodes[all[i].unitig].seq, all[i]); });
    for (const Place& p : all) longest[p.unitig] = std::max<size_t>(longest[p.unitig], p.to - p.from);
    std::vector<std::atomic<uint32_t>> count(4 * all.size());     // own letters forward and back, other letters forward and back
    for (auto& x : count) x.store(0, std::memory_order_relaxed);
    std::vector<std::atomic<uint64_t>> covered(g.nodes.size());
    for (auto& x : covered) x.store(0, std::memory_order_relaxed);
    using Said = std::vector<std::pair<uint32_t, int>>;     // place, and 1 its own letters, 2 the other ones
    struct Word { uint32_t place; int what; bool turned; };
    std::vector<std::vector<Word>> now(parts);
    std::vector<std::vector<Said>> told(parts);              // the templates with other letters somewhere
    // heard(part, template, words): at every place that a template speaks of and is not of two minds about, sorted by place; both reads of a pair count once.
    const auto listen = [&](auto heard) { eachTemplate(reads, parts, threads, [&](size_t part, const Codes& s, bool turned) {
        runsOf(g, idx, s, runs[part]);
        const std::vector<Run>& R = runs[part];
        for (size_t r = 0; r < R.size(); ++r) {
            const Run& x = R[r];
            const std::string& q = g.nodes[x.unitig].seq;
            covered[x.unitig].fetch_add(x.to - x.from, std::memory_order_relaxed);
            const auto begin = all.begin() + static_cast<long>(first[x.unitig]), end = all.begin() + static_cast<long>(first[x.unitig + 1]);
            const auto from = [&](uint32_t v) { return std::lower_bound(begin, end, v, [](const Place& p, uint32_t w) { return p.from < w; }); };
            const auto tell = [&](std::vector<Place>::const_iterator it, int what) { now[part].push_back({static_cast<uint32_t>(it - all.begin()), what, turned}); };
            for (auto it = from(x.from - static_cast<uint32_t>(std::min<size_t>(x.from, longest[x.unitig]))); it != end && it->from <= x.to; ++it) {
                if (oneLetter(*it)) { if (it->from >= x.from && it->from < x.to) tell(it, 1); }
                else if (const int what = says(q, *it, tail[static_cast<size_t>(it - all.begin())], x, s)) tell(it, what);
            }
            // Beyond the stretch, letter against letter, as long as the read differs only where a place is known.
            const auto walk = [&](int64_t pos, int64_t at, int step, int64_t stop) {
                for (; at != stop && pos >= 0 && pos < static_cast<int64_t>(q.size()); at += step, pos += step) {
                    const int c = s[static_cast<size_t>(at)];
                    const bool own = c >= 0 && c == baseCode(q[static_cast<size_t>(pos)]);
                    bool known = own;
                    for (auto it = from(static_cast<uint32_t>(pos)); it != end && it->from == pos; ++it) {
                        if (!oneLetter(*it) || (!own && baseCode(it->letters[0]) != c)) continue;
                        tell(it, own ? 1 : 2);
                        known = true;
                    }
                    if (!known) return;
                }
            };
            const bool before = r > 0 && R[r - 1].unitig == x.unitig, after = r + 1 < R.size() && R[r + 1].unitig == x.unitig;
            if (!after || R[r + 1].from - x.to == R[r + 1].at - x.end()) walk(x.to, x.end(), 1, after ? R[r + 1].at : static_cast<int64_t>(s.size()));
            if (!before) walk(static_cast<int64_t>(x.from) - 1, static_cast<int64_t>(x.at) - 1, -1, -1);
        }
    }, [&](size_t part, uint32_t which) {
        std::vector<Word>& n = now[part];
        std::stable_sort(n.begin(), n.end(), [](const Word& a, const Word& b) { return a.place < b.place; });
        size_t clear = 0;
        for (size_t i = 0, e; i < n.size(); i = e) {
            bool agree = true;
            for (e = i + 1; e < n.size() && n[e].place == n[i].place; ++e) agree = agree && n[e].what == n[i].what;
            if (agree) n[clear++] = n[i];
        }
        n.resize(clear);
        heard(part, which, n);
        n.clear();
    }); };
    listen([&](size_t part, uint32_t, const std::vector<Word>& n) {
        Said clear;
        bool any = false;
        for (const Word& w : n) {
            clear.push_back({w.place, w.what});
            count[4 * w.place + (w.what == 2 ? 2 : 0) + (w.turned ? 1 : 0)].fetch_add(1, std::memory_order_relaxed);
            any = any || w.what == 2;
        }
        if (any && clear.size() > 1) told[part].push_back(std::move(clear));
    });
    for (size_t i = 0; i < all.size(); ++i) for (int t = 0; t < 2; ++t) {
        all[i].own[t] = count[4 * i + static_cast<size_t>(t)].load(std::memory_order_relaxed);
        all[i].other[t] = count[4 * i + 2 + static_cast<size_t>(t)].load(std::memory_order_relaxed);
    }
    std::vector<std::pair<double, double>> letters;          // of every unitig: templates at a letter, letters without a place
    for (size_t u = 0; u < g.nodes.size(); ++u) {
        const double n = static_cast<double>(g.nodes[u].seq.size()), here = static_cast<double>(first[u + 1] - first[u]);
        if (!g.nodes[u].deleted && covered[u].load(std::memory_order_relaxed) > 0 && n > here) letters.push_back({static_cast<double>(covered[u].load(std::memory_order_relaxed)) / n, n - here});
    }
    rates = learn(all, letters, error);

    eachPlace([&](size_t i) { all[i].sure = chanceReal(all[i].other, all[i].own, rates); });

    // Pieces that hold two genomes: the graph forks at an end, or a letter is lost inside. How often do the two differ in them? A piece lies
    // between two differences, so that an end that forks is half a one.
    std::vector<char> two(g.nodes.size(), 0);
    {
        double differ = 1, held = 1 / rates.real, whole = 0;  // before any is seen, as often as anywhere
        for (size_t u = 0; u < g.nodes.size(); ++u) {
            if (g.nodes[u].deleted) continue;
            whole += static_cast<double>(g.nodes[u].seq.size());
            double n = 0;
            for (size_t i = first[u]; i < first[u + 1]; ++i) n += all[i].sure >= bar;
            for (int e = 0; e < 2; ++e) n += g.nodes[u].ends[e].size() > 1 ? 0.5 : 0;
            if (n == 0) continue;
            two[u] = 1;
            differ += n;
            held += static_cast<double>(g.nodes[u].seq.size());
        }
        rates.between = differ / held;
        rates.held = (held - 1 / rates.real + 1) / (whole + 2);
        rates.letters = whole;
    }

    // Proven neighbours in one unitig: do the other letters of both come together?
    std::vector<uint32_t> next(all.size(), UINT32_MAX);
    for (size_t i = 0, last = SIZE_MAX; i < all.size(); ++i) {
        if (all[i].sure < bar) continue;
        if (last != SIZE_MAX && all[last].unitig == all[i].unitig) next[last] = static_cast<uint32_t>(i);
        last = i;
    }
    for (const auto& part : told) for (const Said& t : part) for (const auto& a : t) {
        const uint32_t n = next[a.first];
        if (n == UINT32_MAX) continue;
        const auto b = std::lower_bound(t.begin(), t.end(), std::make_pair(n, 0));
        if (b == t.end() || b->first != n) continue;
        Place& p = all[a.first];
        if (a.second == 2) ++(b->second == 2 ? p.both : p.first); else p.second += b->second == 2;
    }
    // How often neighbours are one genome's, and how often a read of it shows one of the two alone: more often than the library misreads a
    // letter, for the correction of the reads turns some letters of the thin genome into those of the deep one.
    rates.alone = rates.error / 3;
    for (int it = 0; it < 1000; ++it) {
        double with = 0, n = 0, alone = rates.error / 3, shown = 1;
        for (const Place& p : all) if (p.both + p.first + p.second > 0) {
            const double x = chanceTogether(p, rates);
            with += x; n += 1;
            alone += x * (p.first + p.second);
            shown += x * (2.0 * p.both + p.first + p.second);
        }
        const double now = (with + 1) / (n + 2), still = std::fabs(now - rates.together) + std::fabs(alone / shown - rates.alone);
        rates.together = now;
        rates.alone = alone / shown;
        if (still < 1e-7) break;
    }
    if (voices) {                                            // of every letter that may be another one there: who says what
        std::vector<std::vector<Voice>> some(parts);
        std::vector<char> asked(all.size(), 0);
        Rates here = rates;
        here.real = rates.between;
        eachPlace([&](size_t i) { asked[i] = two[all[i].unitig] && chanceReal(all[i].other, all[i].own, here) > 1 - bar; });
        listen([&](size_t part, uint32_t which, const std::vector<Word>& n) {
            for (const Word& w : n) if (asked[w.place]) some[part].push_back({w.place, which, w.what == 2, w.turned});
        });
        *voices = sortedParts(some, threads, [](const Voice& a, const Voice& b) { return std::tie(a.place, a.who) < std::tie(b.place, b.who); });
    }
    return all;
}

namespace {
// An arm to put back: [from, to) of the unitig reads otherwise. `seq` and `own` are the two arms as the graph writes them.
struct Arm { uint32_t unitig; size_t from, to; std::string seq, own; double share; size_t places; bool known; size_t first; std::vector<std::pair<size_t, size_t>> between; };   // `between`: stretches of the unitig between its places, and where they stand in `seq`

// Marks the arms with a word the graph holds elsewhere: those are not lost.
void askGraph(const UnitigGraph& g, int threads, std::vector<Arm>& arms) {
    std::vector<std::pair<uint64_t, uint32_t>> asked;
    for (size_t i = 0; i < arms.size(); ++i) {
        std::unordered_set<uint64_t> mine;
        wordsOf(arms[i].own, [&](uint64_t w, size_t, bool) { mine.insert(w); });
        wordsOf(arms[i].seq, [&](uint64_t w, size_t, bool) { if (!mine.count(w)) asked.push_back({w, static_cast<uint32_t>(i)}); });
    }
    ::steady::sort(asked.begin(), asked.end());
    std::vector<std::atomic<uint8_t>> held(arms.size());
    for (auto& x : held) x.store(0, std::memory_order_relaxed);
    eachUnitig(g, threads, [&](uint32_t u) {
        wordsOf(g.nodes[u].seq, [&](uint64_t w, size_t, bool) {
            for (auto it = std::lower_bound(asked.begin(), asked.end(), std::make_pair(w, uint32_t{0})); it != asked.end() && it->first == w; ++it)
                held[it->second].store(1, std::memory_order_relaxed);
        });
    });
    for (size_t i = 0; i < arms.size(); ++i) arms[i].known = held[i].load(std::memory_order_relaxed) != 0;
}
}  // namespace

Stats putBack(UnitigGraph& g, const SequenceStore& reads, int threads, double error, double bar, bool trace) {
    Stats st;
    std::vector<Voice> voices;
    const std::vector<Place> all = find(g, reads, threads, error, bar, st.rates, &voices);
    std::vector<Place> real;
    std::vector<size_t> number;                              // of each in `all`
    for (size_t i = 0; i < all.size(); ++i) if (all[i].sure >= bar) { real.push_back(all[i]); number.push_back(i); }
    st.seen = all.size();
    st.real = real.size();
    const size_t k = static_cast<size_t>(g.k()), ov = k - 1;
    std::vector<Arm> arms;
    for (size_t a = 0, b; a < real.size(); a = b) {
        const uint32_t u = real[a].unitig;
        const std::string& q = g.nodes[u].seq;
        // Places nearer than a word of the graph are one arm: the other letters of both on one side, the unitig's own on the other.
        Place whole = real[a];
        bool tied = true;
        std::vector<std::pair<size_t, size_t>> between;
        for (b = a + 1; b < real.size() && real[b].unitig == u && real[b].from < whole.to + k; ++b) {
            const Place& n = real[b];
            tied = tied && n.from >= whole.to && chanceTogether(real[b - 1], st.rates) >= bar;
            between.push_back({whole.to, ov + whole.letters.size()});
            whole.letters += q.substr(whole.to, n.from > whole.to ? n.from - whole.to : 0) + n.letters;
            whole.to = n.to;
        }
        if (trace) for (size_t z = a; z < b; ++z)
            std::fprintf(stderr, "[lost-letters] unitig=%u len=%zu at=%u own=%s other=%s templates=%u+%u:%u+%u next=%u,%u,%u sure=%.5f group=%zu tied=%d\n", u, q.size(), real[z].from,
                         q.substr(real[z].from, real[z].to - real[z].from).c_str(), real[z].letters.c_str(), real[z].own[0], real[z].own[1], real[z].other[0], real[z].other[1], real[z].both, real[z].first, real[z].second,
                         real[z].sure, b - a, tied ? 1 : 0);
        if (!tied) { st.close += b - a; continue; }
        bool loop = false;
        for (int e = 0; e < 2; ++e) for (const Link& l : g.nodes[u].ends[e]) loop = loop || l.to == u;
        const size_t tail = sharedTail(q, whole), floor = arms.empty() || arms.back().unitig != u ? 0 : arms.back().to;
        // every piece holds a word of the graph, and so does either arm
        if (loop || whole.from < floor + k || q.size() < whole.to + k || std::min<size_t>(whole.to - whole.from, whole.letters.size()) + ov < tail + 1) { st.edge += b - a; continue; }
        double other = 0, both = 0;                           // depth of the two arms, by the templates
        for (size_t z = a; z < b; ++z) for (int t = 0; t < 2; ++t) { other += real[z].other[t]; both += real[z].other[t] + real[z].own[t]; }
        // the letters behind the place that both readings share go to the next piece
        Arm x{u, whole.from, whole.to - tail, q.substr(whole.from - ov, ov) + whole.letters + q.substr(whole.to, ov), q.substr(whole.from - ov, whole.to - tail - whole.from + 2 * ov), other / both, b - a, false, a, std::move(between)};
        x.seq.resize(x.seq.size() - tail);
        arms.push_back(std::move(x));
    }
    askGraph(g, threads, arms);
    {   // the letters that stay in doubt, and how the graph will write what is around them
        std::vector<char> done(all.size(), 0);
        for (const Arm& x : arms) if (!x.known) for (size_t z = 0; z < x.places; ++z) done[number[x.first + z]] = 1;
        size_t arm = 0;
        for (size_t v = 0, e; v < voices.size(); v = e) {
            const size_t i = voices[v].place;
            for (e = v; e < voices.size() && voices[e].place == i; ++e) {}
            if (done[i]) continue;
            const Place& p = all[i];
            const std::string& q = g.nodes[p.unitig].seq;
            Doubt d;
            d.own = q.substr(p.from, p.to - p.from); d.other = p.letters; d.sure = p.sure;
            for (size_t w = v; w < e; ++w) d.said.push_back(voices[w]);
            const auto text = [&](const std::string& s, size_t at) {
                const size_t from = at > kAround ? at - kAround : 0;
                d.texts.push_back({s.substr(from, at - from + d.own.size() + kAround), at - from});
            };
            text(q, p.from);
            while (arm < arms.size() && (arms[arm].unitig < p.unitig || (arms[arm].unitig == p.unitig && arms[arm].to + ov <= p.from))) ++arm;
            for (size_t a = arm; a < arms.size() && arms[a].unitig == p.unitig && arms[a].from < p.from + 1 + ov; ++a) {
                const Arm& x = arms[a];
                if (x.known) continue;
                if (p.to <= x.from) text(x.seq, p.from + ov - x.from);
                else if (p.from >= x.to) text(x.seq, x.seq.size() - ov + p.from - x.to);
                else for (size_t z = 0; z < x.between.size(); ++z) {         // up to the next of its places
                    const auto& [start, at] = x.between[z];
                    if (p.from >= start && p.to <= real[x.first + z + 1].from) text(x.seq, at + p.from - start);
                }
            }
            st.doubts.push_back(std::move(d));
        }
    }
    const size_t old = g.nodes.size();
    for (size_t i = 0; i < arms.size();) {
        const uint32_t u = arms[i].unitig;
        const std::string q = g.nodes[u].seq;
        const double depth = g.nodes[u].coverage;
        const std::vector<Link> out = g.nodes[u].ends[1];
        auto link = [&](uint32_t a, uint32_t b) { g.nodes[a].ends[1].push_back({b, 0}); g.nodes[b].ends[0].push_back({a, 1}); };
        g.nodes[u].ends[1].clear();
        uint32_t left = u;                                    // the piece before the arm; the first keeps the unitig's number
        size_t start = 0;
        for (; i < arms.size() && arms[i].unitig == u; ++i) {
            const Arm& x = arms[i];
            if (trace)
                std::fprintf(stderr, "[lost-arm] unitig=%u from=%zu to=%zu places=%zu share=%.3f known=%d arm=%s own=%s\n", u, x.from, x.to, x.places, x.share, x.known ? 1 : 0, x.seq.c_str(), x.own.c_str());
            if (x.known) { st.known += x.places; continue; }
            st.put += x.places;
            g.nodes[left].seq = q.substr(start, x.from - start);
            const uint32_t own = static_cast<uint32_t>(g.nodes.size());
            for (int z = 0; z < 3; ++z) g.nodes.emplace_back();
            g.nodes[own].seq = x.own;
            g.nodes[own].coverage = depth * (1 - x.share);
            g.nodes[own + 1].seq = x.seq;
            g.nodes[own + 1].coverage = depth * x.share;
            g.nodes[own + 2].coverage = depth;
            link(left, own); link(left, own + 1); link(own, own + 2); link(own + 1, own + 2);
            st.arms.push_back(x.seq);
            left = own + 2;
            start = x.to;
        }
        g.nodes[left].seq = q.substr(start);
        g.nodes[left].ends[1] = out;
        if (left != u) for (const Link& l : out) for (Link& b : g.nodes[l.to].ends[l.toEnd]) if (b.to == u && b.toEnd == 1) { b.to = left; break; }
    }
    if (trace)
        std::fprintf(stderr, "[lost-arms] places=%zu real=%zu known=%zu put=%zu close=%zu edge=%zu arms=%zu unitigs=%zu->%zu error=%.2e strand=%.2e real=%.2e together=%.4f alone=%.2e between=%.2e\n", st.seen, st.real, st.known, st.put,
                     st.close, st.edge, st.arms.size(), old, g.nodes.size(), st.rates.error, st.rates.strand, st.rates.real, st.rates.together, st.rates.alone, st.rates.between);
    return st;
}

size_t takeAway(UnitigGraph& g, const std::vector<std::string>& arms) {
    std::unordered_set<std::string> put(arms.begin(), arms.end());
    size_t n = 0;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.ends[0].size() != 1 || U.ends[1].size() != 1 || (!put.count(U.seq) && !put.count(reverseComplement(U.seq)))) continue;
        g.deleteNode(u);
        ++n;
    }
    return n;
}

void listen(std::vector<Stretch>& all, const SequenceStore& reads, int threads) {
    struct Says { uint32_t arms; uint8_t which; bool forward; };                 // which of the two, and the word itself is the canonical one
    std::vector<Arms*> asked;
    for (Stretch& s : all) for (Arms& a : s.arms) asked.push_back(&a);
    if (asked.empty()) return;
    const ValuesOf<uint64_t, Says> held(2 * kWord * asked.size(), threads, [&](auto&& give) {
        for (size_t i = 0; i < asked.size(); ++i) for (int w = 0; w < 2; ++w)
            wordsOf(asked[i]->left + asked[i]->letter[w] + asked[i]->right, [&](uint64_t word, size_t from, bool forward) {
                if (from <= asked[i]->left.size() && from + kWord > asked[i]->left.size()) give(word, {static_cast<uint32_t>(i), static_cast<uint8_t>(w), forward});
            });
    });
    std::vector<std::atomic<uint32_t>> count(4 * asked.size());
    for (auto& x : count) x.store(0, std::memory_order_relaxed);
    const size_t parts = static_cast<size_t>(std::max(1, threads)) * 8;
    std::vector<std::vector<uint32_t>> now(parts);                               // four numbers for each pair of arms
    eachTemplate(reads, parts, threads, [&](size_t part, const Codes& s, bool turned) {
        wordsOf(s, [&](uint64_t word, size_t, bool forward) {
            held.each(word, [&](const Says& x) { if (x.forward == forward) now[part].push_back(4 * x.arms + 2 * x.which + (turned ? 1 : 0)); });
        });
    }, [&](size_t part, uint32_t) {
        std::vector<uint32_t>& n = now[part];
        ::steady::sort(n.begin(), n.end());
        n.erase(std::unique(n.begin(), n.end()), n.end());
        for (size_t i = 0, e; i < n.size(); i = e) {
            for (e = i + 1; e < n.size() && n[e] / 4 == n[i] / 4; ++e) {}
            if (n[i] / 2 != n[e - 1] / 2) continue;                              // of two minds
            for (size_t q = i; q < e; ++q) count[n[q]].fetch_add(1, std::memory_order_relaxed);
        }
        n.clear();
    });
    for (size_t i = 0; i < asked.size(); ++i) for (int w = 0; w < 2; ++w) for (int t = 0; t < 2; ++t)
        asked[i]->said[w][t] = count[4 * i + 2 * static_cast<size_t>(w) + static_cast<size_t>(t)].load(std::memory_order_relaxed);
}

void weigh(std::vector<Stretch>& all, Rates& r) {
    std::vector<std::vector<Readings>> at(all.size());
    for (size_t c = 0; c < all.size(); ++c) for (const Arms& a : all[c].arms) {
        const int thin = a.said[0][0] + a.said[0][1] < a.said[1][0] + a.said[1][1] ? 0 : 1;
        const double of = a.said[thin][0], ob = a.said[thin][1];
        if (of + ob == 0) at[c].push_back({-1e300, 0, 0});                       // no read tells what made this arm; that it is there still counts
        else at[c].push_back(readingsOf(of, ob, of + a.said[1 - thin][0], ob + a.said[1 - thin][1], r));
    }
    // log(x e^a + y e^b), and with the single errors as a third
    const auto plus = [](double a, double b) { const double top = std::max(a, b); return top + std::log(std::exp(a - top) + std::exp(b - top)); };
    if (all.empty() || !(r.letters > 0)) return;
    // Misread spots known from elsewhere; the pieces that fork, and how often, these stretches among them.
    const double found = r.strand * r.letters, held = r.held * r.letters, differ = r.between * held;
    for (int it = 0; it < 100; ++it) {
        const double strand = std::log(r.strand);
        double misread = 0, less = 0, fewer = 0;
        for (size_t c = 0; c < all.size(); ++c) {
            double one = 0;
            for (const Readings& x : at[c]) one += plus(strand + x.strand, x.error);
            // How often these two genomes would differ is not known, only how often two genomes of the sample do on average.
            constexpr double kStep = 0.1;
            double two = -1e300;
            for (double rate = std::log(1e-12); rate < 0; rate += kStep) {
                const double often = std::exp(rate);
                double sum = std::log(kStep) + rate - std::log(r.between) - often / r.between - often * all[c].letters;
                for (const Readings& x : at[c]) sum += plus(rate + x.real, plus(strand + x.strand, x.error));
                two = plus(two, sum);
            }
            all[c].second = 1 / (1 + std::exp(std::log1p(-r.held) + one - std::log(r.held) - two));
            for (const Readings& x : at[c]) misread += (1 - all[c].second) * std::exp(strand + x.strand - plus(strand + x.strand, x.error));
            less += (1 - all[c].second) * all[c].letters;
            fewer += (1 - all[c].second) * static_cast<double>(at[c].size());
        }
        r.held = std::clamp((held - less) / r.letters, 1 / (r.letters + 2), 1 - 1 / (r.letters + 2));
        r.between = (std::max(0.0, differ - fewer) + 1) / (std::max(0.0, held - less) + 1 / r.real);      // as in find()
        const double next = (found + misread) / r.letters, moved = std::fabs(next / r.strand - 1);
        r.strand = next;
        if (moved < 1e-6) break;
    }
}

}  // namespace lostarms
}  // namespace ts
