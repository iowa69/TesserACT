#include "strain_letters.h"

#include "steady_sort.h"
#include "word_tables.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>

namespace ts {
namespace strainletters {

namespace {

constexpr int kWord = 31;
constexpr uint64_t kMask = (uint64_t{1} << (2 * kWord)) - 1;

// one(canonical word, its first letter, the word itself is the canonical one); `letter(i)`: 0..3, or less than 0
template <typename L, typename F> void wordsOf(size_t n, L letter, F one) {
    uint64_t f = 0, r = 0;
    int have = 0;
    for (size_t p = 0; p < n; ++p) {
        const int c = letter(p);
        if (c < 0) { have = 0; continue; }
        f = ((f << 2) | static_cast<uint64_t>(c)) & kMask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kWord - 1)));
        if (++have >= kWord) one(std::min(f, r), p + 1 - kWord, f <= r);
    }
}
template <typename F> void wordsOf(const std::string& s, F one) { wordsOf(s.size(), [&](size_t p) { return baseCode(s[p]); }, one); }

struct Copy {                    // a place of the graph that is written like a doubtful one: where its letters begin along the unitig
    uint32_t doubt, unitig;
    size_t at;
    bool reverse;
};
bool operator<(const Copy& a, const Copy& b) { return std::tie(a.doubt, a.unitig, a.at, a.reverse) < std::tie(b.doubt, b.unitig, b.at, b.reverse); }
bool operator==(const Copy& a, const Copy& b) { return std::tie(a.doubt, a.unitig, a.at, a.reverse) == std::tie(b.doubt, b.unitig, b.at, b.reverse); }

std::vector<Copy> locate(const UnitigGraph& g, int threads, const std::vector<lostarms::Doubt>& doubts) {
    struct Text { uint32_t doubt, which; size_t word; bool forward; };       // where its middle word begins
    std::vector<ValuesOf<uint64_t, Text>::Item> items;
    for (uint32_t d = 0; d < doubts.size(); ++d) for (uint32_t t = 0; t < doubts[d].texts.size(); ++t) {
        const auto& [s, at] = doubts[d].texts[t];
        if (s.size() < static_cast<size_t>(kWord)) continue;
        const size_t from = std::min(s.size() - kWord, at > kWord / 2 ? at - kWord / 2 : 0);
        wordsOf(s.substr(from, kWord), [&, t = t](uint64_t w, size_t, bool forward) { items.push_back({w, {d, t, from, forward}}); });
    }
    const ValuesOf<uint64_t, Text> texts(items, threads);
    const std::vector<size_t> group = unitigGroups(g, threads);
    std::vector<std::vector<Copy>> some(group.size() - 1);
    shareOut(some.size(), threads, [&](size_t q) {
        for (size_t u = group[q]; u < group[q + 1]; ++u) if (!g.nodes[u].deleted) {
            const std::string& s = g.nodes[u].seq;
            wordsOf(s, [&](uint64_t w, size_t p, bool forward) {
                texts.each(w, [&](const Text& t) {
                    const auto& [text, at] = doubts[t.doubt].texts[t.which];
                    const bool reverse = forward != t.forward;
                    const size_t before = reverse ? text.size() - kWord - t.word : t.word;
                    if (p < before || p - before + text.size() > s.size() || s.compare(p - before, text.size(), reverse ? reverseComplement(text) : text) != 0) return;
                    some[q].push_back({t.doubt, static_cast<uint32_t>(u), p - before + (reverse ? text.size() - at - doubts[t.doubt].own.size() : at), reverse});
                });
            });
        }
    });
    std::vector<Copy> out;
    for (const auto& x : some) out.insert(out.end(), x.begin(), x.end());
    ::steady::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// Of the letters of `a` those in which it differs from `b`, by the fewest changes that lead from one to the other: for each the letter of `b` in its
// place, N beside letters that are missing in `a`, and N for the first and the last of a stretch that `b` has not: whether the stretch is there is
// open, not what it says. 0 for all other letters.
std::string differing(const std::string& a, const std::string& b) {
    const size_t n = a.size(), m = b.size(), w = m + 1;
    std::vector<uint32_t> cost((n + 1) * w);
    for (size_t i = 0; i <= n; ++i) for (size_t j = 0; j <= m; ++j)
        cost[i * w + j] = static_cast<uint32_t>(!i ? j : !j ? i : std::min({cost[(i - 1) * w + j - 1] + (a[i - 1] != b[j - 1]), cost[(i - 1) * w + j] + 1, cost[i * w + j - 1] + 1}));
    std::string out(n, '\0');
    for (size_t i = n, j = m; i > 0 || j > 0;) {
        if (i && j && cost[i * w + j] == cost[(i - 1) * w + j - 1] + (a[i - 1] != b[j - 1])) {
            --i; --j;
            if (a[i] != b[j]) out[i] = b[j];
        } else if (i && cost[i * w + j] == cost[(i - 1) * w + j] + 1) {
            const size_t last = i;
            while (i && cost[i * w + j] == cost[(i - 1) * w + j] + 1) --i;
            out[i] = out[last - 1] = 'N';
        } else {
            --j;
            if (i && !out[i - 1]) out[i - 1] = 'N';
            if (i < n && !out[i]) out[i] = 'N';
        }
    }
    return out;
}

double logBeta(double a, double b) { return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b); }
double logChoose(double n, double k) { return std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1); }

// Among the templates that tell nothing the copy gives its share, which varies as depths do.
std::pair<double, double> looseShare(double s, double spread) {
    const double firm = std::max(1.0, 1 / (2 * spread * s * (1 - s)) - 1);
    return {firm * s, firm * (1 - s)};
}

// A place with this many templates is handed over as a doubt when `least` to `most` of them show the other letter: fewer are misread, more are
// proven and have been put back as an arm (lost_arms.cpp).
struct Range { size_t least = 1, most = 0; };
Range handedOver(size_t n, const lostarms::Rates& r, double bar) {
    lostarms::Rates two = r;
    two.real = r.between;
    Range out;
    for (size_t o = 1; o <= n; ++o) {
        const uint32_t other[2] = {static_cast<uint32_t>(o / 2), static_cast<uint32_t>(o - o / 2)}, own[2] = {static_cast<uint32_t>((n - o) / 2), static_cast<uint32_t>((n - o) - (n - o) / 2)};
        if (lostarms::chanceReal(other, own, two) <= 1 - bar) { out.least = o + 1; continue; }
        if (lostarms::chanceReal(other, own, r) >= bar) break;
        out.most = o;
    }
    return out;
}

// How often a place is handed over, for the templates that lie there: when one genome has the other letter, when two genomes run through a copy
// and one of them has it, and when none has.
struct Often { double one = 0, two = 0, none = 0; };
Often howOften(const std::vector<Heard>& of, const Heard& loose, const std::vector<double>& share, double spread, const lostarms::Rates& r, const Range& w) {
    const auto all = [](const Heard& h) { return static_cast<size_t>(std::lround(h.own[0] + h.own[1] + h.other[0] + h.other[1])); };
    const size_t l = all(loose), m = of.size();
    size_t n = l;
    for (const Heard& h : of) n += all(h);
    Often out;
    const double e = r.error / 3;
    for (size_t o = w.least; o <= std::min(n, w.most); ++o)
        out.none += std::exp(logChoose(static_cast<double>(n), static_cast<double>(o)) + static_cast<double>(o) * std::log(e) + static_cast<double>(n - o) * std::log1p(-e));
    std::vector<double> any(l + 1, 0);                       // the loose ones that show it, whichever genome has it
    for (int turn = 0; turn < 2; ++turn) for (size_t c = 0; c < m; ++c) {
        const auto [a, b] = looseShare(share[c], spread);
        const size_t mine = all(of[c]);
        for (size_t x = 0; x <= std::min(l, w.most); ++x) {
            if (turn == 0) {
                const double here = std::exp(logChoose(static_cast<double>(l), static_cast<double>(x)) + logBeta(a + static_cast<double>(x), b + static_cast<double>(l - x)) - logBeta(a, b)) / static_cast<double>(m);
                any[x] += here;
                if (mine + x >= w.least && mine + x <= w.most) out.one += here;
                continue;
            }
            const size_t from = w.least > x ? w.least - x : 0, to = std::min(mine, w.most - x);      // two genomes run through it: any share of its own templates
            if (from <= to) out.two += any[x] * static_cast<double>(to - from + 1) / static_cast<double>((mine + 1) * m);
        }
    }
    return out;
}

}  // namespace

Chances chances(const std::vector<Heard>& of, const Heard& loose, const std::vector<double>& share, double spread, const lostarms::Rates& r, double through) {
    const size_t m = of.size();
    double own[2], other[2];
    for (int t = 0; t < 2; ++t) {
        own[t] = loose.own[t]; other[t] = loose.other[t];
        for (const Heard& h : of) { own[t] += h.own[t]; other[t] += h.other[t]; }
    }
    const double e = std::log(r.error / 3), right = std::log1p(-r.error / 3), lost = std::log(r.alone), kept = std::log1p(-r.alone);
    std::vector<double> by(m);
    const double none = std::log1p(-r.between - r.strand) + (other[0] + other[1]) * e + (own[0] + own[1]) * right;
    double strand[2];                                        // one strand misreads the letter, any share of its reads
    for (int t = 0; t < 2; ++t) strand[t] = std::log(r.strand / 2) + logBeta(other[t] + 1, own[t] + 1) + other[1 - t] * e + own[1 - t] * right;
    double top = std::max({none, strand[0], strand[1]});
    // The loose ones are of the genomes that lie here whichever copy these run through: those with the other letter are the share of one of them.
    std::vector<double> free(m);
    double any = 0;
    for (size_t c = 0; c < m; ++c) {
        const auto [a, b] = looseShare(share[c], spread);
        free[c] = logBeta(a + loose.other[0] + loose.other[1], b + loose.own[0] + loose.own[1]) - logBeta(a, b);
        any = c ? std::max(any, free[c]) + std::log1p(std::exp(-std::fabs(any - free[c]))) : free[c];
    }
    any -= std::log(static_cast<double>(m));
    std::vector<double> mixed(m);                            // both genomes run through copy c, its own templates in any share
    for (size_t c = 0; c < m; ++c) {
        by[c] = std::log(r.between / static_cast<double>(m)) + std::log1p(-through);
        mixed[c] = std::log(r.between / static_cast<double>(m)) + std::log(through);
        for (size_t d = 0; d < m; ++d) {
            const double o = of[d].other[0] + of[d].other[1], w = of[d].own[0] + of[d].own[1];
            by[c] += d == c ? o * kept + w * lost : o * lost + w * kept;
            mixed[c] += d == c ? logBeta(o + 1, w + 1) : o * lost + w * kept;
        }
        mixed[c] += any;
        by[c] += free[c];
        top = std::max({top, by[c], mixed[c]});
    }
    double sum = std::exp(none - top) + std::exp(strand[0] - top) + std::exp(strand[1] - top);
    for (size_t c = 0; c < m; ++c) sum += std::exp(by[c] - top) + std::exp(mixed[c] - top);
    Chances out;
    for (size_t c = 0; c < m; ++c) {
        const double one = std::exp(by[c] - top) / sum, two = std::exp(mixed[c] - top) / sum;
        out.other.push_back(one + 0.5 * two);                // two genomes, one letter: either
        out.one += one;
        out.two += two;
    }
    return out;
}

Stats settle(UnitigGraph& g, const SequenceStore& reads, int threads, const std::vector<lostarms::Doubt>& doubts, const lostarms::Rates& r, double spread, double bar,
             std::vector<dsingle::Junction>& out, bool trace) {
    Stats st;
    st.doubts = doubts.size();
    const std::vector<Copy> copies = locate(g, threads, doubts);
    struct Case { uint32_t doubt; size_t first, end; };      // in `copies`
    std::vector<Case> cases;
    for (size_t i = 0, e; i < copies.size(); i = e) {
        bool apart = true;
        for (e = i + 1; e < copies.size() && copies[e].doubt == copies[i].doubt; ++e) apart = apart && copies[e].unitig != copies[e - 1].unitig;
        if (apart && e > i + 1) cases.push_back({copies[i].doubt, i, e});
    }
    if (cases.empty()) return st;

    // The unitigs that a template has a word of which stands nowhere else.
    const UniqueWords idx(g, kWord, threads);
    std::vector<uint32_t> who;
    for (const Case& x : cases) for (const lostarms::Voice& v : doubts[x.doubt].said) who.push_back(v.who);
    ::steady::sort(who.begin(), who.end());
    who.erase(std::unique(who.begin(), who.end()), who.end());
    std::vector<std::vector<uint32_t>> holds(who.size());
    const size_t paired = reads.paired() ? reads.pairedReads() : 0, block = 256;
    shareOut((who.size() + block - 1) / block, threads, [&](size_t b) {
        for (size_t i = b * block; i < std::min(who.size(), (b + 1) * block); ++i) {
            const size_t q = who[i], first = q < paired / 2 ? 2 * q : paired + (q - paired / 2), last = q < paired / 2 ? first + 1 : first;
            std::vector<uint32_t>& u = holds[i];
            std::vector<uint64_t> words;
            for (size_t x = first; x <= last; ++x)
                wordsOf(reads.length(x), [&](size_t p) { return reads.baseAt(x, static_cast<uint32_t>(p)); }, [&](uint64_t w, size_t, bool) { words.push_back(w); });
            idx.findAll(words, [&](size_t, uint64_t at) { if (at != UniqueWords::kNone && (u.empty() || u.back() != at >> 33)) u.push_back(static_cast<uint32_t>(at >> 33)); });
            ::steady::sort(u.begin(), u.end());
            u.erase(std::unique(u.begin(), u.end()), u.end());
            u.shrink_to_fit();
        }
    });

    // The depth of a copy by the words that stand nowhere else: the depths in the graph hold the weight of contigs carried from shorter words.
    std::vector<char> asked(g.nodes.size(), 0);
    for (const Copy& c : copies) asked[c.unitig] = 1;
    std::vector<double> depth(g.nodes.size(), 0);
    {
        std::vector<uint64_t> own(g.nodes.size(), 0);
        idx.eachPlace([&](uint64_t at) { ++own[at >> 33]; });
        std::vector<std::atomic<uint64_t>> held(g.nodes.size());
        for (auto& x : held) x.store(0, std::memory_order_relaxed);
        const size_t part = 4096;
        shareOut((reads.size() + part - 1) / part, threads, [&](size_t b) {
            std::map<uint32_t, uint64_t> here;
            std::vector<uint64_t> words;
            for (size_t x = b * part; x < std::min(reads.size(), (b + 1) * part); ++x) {
                words.clear();
                wordsOf(reads.length(x), [&](size_t p) { return reads.baseAt(x, static_cast<uint32_t>(p)); }, [&](uint64_t w, size_t, bool) { words.push_back(w); });
                idx.findAll(words, [&](size_t, uint64_t at) { if (at != UniqueWords::kNone && asked[at >> 33]) ++here[static_cast<uint32_t>(at >> 33)]; });
            }
            for (const auto& y : here) held[y.first].fetch_add(y.second, std::memory_order_relaxed);
        });
        for (size_t u = 0; u < depth.size(); ++u) depth[u] = (static_cast<double>(held[u].load(std::memory_order_relaxed)) + 1) / (static_cast<double>(own[u]) + 1);
    }

    struct Said { std::vector<Heard> of; Heard loose; std::vector<uint32_t> unitigs; };
    std::vector<Said> said(cases.size());
    for (size_t i = 0; i < cases.size(); ++i) {
        const Case& x = cases[i];
        Said& s = said[i];
        s.of.resize(x.end - x.first);
        for (size_t c = x.first; c < x.end; ++c) s.unitigs.push_back(copies[c].unitig);
        for (const lostarms::Voice& v : doubts[x.doubt].said) {
            const std::vector<uint32_t>& h = holds[static_cast<size_t>(std::lower_bound(who.begin(), who.end(), v.who) - who.begin())];
            size_t of = 0, n = 0;
            for (size_t c = 0; c < s.unitigs.size(); ++c) if (std::binary_search(h.begin(), h.end(), s.unitigs[c])) { of = c; ++n; }
            if (n > 1) continue;                             // it speaks for two
            Heard& to = n ? s.of[of] : s.loose;
            (v.other ? to.other : to.own)[v.turned] += 1;
        }
    }
    std::vector<std::vector<double>> shares;
    for (const Said& s : said) {
        double all = 0;
        for (uint32_t u : s.unitigs) all += depth[u];
        shares.emplace_back();
        for (uint32_t u : s.unitigs) shares.back().push_back(depth[u] / all);
    }
    // How often a copy with another letter still holds two genomes; and how often a letter in which two genomes differ is one of those asked here.
    // `between` says that of all their differences. It is too high where the graph shows most of them as two arms, and too low where the
    // correction has cleared the reads of misread letters: two alike, a real one all the more. The doubts say it themselves: a place is
    // handed over for what it shows, and by either reading it shows that at its own rate.
    std::vector<Often> often(cases.size());                  // `none` stays 0 where a place was handed over for another reason
    shareOut(cases.size(), threads, [&](size_t i) {
        const lostarms::Doubt& d = doubts[cases[i].doubt];
        const size_t other = static_cast<size_t>(std::count_if(d.said.begin(), d.said.end(), [](const lostarms::Voice& v) { return v.other; }));
        const Range range = handedOver(d.said.size(), r, bar);
        if (other >= range.least && other <= range.most) often[i] = howOften(said[i].of, said[i].loose, shares[i], spread, r, range);
    });
    const double heard = static_cast<double>(std::count_if(often.begin(), often.end(), [](const Often& o) { return o.none > 0; }));
    // How many of these places are real when two genomes differ in such letters at this rate.
    const auto expected = [&](double rate) {
        double n = 0;
        for (const Often& o : often) if (o.none > 0) {
            const double some = rate * ((1 - st.through) * o.one + st.through * o.two);
            n += some / (some + (1 - rate) * o.none);
        }
        return n;
    };
    lostarms::Rates here = r;
    for (int it = 0; it < 1000; ++it) {
        double two = 1, all = 2, real = heard > 0 ? expected(r.between) / heard : 0;       // before any is heard, one place as all differences are
        for (size_t i = 0; i < said.size(); ++i) {
            const Chances x = chances(said[i].of, said[i].loose, shares[i], spread, here, st.through);
            two += x.two;
            all += x.one + x.two;
            if (often[i].none > 0) real += x.one + x.two;
        }
        const double was = st.through, before = here.between;
        if (heard > 0) {                                     // the rate at which as many of them are real as they say
            double low = std::log(1e-12), high = std::log(0.5);
            for (int s = 0; s < 60; ++s) {
                const double at = 0.5 * (low + high);
                (expected(std::exp(at)) / heard < real / (heard + 1) ? low : high) = at;
            }
            here.between = std::exp(0.5 * (low + high));
        }
        st.through = two / all;
        if (std::fabs(st.through - was) < 1e-7 && std::fabs(here.between / before - 1) < 1e-6) break;
    }
    st.lost = here.between;
    if (trace) std::fprintf(stderr, "[strain-letters] places=%.0f differ=%.2e lost=%.2e through=%.4f\n", heard, r.between, st.lost, st.through);

    // The more probable letters go into each copy. Of two changes that meet in a copy the surer one is made.
    struct Say { size_t of, copy; double chance; bool free, changed, gone; };         // `gone`: another change has taken its letters
    std::vector<Say> says;
    std::vector<std::vector<size_t>> in(g.nodes.size());     // of each unitig
    const size_t ov = static_cast<size_t>(g.k() - 1);
    for (size_t i = 0; i < cases.size(); ++i) {
        const Case& x = cases[i];
        const lostarms::Doubt& d = doubts[x.doubt];
        const Chances chance = chances(said[i].of, said[i].loose, shares[i], spread, here, st.through);
        const std::vector<double>& p = chance.other;
        for (size_t c = 0; c < p.size(); ++c) {
            const Copy& y = copies[x.first + c];
            const Unitig& U = g.nodes[y.unitig];
            // Next to another unitig the letters stand in both and stay as they are; and a unitig keeps a word of the graph.
            const bool free = (y.at >= ov || U.ends[0].empty()) && (y.at + d.own.size() + ov <= U.seq.size() || U.ends[1].empty()) && U.seq.size() + d.other.size() > d.own.size() + ov;
            in[y.unitig].push_back(says.size());
            says.push_back({i, x.first + c, p[c], free, false, false});
            if (trace) {
                std::string s;
                for (const Heard& h : said[i].of) s += std::to_string(std::lround(h.own[0] + h.own[1])) + ":" + std::to_string(std::lround(h.other[0] + h.other[1])) + ",";
                const Heard& l = said[i].loose;
                std::fprintf(stderr, "[strain-letter] doubt=%u copy=%zu/%zu unitig=%u at=%zu reverse=%d own=%s other=%s sure=%.4f real=%.4f chance=%.5f share=%.3f templates=%s loose=%.0f:%.0f free=%d text=%s from=%zu\n", x.doubt, c, p.size(), y.unitig, y.at,
                             y.reverse ? 1 : 0, d.own.empty() ? "-" : d.own.c_str(), d.other.empty() ? "-" : d.other.c_str(), d.sure, chance.one + chance.two, p[c], shares[i][c], s.c_str(), l.own[0] + l.own[1], l.other[0] + l.other[1], free ? 1 : 0, d.texts[0].first.c_str(), d.texts[0].second);
            }
        }
    }
    st.copies = says.size();
    const auto ownOf = [&](const Say& s) -> const std::string& { return doubts[copies[s.copy].doubt].own; };
    const auto otherOf = [&](const Say& s) -> const std::string& { return doubts[copies[s.copy].doubt].other; };
    std::vector<size_t> at(says.size());                     // where the letters begin once all changes are made
    std::vector<std::vector<size_t>> made(g.nodes.size());
    for (uint32_t u = 0; u < in.size(); ++u) {
        std::vector<size_t> order;
        for (const size_t i : in[u]) if (says[i].free && says[i].chance > 0.5) order.push_back(i);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return says[a].chance > says[b].chance; });
        std::vector<size_t>& mine = made[u];
        for (const size_t i : order) {
            const size_t from = copies[says[i].copy].at, to = from + ownOf(says[i]).size();
            const bool letter = to == from + 1 && otherOf(says[i]).size() == 1;
            const bool meets = std::any_of(mine.begin(), mine.end(), [&](size_t j) {
                const size_t f = copies[says[j].copy].at, t = f + ownOf(says[j]).size();
                return letter && t == f + 1 && otherOf(says[j]).size() == 1 ? f == from : f <= to && from <= t;
            });
            if (!meets) { mine.push_back(i); says[i].changed = true; }
        }
        ::steady::sort(mine.begin(), mine.end(), [&](size_t a, size_t b) { return copies[says[a].copy].at > copies[says[b].copy].at; });      // no two begin at one letter
        for (const size_t i : in[u]) {
            at[i] = copies[says[i].copy].at;
            size_t before = at[i];
            for (const size_t j : mine) {
                const size_t f = copies[says[j].copy].at, t = f + ownOf(says[j]).size();
                if (j != i && f < before + ownOf(says[i]).size() && before < t) says[i].gone = true;
                if (f < before) at[i] += otherOf(says[j]).size() - ownOf(says[j]).size();
            }
        }
        for (const size_t i : mine) {
            const Copy& y = copies[says[i].copy];
            g.nodes[u].seq.replace(y.at, ownOf(says[i]).size(), y.reverse ? reverseComplement(otherOf(says[i])) : otherOf(says[i]));
        }
        st.changed += mine.size();
    }
    for (size_t i = 0; i < says.size(); ++i) {
        const Say& o = says[i];
        const double wrong = o.changed ? 1 - o.chance : o.chance;
        if (o.gone || 1 - wrong >= bar) { ++st.settled; continue; }
        ++st.open;
        const Copy& y = copies[o.copy];
        const Said& s = said[o.of];
        const std::string& q = g.nodes[y.unitig].seq;
        const Heard& mine = s.of[o.copy - cases[o.of].first];
        const auto turned = [&](const std::string& t) { return y.reverse ? reverseComplement(t) : t; };
        const auto n = [&](bool other) { return static_cast<uint32_t>(std::lround(other ? mine.other[0] + mine.other[1] + s.loose.other[0] + s.loose.other[1] : mine.own[0] + mine.own[1] + s.loose.own[0] + s.loose.own[1])); };
        const std::string stands = turned(o.changed ? otherOf(o) : ownOf(o)), instead = turned(o.changed ? ownOf(o) : otherOf(o));
        // The letters in which the two differ; where some may be missing, those on either side.
        const size_t from = at[i] > 0 ? at[i] - 1 : 0, to = std::min(q.size(), at[i] + stands.size() + 1);
        const std::string front = q.substr(from, at[i] - from), behind = q.substr(at[i] + stands.size(), to - at[i] - stands.size()), open = differing(front + stands + behind, front + instead + behind);
        for (size_t p = from; p < to; ++p) if (open[p - from]) {
            dsingle::Junction j;
            const size_t left = p > dsingle::kMarkFlank ? p - dsingle::kMarkFlank : 0;
            j.left = q.substr(left, p - left);
            j.gap = q.substr(p, 1);
            j.right = q.substr(p + 1, dsingle::kMarkFlank);
            j.weak = {1};
            j.blank = true;
            j.other = open[p - from];
            j.wrong = wrong;
            j.reads = n(o.changed);
            j.otherReads = n(!o.changed);
            j.stage = "strain_phase";
            j.row = "either_letter";
            // The nearest word that no other copy has says which record is meant.
            const auto mark = [&](size_t w) {
                bool own = false;
                wordsOf(q.substr(w, kWord), [&](uint64_t word, size_t, bool) { const uint64_t place = idx.find(word); own = place != UniqueWords::kNone && place >> 33 == y.unitig; });
                if (own) { j.tell = q.substr(w, kWord); j.tellAt = static_cast<int64_t>(w) - static_cast<int64_t>(p); }
                return own;
            };
            for (size_t far = 1; far < q.size(); ++far) {
                const bool back = p + 1 >= kWord + far, on = p + far + kWord <= q.size();
                if ((back && mark(p + 1 - kWord - far)) || (on && mark(p + far)) || (!back && !on)) break;
            }
            out.push_back(std::move(j));
        }
    }
    return st;
}

}  // namespace strainletters
}  // namespace ts
