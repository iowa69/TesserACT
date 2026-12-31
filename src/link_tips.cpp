// See link_tips.h.
#include "link_tips.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <tuple>

#include "end_state.h"
#include "p2_ends.h"
#include "second_layer.h"
#include "second_layer_parallel.h"
#include "second_layer_say.h"
#include "second_layer_witness.h"
#include "steady_sort.h"

namespace ts {
namespace tips {

using endstate::code;
using endstate::rc;
using secondlayer::Decided;
using secondlayer::Join;
using secondlayer::say;
using secondlayer::Sides;
using std::string;
using std::vector;

namespace {

double log4(double x) { return std::log(x) / std::log(4.0); }

string endName(int e) { return std::to_string((e >> 1) + 1) + ((e & 1) ? ":R" : ":L"); }

// ---- where the answer is known: the contigs cut open -------------------------------------------------------------------------------------------
// A stretch that the contigs show at just two places: [at, at + size) of a contig, turned: as its other strand.
struct Copy { int contig = 0, at = 0; bool turned = false; };
struct Twice { Copy copy[2]; int size = 0; };

vector<Twice> twiceIn(const vector<string>& contigs, const vector<char>& closed, int longest, int margin) {
    constexpr int kSeed = endstate::kSeen;
    struct Word { uint64_t w; int contig, at; bool turned; };
    vector<Word> words;
    const uint64_t mask = (1ULL << (2 * kSeed)) - 1;
    for (size_t c = 0; c < contigs.size(); ++c) {
        if (closed[c]) continue;
        const string& s = contigs[c];
        uint64_t f = 0, r = 0;
        int good = 0;
        for (int i = 0; i < static_cast<int>(s.size()); ++i) {
            const int b = code(s[static_cast<size_t>(i)]);
            if (b > 3) { good = 0; continue; }
            f = ((f << 2) | static_cast<uint64_t>(b)) & mask;
            r = (r >> 2) | (static_cast<uint64_t>(3 - b) << (2 * (kSeed - 1)));
            if (++good < kSeed) continue;
            const uint64_t w = std::min(f, r);
            if (endstate::mix(w) & 3) continue;               // a quarter of all words is enough: the same one at both places
            words.push_back({w, static_cast<int>(c), i - kSeed + 1, r < f});
        }
    }
    ::steady::sort(words.begin(), words.end(), [](const Word& a, const Word& b) { return std::tie(a.w, a.contig, a.at) < std::tie(b.w, b.contig, b.at); });
    vector<Twice> out;
    std::set<std::tuple<int, int, int, int>> have;
    const auto letter = [&](const Copy& c, int size, int i) {      // of the stretch and beyond: 0 = its first one, read as the stretch
        const string& s = contigs[static_cast<size_t>(c.contig)];
        const int x = c.turned ? c.at + size - 1 - i : c.at + i;
        if (x < 0 || x >= static_cast<int>(s.size())) return 4;
        const int b = code(s[static_cast<size_t>(x)]);
        return b > 3 ? 4 : c.turned ? 3 - b : b;
    };
    for (size_t i = 0; i < words.size();) {
        size_t j = i;
        while (j < words.size() && words[j].w == words[i].w) ++j;
        if (j - i == 2) {
            Twice t;
            t.size = kSeed;
            for (int k = 0; k < 2; ++k) t.copy[k] = {words[i + static_cast<size_t>(k)].contig, words[i + static_cast<size_t>(k)].at, words[i + static_cast<size_t>(k)].turned != words[i].turned};
            int left = 0, right = 0;
            const auto same = [&](int x) { const int a = letter(t.copy[0], kSeed, x), b = letter(t.copy[1], kSeed, x); return a < 4 && a == b; };
            while (left <= longest && same(-left - 1)) ++left;
            while (left + right <= longest && same(kSeed + right)) ++right;
            t.size += left + right;
            for (Copy& c : t.copy) c.at -= c.turned ? right : left;
            bool fits = t.size <= longest;
            for (const Copy& c : t.copy) fits = fits && c.at >= margin && c.at + t.size + margin <= static_cast<int>(contigs[static_cast<size_t>(c.contig)].size());
            if (t.copy[0].contig == t.copy[1].contig) fits = fits && std::abs(t.copy[0].at - t.copy[1].at) >= 2 * margin;
            if (fits && have.insert({t.copy[0].contig, t.copy[0].at, t.copy[1].contig, t.copy[1].at}).second) out.push_back(t);
        }
        i = j;
    }
    return out;
}

// The contigs cut at such places, each part with the whole stretch at its end. What belongs together is known then, and so is what does not.
struct Cut {
    vector<string> texts;                // the parts
    vector<char> closed;
    vector<Join> right, wrong;
};
Join overlap(int a, int b, int size) { Join j; j.a = a; j.b = b; j.gap = -size; j.trimB = size; j.exact = true; return j; }

Cut cutOpen(const vector<string>& contigs, const vector<char>& closed, const vector<Twice>& all, int margin) {
    vector<vector<std::pair<int, int>>> cuts(contigs.size());      // by contig: the stretches [at, at + size) kept at both sides
    const auto free = [&](int c, int at, int size) {
        if (at < margin || at + size + margin > static_cast<int>(contigs[static_cast<size_t>(c)].size())) return false;
        for (const auto& x : cuts[static_cast<size_t>(c)]) if (at < x.first + x.second + margin && x.first < at + size + margin) return false;
        return true;
    };
    struct Place { int contig, at, size; };
    struct Asked { Place p[2]; bool turned[2]; };
    vector<Asked> pairs;
    vector<Place> alone;
    for (const Twice& t : all) {
        const Copy &x = t.copy[0], &y = t.copy[1];
        if (!free(x.contig, x.at, t.size) || !free(y.contig, y.at, t.size)) continue;
        cuts[static_cast<size_t>(x.contig)].push_back({x.at, t.size});
        cuts[static_cast<size_t>(y.contig)].push_back({y.at, t.size});
        pairs.push_back({{{x.contig, x.at, t.size}, {y.contig, y.at, t.size}}, {x.turned, y.turned}});
        const int beside = x.at + 2 * (margin + t.size);
        if (free(x.contig, beside, t.size)) { cuts[static_cast<size_t>(x.contig)].push_back({beside, t.size}); alone.push_back({x.contig, beside, t.size}); }
    }
    Cut r;
    std::map<std::pair<int, int>, int> before;                    // the part that ends with the stretch at this place; the next one begins with it
    for (size_t c = 0; c < contigs.size(); ++c) {
        auto& v = cuts[c];
        ::steady::sort(v.begin(), v.end());
        int from = 0;
        for (const auto& x : v) {
            before[{static_cast<int>(c), x.first}] = static_cast<int>(r.texts.size());
            r.texts.push_back(contigs[c].substr(static_cast<size_t>(from), static_cast<size_t>(x.first + x.second - from)));
            r.closed.push_back(0);
            from = x.first;
        }
        r.texts.push_back(contigs[c].substr(static_cast<size_t>(from)));
        r.closed.push_back(closed[c]);
    }
    // Read along the stretch: out of which end does one come to it, and into which does one go on?
    const auto comes = [&](const Place& p, bool turned) { const int k = before.at({p.contig, p.at}); return turned ? 2 * (k + 1) : 2 * k + 1; };
    const auto goes = [&](const Place& p, bool turned) { const int k = before.at({p.contig, p.at}); return turned ? 2 * k + 1 : 2 * (k + 1); };
    for (const Asked& q : pairs)
        for (int i = 0; i < 2; ++i) {
            r.right.push_back(overlap(comes(q.p[i], q.turned[i]), goes(q.p[i], q.turned[i]), q.p[i].size));
            const int a = comes(q.p[i], q.turned[i]), b = goes(q.p[1 - i], q.turned[1 - i]);
            if ((a >> 1) != (b >> 1)) r.wrong.push_back(overlap(a, b, q.p[i].size));
        }
    for (const Place& p : alone) r.right.push_back(overlap(comes(p, false), goes(p, false), p.size));
    return r;
}

// ---- the tips ------------------------------------------------------------------------------------------------------------------------------------
// At an end, read along the join. wrong: the chance that a letter is wrong, 0: it is sure; kOpen: one of a tip that the reads of the place do not vouch
// for (p2_ends.h). That is a doubt about the whole stretch, and says nothing of how many of its letters are wrong.
constexpr double kOpen = 2;
struct Tip { string letters; vector<double> wrong; };

struct Letters {                                               // of the written pieces
    vector<const EmitPiece*> piece;
    const vector<certainty::Site>* sites = nullptr;
    std::map<int, size_t> open;                                // by end: letters of its tip that no read vouches for
    Tip at(int e, int n) const {                               // the last n letters before end e, read outwards
        const EmitPiece& p = *piece[static_cast<size_t>(e >> 1)];
        const size_t size = p.seq.size(), k = std::min(size, static_cast<size_t>(n)), from = (e & 1) ? size - k : 0;
        Tip t;
        t.letters = p.seq.substr(from, k);
        t.wrong.assign(k, 0);
        if (sites) {
            certainty::Site key;
            key.record = p.scaffold;
            key.position = p.objBegin + p.cutFrontSeq.size() + from;
            const size_t base = key.position;
            for (auto y = std::lower_bound(sites->begin(), sites->end(), key, [](const auto& a, const auto& b) { return std::tie(a.record, a.position) < std::tie(b.record, b.position); });
                 y != sites->end() && y->record == key.record && y->position < base + k; ++y) {
                const size_t i = y->position - base;
                if (y->placeholder) { t.letters[i] = 'N'; t.wrong[i] = 0.75; }
                else if (y->action != certainty::Action::Keep) t.wrong[i] = std::max(1e-9, std::min(0.75, y->wrong));
            }
        }
        if (!(e & 1)) { t.letters = rc(t.letters); std::reverse(t.wrong.begin(), t.wrong.end()); }
        const auto o = open.find(e);
        for (size_t i = 0; o != open.end() && i < std::min(o->second, k); ++i) if (double& w = t.wrong[k - 1 - i]; w == 0) w = kOpen;
        return t;
    }
    Tip into(int e, int n) const { Tip t = at(e, n); t.letters = rc(t.letters); std::reverse(t.wrong.begin(), t.wrong.end()); return t; }
};

// The rule of the table of contig ends (p2_ends.h): so many letters of the tip stand in no word of 31 letters that the reads near this end show often enough.
size_t openTip(const endstate::State& s, int e) {
    const string tip = s.leave(e, static_cast<int>(p2::kEndsDepthWindow));
    p2::FixedCountTable t;
    p2::forEachCanon31(tip.data(), tip.size(), [&](size_t, uint64_t w) { t.addKey(w); });
    t.freeze(false);
    string read;
    for (const uint32_t k : s.atEnd[static_cast<size_t>(e)]) {
        const endstate::Fragment& f = s.fragments[k];
        for (int m = 0; m < 2 && !f.copy; ++m) {
            const uint8_t* raw = s.reads.raw(f.id, m);
            read.clear();
            for (int i = 0; raw && i < s.reads.length(f.id, m); ++i) read += (raw[i] >> 2) < 10 ? 'N' : "ACGT"[raw[i] & 3];
            p2::forEachCanon31(read.data(), read.size(), [&](size_t, uint64_t w) { t.hit(w); });
        }
    }
    return p2::stretchTip(t, tip);
}

struct Fit { int size = 0; double odds = 0; int differ = 0; };     // log4 odds that the tips show the same letters, against chance
// x: the letters out of a (its last one is the end), y: those into b. false: two sure letters differ.
bool fits(const Tip& x, const Tip& y, int size, Fit& f) {
    f = Fit{size, 0, 0};
    const size_t from = x.letters.size() - static_cast<size_t>(size);
    int open = 0, other = 0;
    for (int i = 0; i < size; ++i) {
        const char p = x.letters[from + static_cast<size_t>(i)], q = y.letters[static_cast<size_t>(i)];
        const double u = x.wrong[from + static_cast<size_t>(i)], v = y.wrong[static_cast<size_t>(i)];
        if (p == 'N' || q == 'N') continue;
        if (p != q && u == 0 && v == 0) return false;
        f.differ += p != q;
        if (u == kOpen || v == kOpen) { ++open; other += p != q; continue; }
        const double same = (1 - u) * (1 - v) + u * v / 3;
        f.odds += log4(p == q ? 4 * same : 4 * (1 - same) / 3);
    }
    if (open) f.odds += secondlayer::sameText(open, other);                // how many letters of an open tip are wrong is not known
    return true;
}

// The join of two tips that share `size` letters: of each letter the surer one. Where neither tip has a doubt, it stays with the contigs.
Join merged(const Tip& x, const Tip& y, int a, int b, int size) {
    Join j;
    j.a = a;
    j.b = b;
    j.gap = -size;
    j.exact = true;
    const size_t from = x.letters.size() - static_cast<size_t>(size);
    int first = size, last = -1;                              // from the first letter that a alone cannot tell to the last one that b alone cannot
    string t;
    for (int i = 0; i < size; ++i) {
        const char p = x.letters[from + static_cast<size_t>(i)], q = y.letters[static_cast<size_t>(i)];
        const double u = x.wrong[from + static_cast<size_t>(i)], v = y.wrong[static_cast<size_t>(i)];
        if ((u > 0 || p != q) && first == size) first = i;
        if (v > 0 || p != q) last = i;
        t += p == 'N' ? q : q == 'N' || p == q ? p : u == v ? 'N' : v < u ? q : p;
    }
    if (last < first) { j.trimA = size - first; j.trimB = first; if (!j.trimA) j.trimB = size; return j; }     // a's letters up to there, and from there b's
    j.trimA = size - first;
    j.trimB = last + 1;
    j.text = t.substr(static_cast<size_t>(first), static_cast<size_t>(last + 1 - first));
    return j;
}

// ---- the judge ------------------------------------------------------------------------------------------------------------------------------------
// Of n molecules u say what the join says. How the share of these differs from place to place, among places of one kind, is learned from the known ones:
// every law of that kind (beta-binomial) by how well it explains them. Without any it says nothing.
class Shares {
public:
    void learn(const vector<std::pair<int, int>>& seen) {
        laws.clear();
        for (int i = 0; i < kMeans; ++i)
            for (int k = 0; k < kWidths; ++k) {
                const double mean = 1 / (1 + std::exp(-7 + 14 * (i + 0.5) / kMeans)), width = 0.25 * std::pow(2.0, k);
                laws.push_back({mean * width, (1 - mean) * width, 0});
            }
        double best = -1e300;
        for (Law& l : laws) { for (const auto& x : seen) l.weight += l.chance(x.first, x.second); best = std::max(best, l.weight); }
        double all = 0;
        for (Law& l : laws) all += l.weight = std::exp(l.weight - best);
        for (Law& l : laws) l.weight /= all;
    }
    double chance(int u, int n) const {                       // its logarithm
        double sum = 0;
        for (const Law& l : laws) sum += l.weight * std::exp(l.chance(u, n));
        return std::log(std::max(sum, 1e-300));
    }
private:
    static constexpr int kMeans = 28, kWidths = 13;           // the steps in which the laws are tried, from 1 in 1000 to 999 in 1000
    struct Law {
        double a, b, weight;
        double chance(int u, int n) const { return std::lgamma(n + 1.0) - std::lgamma(u + 1.0) - std::lgamma(n - u + 1.0) + std::lgamma(u + a) + std::lgamma(n - u + b) - std::lgamma(n + a + b) + std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b); }
    };
    vector<Law> laws;
};

// Do the two sides of a stretch belong together? Taught by the places where it is known.
class Judge {
public:
    void learn(const vector<Sides>& right, const vector<Sides>& wrong) {
        for (int k = 0; k < kKinds; ++k)
            for (int side = 0; side < 2; ++side) {
                vector<std::pair<int, int>> v;
                for (const Sides& s : side ? wrong : right) v.push_back(counts(s, k));
                law[k][side].learn(v);
            }
        // The three counts are not independent of each other: what their sum is worth is learned as well, drawn towards "just that" by the weight of one place.
        slope = 0;
        if (right.empty() || wrong.empty()) return;
        const double half = 0.5 * static_cast<double>(right.size() + wrong.size());
        // The slope alone, by halving: the chance of all answers has one top, and so has the pull towards 1.
        const auto pull = [&](double by) {
            double g = 1 - by;
            for (int side = 0; side < 2; ++side)
                for (const Sides& s : side ? wrong : right) {
                    const double x = sum(s, 0, kKinds);
                    g += half / static_cast<double>((side ? wrong : right).size()) * ((side ? 0 : 1) - 1 / (1 + std::exp(-by * x))) * x;
                }
            return g;
        };
        double low = 0, high = 1;
        while (pull(high) > 0 && high < 1024) high *= 2;
        for (int k = 0; k < 40; ++k) (pull((low + high) / 2) > 0 ? low : high) = (low + high) / 2;
        slope = std::min(1.0, low);                           // the counts are never worth more than they say
    }
    double odds(const Sides& s) const { return raised(sum(s, 0, kKinds)); }      // together : not
    // The same by the reads alone, those that go across against those that go elsewhere. They would no more go across where the two stand at another distance.
    double reads(const Sides& s) const { return raised(sum(s, 0, 2)); }
    string learned() const { return say("worth=%.3f", slope); }
private:
    static constexpr int kKinds = 3;
    static std::pair<int, int> counts(const Sides& s, int kind) {
        if (kind == 0) return {s.across, s.across + s.leaveA};
        if (kind == 1) return {s.across, s.across + s.leaveB};
        return {s.over, std::max(s.over, std::min(s.besideA, s.besideB))};
    }
    double raised(double x) const { return std::exp(std::max(-300.0, std::min(300.0, slope * x))); }
    double sum(const Sides& s, int from, int to) const {
        double x = 0;
        for (int k = from; k < to; ++k) { const auto c = counts(s, k); x += law[k][0].chance(c.first, c.second) - law[k][1].chance(c.first, c.second); }
        return x;
    }
    Shares law[kKinds][2];
    double slope = 0;
};

string told(const Sides& s) { return say("across=%d leave=%d,%d over=%d beside=%d,%d tie=%.0f apart=%.3g turn=%.3g", s.across, s.leaveA, s.leaveB, s.over, s.besideA, s.besideB, s.letters, s.apart, s.turn); }

}  // namespace

Decided solve(const oneplace::Written& now, const oneplace::Records& r, const vector<std::pair<int, int>>& pairs, const vector<certainty::Library>& libraries, int threads) {
    secondlayer::readBar();
    Decided d;
    if (pairs.empty()) return d;
    size_t own = 0;
    Letters letters;
    letters.sites = r.uncertain;
    for (const EmitPiece& p : *r.pieces) if (!p.drop) { letters.piece.push_back(&p); ++own; }
    const vector<string> contigs(now.texts.begin(), now.texts.begin() + static_cast<std::ptrdiff_t>(own));
    const vector<char> closed(now.finished.begin(), now.finished.begin() + static_cast<std::ptrdiff_t>(own));
    const auto learning = secondlayer::learning(secondlayer::Care());
    const auto open = [&] { return oneplace::readPairs(libraries); };
    vector<Join> asked;
    vector<Fit> how;
    vector<size_t> of;
    vector<Sides> q;
    int reach = 0;
    {
        const endstate::State s = endstate::makeState(contigs, closed, endstate::Graph(), open, threads, learning);
        reach = s.lib.reach;
        for (const auto& x : pairs) for (const int e : {x.first, x.second}) letters.open[e] = openTip(s, e);
        for (size_t k = 0; k < pairs.size(); ++k) {
            const Tip a = letters.at(pairs[k].first, reach), b = letters.into(pairs[k].second, reach);
            const int most = static_cast<int>(std::min(a.letters.size(), b.letters.size())) - 1;
            for (int size = 1; size <= most; ++size) {
                Fit f;
                if (!fits(a, b, size, f) || f.odds < log4(reach)) continue;      // fewer letters fit by chance at one of all distances
                asked.push_back(merged(a, b, pairs[k].first, pairs[k].second, size));
                how.push_back(f);
                of.push_back(k);
            }
        }
        if (asked.empty()) return d;
        q = secondlayer::Witnesses(s, threads).sides(asked);
    }
    const int margin = 2 * reach;
    const vector<Twice> twice = twiceIn(contigs, closed, reach, margin);
    const Cut cut = cutOpen(contigs, closed, twice, margin);
    const endstate::State s = endstate::makeState(cut.texts, cut.closed, endstate::Graph(), open, threads, learning);
    d.log.push_back(say("tips learned stretches_that_stand_twice=%zu parts=%zu right=%zu wrong=%zu reach=%d", twice.size(), cut.texts.size(), cut.right.size(), cut.wrong.size(), reach));
    const secondlayer::Witnesses witnesses(s, threads);
    Judge judge;
    const vector<Sides> right = witnesses.sides(cut.right), wrong = witnesses.sides(cut.wrong);
    judge.learn(right, wrong);
    // Other neighbours, or these at another distance. Reads that go across speak against every other distance but that of one unit more, in a text that turns.
    const auto risk = [&](const Sides& x) { return std::min(1.0, 1 / (1 + judge.odds(x)) + x.apart / std::max(1.0, judge.reads(x)) + x.turn / (1 + x.turn)); };
    size_t passed = 0, failed = 0;
    for (const Sides& x : right) passed += risk(x) <= secondlayer::barRisk();
    for (const Sides& x : wrong) failed += risk(x) <= secondlayer::barRisk();
    d.log.push_back("tips learned " + judge.learned() + say(" of the known places right=%zu wrong=%zu would be joined", passed, failed));
    for (size_t i = 0; i < asked.size();) {
        size_t n = i, best = i;
        double all = 1, most = 0;                             // two sizes for one pair of ends speak against each other
        for (; n < asked.size() && of[n] == of[i]; ++n) {
            const double w = 1 / std::max(1e-12, risk(q[n])) - 1;
            all += w;
            if (w > most) { most = w; best = n; }
        }
        const double p = most / all;
        for (size_t k = i; k < n; ++k) {
            const bool made = k == best && p >= 1 - secondlayer::barRisk();
            d.log.push_back(say("tips ask a=%s b=%s gap=%d judged=%.3g letters=%.1f differ=%d open=%zu,%zu cut=%d,%d text=%s ", endName(pairs[of[k]].first).c_str(), endName(pairs[of[k]].second).c_str(), asked[k].gap, judge.odds(q[k]), how[k].odds, how[k].differ, letters.open[pairs[of[k]].first], letters.open[pairs[of[k]].second],
                                asked[k].trimA, asked[k].trimB, asked[k].text.empty() ? "-" : asked[k].text.c_str()) + told(q[k]) + say(" risk=%.3g p=%.5f -> %s", risk(q[k]), k == best ? p : 0.0, made ? "joined" : "open"));
            if (!made) continue;
            Join j = asked[k];
            j.p = j.sure = p;
            j.reason = string(secondlayer::kLastTips) + ", " + std::to_string(-j.gap) + " letters of both ends";
            d.joins.push_back(std::move(j));
        }
        i = n;
    }
    return d;
}

}  // namespace tips
}  // namespace ts
