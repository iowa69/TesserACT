// See second_layer_grow.h.
#include "second_layer_grow.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <map>

#include "one_place.h"
#include "second_layer_parallel.h"
#include "second_layer_runs.h"

namespace ts {
namespace secondlayer {

using endstate::code;
using endstate::Fragment;
using endstate::Hit;
using endstate::kRim3;
using endstate::kRim5;
using endstate::State;
using std::string;
using std::vector;

namespace {
constexpr double kRisk = 1 / (1 + oneplace::kLossRatio);     // what may be wrong when a wrong statement costs a hundred missed ones
constexpr int kSlip = 4;                                     // two places of a read so close together are one place and a slip

int missing(const Hit& h, int n, bool five) { return five == (h.rev != 0) ? n - h.to : h.from; }   // letters of the read at its first (last) end that do not fit

// A text of raw letters (quality << 2 | letter; 0: none) whose last letters are the other strand of letters before them, as if the molecule had
// turned back on itself: how much likelier than chance (log10), and from which letter on. The turned part has to run to the very end.
struct Fold { double odds = 0; int from = 0; };
Fold folded(const vector<uint8_t>& t, const std::array<double, 64>& error) {
    Fold best;
    const int n = static_cast<int>(t.size());
    best.from = n;
    for (int pair = n; pair < 2 * n - 1; ++pair) {           // letter i stands across from letter pair - i
        double sum = 0;
        for (int i = n - 1; 2 * i > pair; --i) {
            const uint8_t x = t[static_cast<size_t>(i)], y = t[static_cast<size_t>(pair - i)];
            if (!x || !y) continue;
            const double e = std::min(0.75, error[x >> 2] + error[y >> 2]);
            sum += std::log10(4 * ((x & 3) == 3 - (y & 3) ? 1 - e : e / 3));
            if (sum > best.odds) best = {sum, i};
            if (sum < -3) break;
        }
    }
    return best;
}
std::array<double, 64> errors(const State& s) {
    std::array<double, 64> error{};
    double seen = 0, wrong = 0;
    for (int q = 0; q < 64; ++q) { seen += static_cast<double>(s.lib.seenQ[q]); wrong += static_cast<double>(s.lib.wrongQ[q]); }
    const double mean = (wrong + 1) / (seen + oneplace::kLossRatio);
    for (int q = 0; q < 64; ++q) error[q] = std::min(0.75, (static_cast<double>(s.lib.wrongQ[q]) + oneplace::kLossRatio * mean) / (static_cast<double>(s.lib.seenQ[q]) + oneplace::kLossRatio));
    return error;
}
// How far a text has to look like its own other strand before that is no chance: as in the witness of the second layer.
double tellsFold(int n) { return std::log10(oneplace::kLossRatio * std::max(1, n)); }
}  // namespace

Breaks learnBreaks(const State& s) {
    const std::array<double, 64> error = errors(s);
    double looked = 0, turned = 0;                            // breaks whose letters are known; those that go on with the other strand
    double letters = 0, reads = 0, five = 0, three = 0, rim[2] = {0, 0}, wrong[2] = {0, 0};
    for (const Fragment& f : s.fragments) {
        if (f.copy) continue;
        for (int m = 0; m < 2; ++m) {
            if (!s.onContigs(f, m)) continue;
            const Hit& h = *s.hit(f, m);
            const int n = s.reads.length(f.id, m), size = static_cast<int>(s.contigs[h.target].seq.size());
            if (h.pos < 0 || h.pos + n > size) continue;                // it hangs over an end
            letters += n;
            ++reads;
            const uint8_t* raw = s.reads.raw(f.id, m);
            if (raw && f.plain)
                for (int j = 0; j < n; ++j) {
                    const bool first = j < kRim5;
                    if (!first && j < n - kRim3) continue;
                    const uint8_t y = raw[j];
                    const int c = code(s.contigs[h.target].seq[static_cast<size_t>(h.rev ? h.pos + n - 1 - j : h.pos + j)]);
                    if (!y || c > 3) continue;
                    ++rim[first];
                    wrong[first] += (h.rev ? 3 - (y & 3) : y & 3) != c;
                }
            for (const bool first : {true, false}) {
                if (missing(h, n, first) <= (first ? kRim5 : kRim3)) continue;
                bool explained = false;
                for (int i = 1; i < s.onContigs(f, m); ++i) {           // a letter too many or too few
                    const Hit& x = s.hit(f, m)[i];
                    explained |= x.target == h.target && x.rev == h.rev && std::abs(x.pos - h.pos) <= kSlip && missing(x, n, first) < missing(h, n, first);
                }
                if (!first)                                             // the molecule is shorter than the read: behind it comes the adapter
                    for (int i = 0; i < s.onContigs(f, 1 - m); ++i) {
                        const Hit& x = s.hit(f, 1 - m)[i];
                        const int o = s.reads.length(f.id, 1 - m);
                        if (x.target != h.target || x.rev == h.rev) continue;
                        explained |= std::abs(h.rev ? x.pos - (h.pos + h.from) : x.pos + o - (h.pos + h.to)) <= kRim3;
                    }
                if (explained) continue;
                (first ? five : three) += 1;
                if (!raw) continue;
                vector<uint8_t> t(raw, raw + n);
                if (first) std::reverse(t.begin(), t.end());                                    // the same strand read backwards folds as well
                const Fold z = folded(t, error);
                ++looked;
                turned += z.odds > tellsFold(n) && z.from <= n - missing(h, n, first) + kSlip;
            }
        }
    }
    for (size_t n = 0; n < s.lib.quietReads.size(); ++n) {
        letters += static_cast<double>(n) * static_cast<double>(s.lib.quietReads[n]) * s.lib.unique();
        reads += static_cast<double>(s.lib.quietReads[n]) * s.lib.unique();
    }
    return {(five + 1) / (letters + 1), (three + 1) / (letters + 1), (five + three + 1) / (reads + 1) * (turned + 1) / (looked + 1), (wrong[1] + 1) / (rim[1] + 1), (wrong[0] + 1) / (rim[0] + 1)};
}

namespace {
struct Told { vector<uint8_t> out; int first = 0, sure = 0; double breaks = 0; bool five = false; int length = 0; double risk = 0; int turn = 1 << 30; double turned = 0; size_t asked = 0; };   // a read, outwards; place of its innermost letter; up to where the text was known when it was laid; the chance that it lies elsewhere; from which place on it may have turned back, and how likely
struct Molecule { vector<Told> reads; bool anchored = false; };                  // anchored: one mate looks out of the end from its only place in the contig, the other one lies behind it
using Column = std::array<double, 4>;

struct Grower {
    const State& s;
    Breaks breaks;
    std::array<double, 64> error{};
    vector<double> logLength;                                // log10 share of the molecules of each length
    double stray = 0;
    vector<double> miscount;                                 // how often a read miscounts a row of one letter, by its length
    double misread = 0;                                      // of all letters that are read, the share that is wrong
    std::array<double, kLongestWord + 1> twice;              // how often a word stands again at a given distance within reach, by its length

    Grower(const State& state, int threads) : s(state), breaks(learnBreaks(state)), miscount(miscountedRuns(state)), twice(repeatedWords(state, threads)) {
        error = errors(s);
        double seen = 0, bad = 0, all = 0;
        for (int q = 0; q < 64; ++q) { seen += static_cast<double>(s.lib.seenQ[q]); bad += static_cast<double>(s.lib.wrongQ[q]); }
        misread = (bad + 1) / (seen + oneplace::kLossRatio);
        const int n = std::min(static_cast<int>(s.lib.insert.size()), 2 * s.lib.reach + 1);
        for (int i = 0; i < n; ++i) all += s.lib.insert[i];
        // smoothed by the lengths beside; one that was never seen counts as the agreed risk among all of them
        const int w = std::max(1, s.lib.reach / 50);
        for (int i = 0; i < n; ++i) {
            double sum = 0;
            for (int j = std::max(0, i - w); j <= std::min(n - 1, i + w); ++j) sum += s.lib.insert[j];
            logLength.push_back(std::log10((sum / (2 * w + 1) + kRisk / std::max(1, n)) / (all + 1)));
        }
        stray = s.lib.strayMate + 1 / (all + 1);
    }
    // The read from its place in the contig outwards. `five`: its first letter is the outermost one.
    vector<uint8_t> outwards(const Fragment& f, int m, bool five) const {
        const uint8_t* raw = s.reads.raw(f.id, m);
        const int n = s.reads.length(f.id, m);
        vector<uint8_t> r(static_cast<size_t>(n));
        for (int j = 0; j < n; ++j) {
            const uint8_t y = raw[five ? n - 1 - j : j];
            r[static_cast<size_t>(j)] = y && five ? static_cast<uint8_t>((y & ~3) | (3 - (y & 3))) : y;
        }
        return r;
    }
    // Does the mate look out of end e from a place that is its only one? u: letters from its first one to the end.
    bool anchored(const Fragment& f, int m, int e, int& u) const {
        if (!s.onContigs(f, m)) return false;
        const Hit* h = s.hit(f, m);
        const int n = s.reads.length(f.id, m), size = s.length(e);
        if (h->target != (e >> 1) || (h->rev != 0) == ((e & 1) != 0)) return false;
        if (missing(*h, n, true) > kRim5) return false;
        u = (e & 1) ? size - h->pos : h->pos + n;
        if (u <= 0 || missing(*h, n, false) > std::max(kRim3, n - u)) return false;
        return alone(f, m);
    }
    bool alone(const Fragment& f, int m) const {             // no other place fits about as well as the best one
        const Hit* h = s.hit(f, m);
        for (int i = 1; i < f.n[m]; ++i) {
            const Hit& x = h[i];
            if (!s.isContig(x) && s.segments[x.target - s.contigs.size()].inContigs > 0) continue;   // the same place, as the graph tells it
            if (score(x) >= score(*h) - 12) return false;
        }
        return true;
    }
    // From which letter outwards on does the read stand on other contigs as well? There the genome goes on with something that is already written.
    int elsewhere(const Fragment& f, int m, int e, bool five) const {
        const int n = s.reads.length(f.id, m);
        int from = n;
        for (int i = 0; i < s.onContigs(f, m); ++i) {
            const Hit& x = s.hit(f, m)[i];
            if (x.target == (e >> 1) && (x.rev != 0) == (((e & 1) != 0) == five) && ((e & 1) ? x.pos + n > s.length(e) : x.pos < 0)) continue;   // over this end
            from = std::min(from, static_cast<int>(five == (x.rev != 0) ? x.from : n - x.to));
        }
        return from;
    }

    Grown at(int e) const {
        Grown g;
        const string tip = s.leave(e, s.lib.reach);          // outwards; its last letter is the contig's last one
        const int have = static_cast<int>(tip.size());
        struct Waiting { const Fragment* f; int m, u; vector<uint8_t> out; bool done; };
        vector<Waiting> waiting;
        vector<Molecule> laid;
        std::map<uint32_t, size_t> which;                    // molecule -> its place in `laid`
        vector<double> chain;                                // by place: the chance that nothing that shows it lies where it was laid
        const auto lay = [&](uint32_t id, Told r, bool anchored) {
            chain.resize(std::max(chain.size(), static_cast<size_t>(std::max(0, r.first + static_cast<int>(r.out.size())))), 1);
            for (int d = std::max(0, r.first); d < r.first + static_cast<int>(r.out.size()); ++d) chain[static_cast<size_t>(d)] = std::min(chain[static_cast<size_t>(d)], r.risk);
            const auto at = which.emplace(id, laid.size());
            if (at.second) laid.emplace_back();
            laid[at.first->second].reads.push_back(std::move(r));
            laid[at.first->second].anchored |= anchored;
        };
        for (const uint32_t i : s.atEnd[e]) {
            const Fragment& f = s.fragments[i];
            if (f.copy || !s.reads.raw(f.id, 0)) continue;
            for (int m = 0; m < 2; ++m) {
                int u = 0;
                if (!anchored(f, m, e, u)) continue;
                bool inside = false;
                for (int k = 0; k < s.onContigs(f, 1 - m); ++k) {
                    const Hit& x = s.hit(f, 1 - m)[k];
                    const int n = s.reads.length(f.id, 1 - m);
                    inside |= x.target == (e >> 1) && ((e & 1) ? x.pos + n <= s.length(e) : x.pos >= 0) && score(x) > n / 2;
                }
                if (inside) break;
                Waiting w{&f, 1 - m, u, outwards(f, 1 - m, true), false};
                const int to = elsewhere(f, 1 - m, e, true);
                w.out.resize(static_cast<size_t>(to <= kRim3 ? 0 : to));     // on another contig from its first letter on: it says who the neighbour is, not what comes before it
                if (!w.out.empty()) waiting.push_back(std::move(w));
                break;
            }
            // Reads that lie over the end themselves, whatever their mates do.
            for (int m = 0; m < 2; ++m) {
                int i = 0;                                       // its place at this end, not always its best one
                const int n = s.reads.length(f.id, m), size = s.length(e), all = s.onContigs(f, m);
                const auto over = [&](const Hit& x) { return x.target != (e >> 1) ? 0 : (e & 1) ? x.pos + n - size : -x.pos; };
                while (i < all && over(s.hit(f, m)[i]) <= 0) ++i;
                if (i == all) continue;
                const Hit& h = s.hit(f, m)[i];
                const bool five = (h.rev != 0) == ((e & 1) != 0);                 // its first letter is the outermost one
                if (missing(h, n, five) > over(h) + (five ? kRim5 : kRim3)) continue;    // it leaves the contig before the end
                if (elsewhere(f, m, e, five) < n) return g;                       // the genome goes on with something that is written already: no hole
                if (i || missing(h, n, !five) > (five ? kRim3 : kRim5) || !alone(f, m)) continue;
                Told r;
                r.out = outwards(f, m, five);
                r.first = over(h) - n;
                r.length = n;
                r.breaks = five ? breaks.five : breaks.three;
                r.five = five;
                int u = 0;
                lay(f.id, std::move(r), five && anchored(f, 1 - m, e, u));
                if (!waiting.empty() && waiting.back().f == &f && waiting.back().m == m) waiting.pop_back();   // it lies already
            }
        }
        vector<Column> text;                                 // log10 weight of each letter
        for (bool more = true; more;) {
            write(laid, text, tip);
            more = false;
            vector<Column> now(text);
            for (Column& c : now) {
                const double top = *std::max_element(c.begin(), c.end());
                double sum = 0;
                for (double& x : c) sum += x = std::pow(10.0, x - top);
                for (double& x : c) x /= sum;
            }
            vector<std::pair<size_t, Told>> sure;
            for (size_t i = 0; i < waiting.size(); ++i) {
                Waiting& w = waiting[i];
                if (w.done) continue;
                const int n = s.reads.length(w.f->id, w.m), size = static_cast<int>(w.out.size());
                double best = -1e300, all = 0, spoken = 0;
                int at = 0;
                const auto fits = [&](int j, int d) {        // letter j of the read at place d against chance, log10
                    const uint8_t y = w.out[static_cast<size_t>(j)];
                    const int c = d < 0 ? code(tip[static_cast<size_t>(have + d)]) : 0;
                    if (!y || c > 3) return 0.0;
                    const double er = error[y >> 2];
                    if (d < 0) return std::log10(4 * (c == (y & 3) ? 1 - er : er / 3));
                    double same = 0;
                    for (int o = 0; o < 4; ++o) same += now[static_cast<size_t>(d)][static_cast<size_t>(o)] * (o == (y & 3) ? 1 - er : er / 3);
                    return std::log10(4 * same);
                };
                for (int first = -std::min(have, n + kRim3); w.u + first + n < static_cast<int>(logLength.size()); ++first) {
                    if (w.u + first + n <= 0) continue;
                    double v = 0;
                    for (int j = 0; j < size && first + j < static_cast<int>(now.size()); ++j) v += fits(j, first + j);
                    const double t = v + logLength[static_cast<size_t>(w.u + first + n)];
                    if (t > best) { all = all * std::pow(10.0, std::max(-300.0, best - t)) + 1; best = t; at = first; spoken = v; }
                    else all += std::pow(10.0, t - best);
                }
                if (best < -1e299) { w.done = true; continue; }
                const double wrong = 1 - 1 / (all + std::pow(10.0, std::log10(stray) - best));
                if (spoken <= 0 || wrong > kRisk) continue;
                // Words of a genome come again sooner than chance would have it. What ties the read to the contig is the word that it shares with
                // the text there, or with what other reads show behind the end, and that is no surer than their own places.
                double tie = 1, odds = 0;
                const double places = std::pow(10.0, -logLength[static_cast<size_t>(w.u + at + n)]);
                for (int j = 0, k = 0; j < size && at + j < static_cast<int>(now.size()); ++j) {
                    odds += fits(j, at + j);
                    k += w.out[static_cast<size_t>(j)] != 0;
                    const double chance = std::max(std::pow(10.0, -std::max(0.0, odds)), twice[static_cast<size_t>(std::min(k, kLongestWord))]);
                    tie = std::min(tie, places * chance / (1 + places * chance) + (at + j < 0 ? 0 : chain[static_cast<size_t>(at + j)]));
                }
                if (tie > kRisk) continue;
                Told r;
                r.out = w.out;
                r.first = at;
                r.length = n;
                r.risk = std::max(tie, wrong);
                r.sure = static_cast<int>(now.size());
                r.breaks = breaks.five;
                r.five = true;
                sure.push_back({i, std::move(r)});
            }
            for (auto& x : sure) {
                Waiting& w = waiting[x.first];
                w.done = true;
                if (x.second.first + static_cast<int>(x.second.out.size()) <= 0) continue;
                lay(w.f->id, std::move(x.second), true);
                more = true;
            }
        }
        // The row of one letter that the text is in: how long it is, and by how many molecules it is shown. One that a single molecule counted may be
        // longer or shorter, and all that comes behind it is wrong with it.
        int row = 0, shown = 1 << 30;
        double counted = 0;
        for (int i = have; i-- > 0 && tip[static_cast<size_t>(i)] == tip.back();) ++row;
        char before = have ? tip.back() : 'N';
        for (size_t d = 0; d < text.size(); ++d) {
            const Column& c = text[d];
            const size_t b = static_cast<size_t>(std::max_element(c.begin(), c.end()) - c.begin());
            double sum = 0;
            for (const double x : c) sum += std::pow(10.0, x - c[b]);
            if ("ACGT"[b] != before) {
                if (shown == 1) counted += miscounts(miscount, row);
                row = 0;
                shown = 1 << 30;
                before = "ACGT"[b];
            }
            const double wrong = 1 - 1 / sum + counted + chain[d];
            if (wrong > kRisk) break;                        // the contig ends behind its last sure letter
            int molecules = 0;
            bool anchored = false;
            Column x;
            for (const Molecule& m : laid)
                if (says(m, static_cast<int>(d), x)) {
                    ++molecules;
                    anchored |= m.anchored && x[b] >= *std::max_element(x.begin(), x.end());
                }
            if (!anchored) break;                            // reads break off more often where contigs end: one that nothing else holds here is not enough
            ++row;
            shown = std::min(shown, molecules);
            g.text += "ACGT"[b];
            g.wrong.push_back(static_cast<float>(wrong));
            g.molecules.push_back(static_cast<uint16_t>(std::min(molecules, 65535)));
        }
        countedOnce(laid, tip, g);
        return g;
    }
    // Rows of one letter whose length is not as sure as their letters are, by the same rule as in a join (Witnesses::countedOnce). At the very end
    // an open letter is not written at all.
    void countedOnce(const vector<Molecule>& laid, const string& tip, Grown& g) const {
        const int have = static_cast<int>(tip.size()), size = static_cast<int>(g.text.size());
        const string t = tip + g.text;
        bool cut = false;
        for (int from = have, to = have; to < have + size; from = to) {
            const char c = t[static_cast<size_t>(to)];
            while (from > 0 && t[static_cast<size_t>(from - 1)] == c) --from;
            while (to < have + size && t[static_cast<size_t>(to)] == c) ++to;
            const double once = miscounts(miscount, to - from);
            if (once <= misread) continue;
            const int last = std::min(to, have + size - 1);  // the letter behind the row; at the very end nothing stands behind it
            int molecules = 0;
            for (const Molecule& m : laid)
                molecules += std::any_of(m.reads.begin(), m.reads.end(), [&](const Told& r) {
                    if (last - have >= r.turn && r.turned > kRisk) return false;
                    for (int i = std::max(0, from - 1); i <= last; ++i) {
                        const int j = i - have - r.first;
                        if (j < 0 || j >= static_cast<int>(r.out.size()) || !r.out[static_cast<size_t>(j)] || (r.out[static_cast<size_t>(j)] & 3) != code(t[static_cast<size_t>(i)])) return false;
                    }
                    return true;
                });
            const double wrong = allMiscount(once, static_cast<size_t>(molecules));
            const bool open = wrong > kRisk;
            if (to == have + size) { cut = open; break; }
            if (!open && molecules > 1) continue;
            int at = std::max(from, have) - have;
            for (int i = at; i < to - have; ++i) if (g.molecules[static_cast<size_t>(i)] <= g.molecules[static_cast<size_t>(at)]) at = i;
            g.counted.push_back({at, std::max(wrong, static_cast<double>(g.wrong[static_cast<size_t>(at)])), open});
        }
        if (!cut) return;
        g.text.pop_back();
        g.wrong.pop_back();
        g.molecules.pop_back();
    }
    void write(vector<Molecule>& laid, vector<Column>& text, const string& tip) const {
        for (Molecule& m : laid)                             // behind the first letter of the one mate the molecule is at its end, and the other one shows the adapter
            for (const Told& a : m.reads)
                if (a.five) for (Told& b : m.reads) if (!b.five) b.out.resize(std::min(b.out.size(), static_cast<size_t>(std::max(0, a.first + static_cast<int>(a.out.size()) - b.first))));
        for (Molecule& m : laid)
            for (Told& r : m.reads) {                        // does it turn back on itself, or on the contig before it?
                if (r.asked == r.out.size() + 1) continue;
                r.asked = r.out.size() + 1;
                vector<uint8_t> t;
                const int before = std::max(0, std::min(static_cast<int>(tip.size()) + r.first, s.lib.readMax));
                for (int d = r.first - before; d < r.first; ++d) {                             // the contig, and behind it what was known so far
                    int c = 4;
                    if (d < 0) c = code(tip[tip.size() - static_cast<size_t>(-d)]);
                    else if (d < static_cast<int>(text.size())) c = static_cast<int>(std::max_element(text[static_cast<size_t>(d)].begin(), text[static_cast<size_t>(d)].end()) - text[static_cast<size_t>(d)].begin());
                    t.push_back(static_cast<uint8_t>(c > 3 ? 0 : 63 << 2 | c));
                }
                t.insert(t.end(), r.out.begin(), r.out.end());
                const Fold z = folded(t, error);
                // It can turn at each of its letters, and lay any of them across from any other.
                const double likely = breaks.folded / static_cast<double>(std::max<size_t>(1, t.size() * r.out.size())) * std::pow(10.0, std::min(250.0, z.odds));
                r.turn = r.first - before + z.from;
                r.turned = likely / (1 + likely);
            }
        size_t size = 0;
        for (const Molecule& m : laid) for (const Told& r : m.reads) size = std::max(size, static_cast<size_t>(std::max(0, r.first + static_cast<int>(r.out.size()))));
        text.assign(size, Column{{0, 0, 0, 0}});
        for (const Molecule& m : laid)
            for (size_t d = 0; d < size; ++d) {
                Column c;
                if (says(m, static_cast<int>(d), c)) for (size_t o = 0; o < 4; ++o) text[d][o] += std::log10(c[o]);
            }
    }
    // What the molecule makes of each letter at place d.
    bool says(const Molecule& m, int d, Column& c) const {
        double foreign = 1;
        bool any = false;
        c = {{1, 1, 1, 1}};
        for (const Told& r : m.reads) {
            const int j = d - r.first;
            if (j < 0 || j >= static_cast<int>(r.out.size()) || !r.out[static_cast<size_t>(j)]) continue;
            const uint8_t y = r.out[static_cast<size_t>(j)];
            const double er = error[y >> 2];
            for (int o = 0; o < 4; ++o) c[static_cast<size_t>(o)] *= o == (y & 3) ? 1 - er : er / 3;
            const bool rim = j >= r.length - (r.five ? kRim5 : kRim3);
            foreign = std::min(foreign, 1 - std::pow(1 - r.breaks, std::max(0, d - r.sure) + 1) + (!rim ? 0 : r.five ? breaks.rimFive : breaks.rimThree) + (d < r.turn ? 0 : r.turned));
            any = true;
        }
        if (!any) return false;
        const double mean = (c[0] + c[1] + c[2] + c[3]) / 4;
        for (double& x : c) x = (1 - foreign) * x + foreign * mean;
        return true;
    }
};
}  // namespace

vector<Grown> grow(const State& s, int threads) {
    const Grower G(s, std::max(1, threads));
    vector<Grown> r(static_cast<size_t>(s.ends()));
    parallel(r.size(), std::max(1, threads), [&](size_t e) { if (!s.contigs[e >> 1].closed) r[e] = G.at(static_cast<int>(e)); });
    return r;
}

}  // namespace secondlayer
}  // namespace ts
