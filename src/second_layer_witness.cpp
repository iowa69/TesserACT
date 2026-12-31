// See second_layer_witness.h.
#include "second_layer_witness.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <tuple>

#include "envflags.h"
#include "one_place.h"
#include "rule_count.h"
#include "second_layer_parallel.h"
#include "second_layer_runs.h"
#include "second_layer_say.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {

using endstate::code;
using endstate::Fragment;
using endstate::Hit;
using endstate::State;
using std::string;
using std::vector;

namespace {

constexpr double kRisk = 1 / (1 + oneplace::kLossRatio);     // what may be wrong when a wrong statement costs a hundred missed ones
constexpr int kWord = 23;                                    // letters that a mate needs on a contig to be found there (end_state.cpp)
double log4(double x) { return std::log(x) / std::log(4.0); }
const int kTell = static_cast<int>(std::ceil(log4(oneplace::kLossRatio)));   // letters that fit by chance less often than the agreed risk

// ---- the bench: contig a, the text, contig b ----------------------------------------------------------------------------------------------
struct Bench {
    string text;                         // all letters
    int from = 0, to = 0;                // [from, to): the text of the join
    int endA = 0, startB = 0;            // contig a itself says [0, endA), contig b [startB, end); they may overlap
    int gap = 0;                         // letters between the contigs' own ends, as learnGaps() counts them: startB - endA less what is given up at the ends
    struct Stand { int contig; bool turned; int at, size; };   // a contig on the bench, its first letter there at `at`
    vector<Stand> stands;                // a, b, then the short pieces that the way leads through
    vector<int> known;                   // letters that are not N before each place
    int size() const { return static_cast<int>(text.size()); }
    int letters(int a, int b) const { return b > a ? known[b] - known[a] : 0; }
};

// A read on the bench, its leftmost letter at x.
struct Laid {
    uint32_t id = 0;                     // of its molecule
    uint8_t mate = 0;
    const uint8_t* own = nullptr;        // its letters, when the state does not have them (Outside)
    bool rev = false;                    // the bench shows its other strand
    bool loose = false;                  // it stands on no contig: laid by its letters and its mate
    bool turned = false;                 // see folded
    int x = 0, n = 0;
    int lo = 0, hi = 0;                  // the stretch of the bench that it bears out
    int molecule = 0;                    // number on this bench; the same for two mates, and for two copies of one molecule
    vector<float> sum;                   // log4 odds of its first i letters: this place against chance
    double odds(int a, int b) const { a = std::max(a, x); b = std::min(b, x + n); return b > a ? sum[b - x] - sum[a - x] : 0; }
};
struct Molecule { int read[2] = {-1, -1}; };
// A read that says the same as the record up to a place, and something else behind it. Either the letters before the place stand in the genome
// once more, with another neighbour, or the read is a foreign one.
struct Leave {
    uint32_t id = 0;                     // of its molecule
    int at = 0;                          // the first place that it contradicts (to the right), or the last one and one more (to the left)
    bool right = false;
    int five = 0;                        // where the molecule begins, and on which strand: two that share it are one
    bool rev = false;
    string rest;                         // what it says instead, from the place outwards
    bool foreign = false;                // what it says instead stands elsewhere, but nowhere behind the letters before the break: two pieces in one read
    int jump = 0;                        // the rest stands on the bench so many letters back (> 0: letters are read twice) or on (< 0); 0: nowhere
};
struct Border { int at; bool right; };   // where at least two molecules leave together, with the same letters

// Stretches of a text that it repeats `apart` letters further on, single other letters allowed: [from, to) and [from + apart, to + apart).
struct Run { int from, to, score; };
constexpr int kOther = 3;                                    // letters that must fit to make up for one that does not: log4 odds at the agreed risk
template <class Fn> void runs(const string& t, int apart, Fn fn) {
    int sum = 0, best = 0, from = 0, to = 0;
    const int n = static_cast<int>(t.size()) - apart;
    for (int i = 0; i < n; ++i) {
        const char x = t[static_cast<size_t>(i)], y = t[static_cast<size_t>(i + apart)];
        if (x == 'N' || y == 'N') continue;
        if (x == y) {
            if (!sum) from = i;
            if (++sum > best) { best = sum; to = i + 1; }
        } else if (sum && (sum -= kOther) <= 0) {
            fn(Run{from, to, best});
            sum = best = 0;
        }
    }
    if (best) fn(Run{from, to, best});
}

}  // namespace

bool Proof::proven() const { return weakest > 0 && wrong <= barRisk() && !copy; }

// How often does the word of m letters that ends at a place of the contigs end again u letters further on? The mean over all u within reach.
std::array<double, kLongestWord + 1> repeatedWords(const State& s, int threads) {
    const int reach = s.lib.reach;
    std::array<double, kLongestWord + 1> twice{};
    vector<std::array<uint64_t, kLongestWord + 1>> part(s.contigs.size());
    parallel(part.size(), threads, [&](size_t c) {
        const string& x = s.contigs[c].seq;
        part[c].fill(0);
        for (int i = kLongestWord; i + reach < static_cast<int>(x.size()); i += 3)              // a third of all places is plenty, and saves time
            for (int u = 1; u <= reach; ++u) {
                int m = 0;
                while (m < kLongestWord && x[i - m] == x[i + u - m] && x[i - m] != 'N') ++m;
                ++part[c][static_cast<size_t>(m)];
            }
    });
    double all = 0, sum = 0;
    for (const auto& p : part) for (const uint64_t x : p) all += static_cast<double>(x);
    for (int m = kLongestWord; m >= 0; --m) {
        for (const auto& p : part) sum += static_cast<double>(p[static_cast<size_t>(m)]);
        twice[static_cast<size_t>(m)] = (sum + std::pow(4.0, -m)) / (all + 1);         // chance, where nothing was counted
    }
    return twice;
}

struct Witnesses::Impl {
    const State& s;
    const int threads;
    std::array<double, 64> error{};      // of a letter, by its quality
    std::array<float, 64> same{}, other{};   // log4 odds of a letter that fits, and of one that does not
    vector<double> length;               // density of the length of a molecule, stray ones with it
    vector<double> wide;                 // see learnReach
    vector<double> gaps;                 // see learnGaps
    double gapWidth = 1;
    std::array<double, kLongestWord + 1> twice{};   // by length of a word: how often it stands again at a given distance within reach
    vector<double> rows;                 // rows[m]: stretches of the contigs that they repeat within reach for at least m letters
    vector<double> slips;                // by number of letters: how often, per letter, a read has so many too many or too few
    vector<double> miscount;             // with allReads: how often a read miscounts a run of one letter, by its length
    double misread = 0;                  // of all letters that are read, the share that is wrong
    int reach = 0;
    const bool ownGap = env::on("TESSERACT_LAYER_LAW_GAP", false), bothEnds = env::on("TESSERACT_LAYER_TRIM_BOTH", false);
    const bool allReads = env::on("TESSERACT_LAYER_ALL_READS", false), fairForeign = env::on("TESSERACT_LAYER_FOREIGN", false);

    Impl(const State& state, int th) : s(state), threads(std::max(1, th)) {
        const endstate::Library& L = s.lib;
        reach = L.reach;
        double seen = 0, wrong = 0;
        for (int q = 0; q < 64; ++q) { seen += static_cast<double>(L.seenQ[q]); wrong += static_cast<double>(L.wrongQ[q]); }
        const double mean = misread = (wrong + 1) / (seen + oneplace::kLossRatio);
        for (int q = 0; q < 64; ++q) {
            error[q] = std::min(0.75, (static_cast<double>(L.wrongQ[q]) + oneplace::kLossRatio * mean) / (static_cast<double>(L.seenQ[q]) + oneplace::kLossRatio));
            same[q] = static_cast<float>(log4(4 * (1 - error[q])));
            other[q] = static_cast<float>(log4(4 * error[q] / 3));
        }
        learnLengths();
        learnReach();
        twice = repeatedWords(s, threads);
        learnRows();
        learnSlips();
    }
    void learnLengths() {
        const auto& h = s.lib.insert;
        const int n = std::min(static_cast<int>(h.size()), 2 * reach + 1);
        double all = 0, sum = 0, square = 0;
        for (int i = 0; i < n; ++i) { all += h[i]; sum += h[i] * i; square += h[i] * i * i; }
        length.assign(static_cast<size_t>(std::max(n, 1)), 1.0 / std::max(n, 1));
        if (all < 1) return;
        std::fill(length.begin(), length.end(), 0.0);
        const double sd = std::sqrt(std::max(1.0, square / all - sum / all * (sum / all))), soft = std::max(1.0, 0.9 * sd * std::pow(all, -0.2));   // Silverman's rule
        const int w = static_cast<int>(3 * soft);
        vector<double> kernel;
        double total = 0;
        for (int i = -w; i <= w; ++i) { kernel.push_back(std::exp(-0.5 * i * i / (soft * soft))); total += kernel.back(); }
        for (int i = 0; i < n; ++i)
            if (h[i] > 0) for (int j = std::max(1, i - w); j <= std::min(n - 1, i + w); ++j) length[j] += h[i] * kernel[j - i + w] / total;
        const double stray = s.lib.strayMate + 1 / (all + 1);
        for (double& x : length) x = (1 - stray) * x / all + stray / n;
    }
    void learnReach() {                  // wide[g + reach]: sum over the lengths l of their share * max(1, l - g)
        for (int g = -reach; g <= static_cast<int>(length.size()); ++g) {
            double sum = 0;
            for (size_t l = 1; l < length.size(); ++l) sum += length[l] * std::max(1.0, static_cast<double>(l) - g);
            wide.push_back(sum);
        }
    }
    double lengthAt(int l) const { return l > 0 && l < static_cast<int>(length.size()) ? length[l] : length[0]; }
    // How long are the stretches that a contig repeats a little further on? The rows of repeats of this genome, and what chance makes.
    void learnRows() {
        const size_t most = static_cast<size_t>(2 * reach + 2);
        vector<vector<uint64_t>> part(s.contigs.size(), vector<uint64_t>());
        parallel(part.size(), threads, [&](size_t c) {
            part[c].assign(most, 0);
            for (int u = 1; u <= reach; ++u) runs(s.contigs[c].seq, u, [&](const Run& r) { ++part[c][std::min(most - 1, static_cast<size_t>(r.score))]; });
        });
        rows.assign(most, 0);
        double sum = 0;
        for (size_t m = most; m-- > 0;) { for (const auto& p : part) sum += static_cast<double>(p[m]); rows[m] = sum; }
    }
    // A stretch of m letters is repeated here: how likely does it go on for `more` letters? One that this sample never shows is not impossible; it
    // counts as much as the agreed risk.
    double longerRow(int m, int more) const {
        const auto at = [&](int k) { return rows[std::min(rows.size() - 1, static_cast<size_t>(std::max(0, k)))] + kRisk; };
        return at(m + more) / at(m);
    }
    // A read that has a letter too many or too few stands on one contig at two places beside each other.
    void learnSlips() {
        vector<double> seen(static_cast<size_t>(kTell + 1), 0);
        slips.assign(seen.size(), 0);
        double places = 0;
        const int part = allReads ? endstate::kSeen - 1 : kWord;  // both parts must be long enough to be placed
        for (const Fragment& f : s.fragments) {
            if (f.copy) continue;
            for (int m = 0; m < 2; ++m) {
                const int n = s.reads.length(f.id, m), k = s.onContigs(f, m);
                const Hit* h = s.hit(f, m);
                if (!k || n <= 2 * part) continue;
                places += n - 2 * part;
                for (int i = 0; i < k; ++i)
                    for (int j = 0; j < k; ++j) {
                        const int by = std::abs(h[i].pos - h[j].pos);
                        // with allReads as many letters at the rims need not fit as in the reads that are only counted: both sides of the share by one rule
                        const int left = !allReads ? kTell : h[i].rev ? endstate::kRim3 : endstate::kRim5, right = !allReads ? kTell : h[i].rev ? endstate::kRim5 : endstate::kRim3;
                        if (h[i].target == h[j].target && h[i].rev == h[j].rev && by && by <= kTell && h[i].from <= left && h[j].to >= n - right && h[i].to < n - right && h[j].from > left) { ++seen[static_cast<size_t>(by)]; i = k; break; }
                    }
            }
        }
        if (allReads) {                                          // every read that slipped is among the fragments, of the others only a few: here are the rest
            double more = 0;
            for (size_t n = 2 * static_cast<size_t>(part) + 1; n < s.lib.quietReads.size(); ++n) more += static_cast<double>(n - 2 * static_cast<size_t>(part)) * static_cast<double>(s.lib.quietReads[n]);
            places += more * s.lib.unique();
            miscount = miscountedRuns(s);
            fired::add(fired::LayerAllReads, more > 0);
        }
        for (int e = 1; e <= kTell; ++e) slips[static_cast<size_t>(e)] = (seen[static_cast<size_t>(e)] + 1) / (places + oneplace::kLossRatio);
    }
    double repeated(double letters) const { return twice[static_cast<size_t>(std::max(0.0, std::min<double>(kLongestWord, std::floor(letters))))]; }

    // ---- laying the reads ----
    Bench bench(const Join& j) const {
        const string &a = s.contigs[j.a >> 1].seq, &b = s.contigs[j.b >> 1].seq;
        const int most = reach + s.lib.readMax, na = std::min(static_cast<int>(a.size()) - j.trimA, most), nb = std::min(static_cast<int>(b.size()) - j.trimB, most);
        const string x = s.leave(j.a, j.trimA + na), y = s.enter(j.b, j.trimB + nb);
        Bench r;
        r.text = x.substr(0, static_cast<size_t>(na)) + j.text + y.substr(static_cast<size_t>(j.trimB));
        r.from = na;
        r.to = na + static_cast<int>(j.text.size());
        r.endA = na;
        r.startB = r.to;
        r.gap = j.gap;
        if (j.text.empty()) {
            r.startB -= std::min(na, j.trimB);                         // b says the last letters of a as well
            if (bothEnds) r.endA += std::min(nb, j.trimA);             // and a the first ones of b, when they were given up there
            if (r.endA > na) fired::add(fired::LayerTrimBoth, 1, "contigs=" + std::to_string(a.size()) + "," + std::to_string(b.size()) + " given_up=" + std::to_string(j.trimA) + "," + std::to_string(j.trimB) + " gap=" + std::to_string(j.gap));
        }
        const int sizeA = static_cast<int>(a.size()), sizeB = static_cast<int>(b.size());
        r.stands.push_back({j.a >> 1, (j.a & 1) == 0, r.from + j.trimA - sizeA, sizeA});
        r.stands.push_back({j.b >> 1, (j.b & 1) != 0, r.to - j.trimB, sizeB});
        for (const Passed& p : j.through) r.stands.push_back({p.end >> 1, (p.end & 1) != 0, r.from + j.trimA + p.gap, p.size});
        r.known.assign(1, 0);
        for (const char c : r.text) r.known.push_back(r.known.back() + (code(c) < 4));
        return r;
    }
    // Place of a hit's read on the bench; false: the hit is on no contig that stands there.
    bool place(const Bench& B, const Hit& h, int n, int& x, bool& rev) const {
        if (!s.isContig(h)) return false;
        for (const Bench::Stand& c : B.stands) {
            if (c.contig != h.target) continue;
            x = c.turned ? c.at + c.size - h.pos - n : c.at + h.pos;
            rev = (h.rev != 0) != c.turned;
            return true;
        }
        return false;
    }
    void judge(const uint8_t* raw, int n, int x, bool rev, const string& t, vector<float>& sum) const {
        sum.assign(static_cast<size_t>(n) + 1, 0);
        for (int i = 0; i < n; ++i) {
            const uint8_t y = raw[rev ? n - 1 - i : i];
            const int at = x + i, c = at < 0 || at >= static_cast<int>(t.size()) ? 4 : code(t[static_cast<size_t>(at)]);
            sum[i + 1] = sum[i] + (!y || c > 3 ? 0 : (rev ? 3 - (y & 3) : y & 3) == c ? same[y >> 2] : other[y >> 2]);
        }
    }
    // The stretch of the read that fits best.
    static void stretch(Laid& r) {
        size_t low = 0, from = 0, to = 0;
        double best = 0;
        for (size_t i = 1; i < r.sum.size(); ++i) {
            if (r.sum[i - 1] < r.sum[low]) low = i - 1;
            if (r.sum[i] - r.sum[low] > best) { best = r.sum[i] - r.sum[low]; from = low; to = i; }
        }
        r.lo = r.x + static_cast<int>(from);
        r.hi = r.x + static_cast<int>(to);
    }
    double onContig(const Fragment& f, int m, const Hit& h, int from, int to) const {   // log4 odds of letters [from, to) of the read, as the hit lays it
        const uint8_t* raw = s.reads.raw(f.id, m);
        const int n = s.reads.length(f.id, m);
        vector<float> sum;
        judge(raw, n, h.pos, h.rev != 0, s.contigs[h.target].seq, sum);
        return sum[static_cast<size_t>(to)] - sum[static_cast<size_t>(from)];
    }

    // Do all letters of the read behind an end stand on the other strand of what lies before it (or before the other end)? Then the molecule
    // may have folded back on itself. Not when the read shows the other contig as well.
    bool folded(const uint8_t* raw, const Laid& r, const Bench& B) const {
        const double tell = log4(oneplace::kLossRatio * 2 * B.size());
        for (const bool right : {true, false}) {
            const int from = right ? std::max(B.endA, r.x) : r.x, to = right ? r.x + r.n : std::min(B.startB, r.x + r.n);
            if (to - from < kTell || (right ? r.lo >= B.endA : r.hi <= B.startB)) continue;
            if ((right ? r.odds(B.startB, B.size()) : r.odds(0, B.endA)) >= tell) continue;
            for (int end = to - from; end <= B.size(); ++end) {          // turned round, its first letter lies before `end`
                if (end > B.endA && end - (to - from) < B.startB) continue;
                double sum = 0;
                for (int i = 0; i < to - from && sum > -tell; ++i) {
                    const uint8_t y = raw[r.rev ? r.n - 1 - (from + i - r.x) : from + i - r.x];
                    const int c = code(B.text[static_cast<size_t>(end - 1 - i)]);
                    if (y && c < 4) sum += (r.rev ? 3 - (y & 3) : y & 3) == 3 - c ? same[y >> 2] : other[y >> 2];
                }
                if (sum >= tell) return true;
            }
        }
        return false;
    }

    // Where do the reads of a molecule leave the record? Asked at every place that they have here, for a copy elsewhere shows it as well; a mate
    // that stands on no contig where `loose` laid it.
    struct At { int x, n; bool rev; };
    void leaves(const Fragment& f, const Bench& B, const Laid* loose, vector<Leave>& out) const {
        const double tell = log4(oneplace::kLossRatio * 2 * B.size());
        vector<At> at[2];
        for (int m = 0; m < 2; ++m) {
            const int n = s.reads.length(f.id, m), k = s.onContigs(f, m);
            const Hit* h = s.hit(f, m);
            At a{0, n, false};
            for (int i = 0; i < k; ++i) if (place(B, h[i], n, a.x, a.rev) && a.x + n > 0 && a.x < B.size()) at[m].push_back(a);
            if (loose && loose->mate == m) at[m].push_back({loose->x, loose->n, loose->rev});
        }
        for (int m = 0; m < 2; ++m)
            for (const At& a : at[m]) {
                const uint8_t* raw = s.reads.raw(f.id, m);
                Laid r;
                r.x = a.x; r.n = a.n; r.rev = a.rev;
                judge(raw, a.n, a.x, a.rev, B.text, r.sum);
                stretch(r);
                if (r.odds(r.lo, r.hi) < tell) continue;
                for (const bool right : {true, false}) {
                    const int lo = right ? r.hi : std::max(r.x, 0), hi = right ? std::min(r.x + r.n, B.size()) : r.lo;
                    if (hi - lo < tell || r.odds(lo, hi) > -tell) continue;
                    // A molecule shorter than its reads: what comes behind its other end is of the machine.
                    bool over = false;
                    for (const At& o : at[1 - m]) over |= o.rev != a.rev && std::abs((o.rev ? o.x + o.n : o.x) - (right ? r.hi : r.lo)) <= kTell;
                    if (over) continue;
                    Leave l;
                    l.id = f.id;
                    l.at = right ? r.hi : r.lo;
                    l.right = right;
                    l.rev = r.rev;
                    l.five = r.rev ? r.x + r.n : r.x;
                    auto byte = [&](int x) { return raw[r.rev ? r.n - 1 - (x - r.x) : x - r.x]; };
                    auto base = [&](int x) { const uint8_t y = byte(x); return !y ? 4 : r.rev ? 3 - (y & 3) : y & 3; };
                    for (int i = 0; i < hi - lo; ++i) l.rest += "ACGTN"[base(right ? lo + i : hi - 1 - i)];
                    const int all = static_cast<int>(f.n[m]), cut = l.at - r.x;     // the break, counted in letters of the read
                    const Hit* h = s.hit(f, m);
                    bool behind = false;
                    for (int i = 0; i < all; ++i) {
                        const bool same = (h[i].rev != 0) == r.rev;
                        const int from = same ? h[i].from : r.n - h[i].to, to = same ? h[i].to : r.n - h[i].from;
                        if (right ? to < hi - r.x - kTell || from > cut + kTell : from > std::max(0, -r.x) + kTell || to < cut - kTell) continue;
                        l.foreign = true;
                        behind |= right ? from <= cut - kTell : to >= cut + kTell;
                    }
                    l.foreign &= !behind;
                    double best = tell;
                    for (int by = right ? hi - B.size() : -lo; by <= (right ? lo : B.size() - hi); ++by) {     // the rest, moved to the left (right) by so much
                        if (!by) continue;
                        double sum = 0;
                        for (int i = 0; i < hi - lo && sum > -tell; ++i) {
                            const int x = right ? lo + i : hi - 1 - i, c = code(B.text[static_cast<size_t>(right ? x - by : x + by)]), b = base(x);
                            if (b < 4 && c < 4) sum += b == c ? same[byte(x) >> 2] : other[byte(x) >> 2];
                        }
                        if (sum >= best) { best = sum; l.jump = by; }
                    }
                    out.push_back(std::move(l));
                }
            }
    }
    // Two that leave at the same place with the same letters are no accident: there a stretch ends that the genome has more than once.
    static vector<Border> borders(vector<Leave>& v) {
        ::steady::sort(v.begin(), v.end(), [](const Leave& a, const Leave& b) { return std::tie(a.right, a.at, a.five, a.rev, a.id, a.rest) < std::tie(b.right, b.at, b.five, b.rev, b.id, b.rest); });
        vector<Border> r;
        for (size_t i = 0; i < v.size(); ++i)
            for (size_t k = i + 1; k < v.size() && v[k].right == v[i].right && v[k].at - v[i].at <= kTell; ++k) {
                if (v[k].id == v[i].id || (v[k].five == v[i].five && v[k].rev == v[i].rev)) continue;     // two mates, or two copies of one molecule
                // laid on each other by their places, not by where each of them was seen to leave
                const int by = v[k].right ? v[k].at - v[i].at : v[i].at - v[k].at;
                int fit = 0;
                for (int a = std::max(0, by), b = a - by; a < static_cast<int>(v[i].rest.size()) && b < static_cast<int>(v[k].rest.size()); ++a, ++b) {
                    const char x = v[i].rest[static_cast<size_t>(a)], y = v[k].rest[static_cast<size_t>(b)];
                    if (x != 'N' && y != 'N') fit += x == y ? 1 : -kOther;
                }
                if (fit < 2 * kTell) continue;
                r.push_back({v[i].at, v[i].right});
                break;
            }
        return r;
    }

    void lay(const Join& j, const Bench& B, vector<Laid>& reads, vector<Molecule>& molecules, vector<Leave>& left, Proof& p) const {
        std::set<uint32_t> near;
        for (const int e : {j.a, j.b}) for (const uint32_t f : s.atEnd[e]) near.insert(f);
        for (const Passed& q : j.through) for (const int e : {q.end, q.end ^ 1}) for (const uint32_t f : s.atEnd[e]) near.insert(f);
        for (const uint32_t k : near) {
            const Fragment& f = s.fragments[k];
            if (f.copy || !s.reads.raw(f.id, 0)) continue;
            Laid on[2];
            bool have[2] = {false, false};
            for (int m = 0; m < 2; ++m) {
                const int n = s.reads.length(f.id, m), hits = s.onContigs(f, m);
                const uint8_t* raw = s.reads.raw(f.id, m);
                const Hit* h = s.hit(f, m);
                double best = -1e300;
                for (int i = 0; i < hits; ++i) {
                    Laid r;
                    if (!place(B, h[i], n, r.x, r.rev) || r.x + n <= 0 || r.x >= B.size()) continue;
                    judge(raw, n, r.x, r.rev, B.text, r.sum);
                    stretch(r);
                    const double w = r.sum[static_cast<size_t>(r.hi - r.x)] - r.sum[static_cast<size_t>(r.lo - r.x)];
                    if (w <= best) continue;
                    best = w;
                    r.id = f.id;
                    r.mate = static_cast<uint8_t>(m);
                    r.n = n;
                    on[m] = std::move(r);
                    have[m] = true;
                }
                if (!have[m]) continue;
                // Another place of the contigs that shows the read as well?
                Laid& r = on[m];
                for (int i = 0; i < hits; ++i) {
                    int x = 0;
                    bool rev = false;
                    if (place(B, h[i], n, x, rev) && rev == r.rev && std::abs(x - r.x) <= 2) continue;
                    if (onContig(f, m, h[i], h[i].from, h[i].to) > best - log4(oneplace::kLossRatio)) have[m] = false;
                }
                if (have[m]) r.turned = folded(raw, r, B);
            }
            for (int m = 0; m < 2; ++m) {                          // a mate that stands on no contig
                if (have[m] || !have[1 - m] || s.onContigs(f, m) > 0) continue;
                const Laid& o = on[1 - m];
                const int n = s.reads.length(f.id, m);
                if (!n) continue;
                Laid r;
                r.rev = !o.rev;
                double all = 0, best = -1e300;
                int at = 0;
                vector<float> sum;
                vector<double> w;
                for (int l = n; l < static_cast<int>(length.size()); ++l) {
                    const int x = o.rev ? o.x + o.n - l : o.x + l - n;
                    if (x + n <= 0 || x >= B.size()) continue;
                    judge(s.reads.raw(f.id, m), n, x, r.rev, B.text, sum);
                    const double v = sum.back() + log4(length[static_cast<size_t>(l)]);
                    w.push_back(v);
                    if (v > best) { best = v; at = x; }
                }
                if (w.empty()) continue;
                for (const double v : w) all += std::pow(4.0, v - best);
                if (1 / all < 1 - kRisk) continue;
                r.x = at;
                r.n = n;
                r.id = f.id;
                r.mate = static_cast<uint8_t>(m);
                r.loose = true;
                judge(s.reads.raw(f.id, m), n, at, r.rev, B.text, r.sum);
                stretch(r);
                if (r.sum[static_cast<size_t>(r.hi - r.x)] - r.sum[static_cast<size_t>(r.lo - r.x)] < log4(oneplace::kLossRatio * static_cast<double>(w.size()))) continue;
                on[m] = std::move(r);
                have[m] = true;
            }
            leaves(f, B, have[0] && on[0].loose ? &on[0] : have[1] && on[1].loose ? &on[1] : nullptr, left);
            for (int m = 0; m < 2; ++m) if (have[m]) reads.push_back(std::move(on[m]));
        }
        // By their places, so that neither the numbers of the pairs nor of the contigs matter. Molecules with the same two first letters are one.
        std::map<uint32_t, std::array<int, 4>> name;
        for (const Laid& r : reads) {
            auto& v = name.insert({r.id, {{-(1 << 30), 0, -(1 << 30), 0}}}).first->second;
            const int five = r.rev ? r.x + r.n : r.x;
            if (r.rev) { v[2] = five; v[3] = 1; } else { v[0] = five; v[1] = 1; }
        }
        ::steady::sort(reads.begin(), reads.end(), [&](const Laid& a, const Laid& b) {
            const auto &x = name[a.id], &y = name[b.id];
            if (x != y) return x < y;
            if (a.id != b.id) return a.id < b.id;
            return a.mate < b.mate;
        });
        std::map<std::array<int, 4>, int> number;
        for (size_t i = 0; i < reads.size(); ++i) {
            const auto k = number.insert({name[reads[i].id], static_cast<int>(molecules.size())});
            if (k.second) molecules.emplace_back();
            reads[i].molecule = k.first->second;
            int& at = molecules[static_cast<size_t>(reads[i].molecule)].read[reads[i].rev];
            if (at < 0) at = static_cast<int>(i);
        }
        std::map<int, std::pair<bool, bool>> hang;                 // by molecule: something else behind the end; turned
        for (const Laid& r : reads) {
            if (r.loose) continue;
            const bool overA = r.x < B.endA && r.x + r.n >= B.endA + kTell, overB = r.x + r.n > B.startB && r.x <= B.startB - kTell;
            if (!overA && !overB) continue;
            const auto rest = [&](int first, int last) { return std::min(overA ? r.odds(std::max(r.hi, B.endA), last) : 0, overB ? r.odds(first, std::min(r.lo, B.startB)) : 0); };
            const double all = rest(0, B.size());
            bool other = all < -log4(oneplace::kLossRatio);
            if (other && fairForeign) {
                // What comes behind the other end of a molecule shorter than its reads is of the machine. And a read can go elsewhere at each of
                // its letters, so that it does must be so much likelier than an error: a single wrong letter at its rim says nothing.
                int first = 0, last = B.size();
                const int mate = molecules[static_cast<size_t>(r.molecule)].read[!r.rev];
                if (mate >= 0) {
                    const Laid& o = reads[static_cast<size_t>(mate)];
                    if (r.rev) first = std::max(first, o.x); else last = std::min(last, o.x + o.n);
                }
                other = rest(first, last) < -log4(oneplace::kLossRatio * r.n);
                if (!other) fired::add(fired::LayerForeign);
            }
            auto& h = hang[r.molecule];
            h.first |= other;
            h.second |= r.turned;
        }
        for (const auto& h : hang) { ++p.hanging; p.foreign += h.second.first; p.turned += h.second.second; }
    }

    // ---- the stretch between the two contigs' own letters ----
    Sides sides(const Join& j) const {
        const Bench B = bench(j);
        vector<Laid> reads;
        vector<Molecule> molecules;
        vector<Leave> left;
        Proof p;
        lay(j, B, reads, molecules, left, p);
        const int a = B.from + j.trimA, b = B.to - j.trimB, lo = std::min(a, b), hi = std::max(a, b), wide = hi - lo + 2 * kTell;
        const double tell = log4(oneplace::kLossRatio);
        // Does a read say something else than the record in [from, to)? One other letter is an error, more of them are not, and nor is one that a second
        // molecule shows as well.
        std::map<std::pair<int, int>, std::set<int>> others;       // by place and letter: molecules
        const auto each = [&](const Laid& r, int from, int to, const auto& fn) {
            const uint8_t* raw = s.reads.raw(r.id, r.mate);
            for (int x = std::max({from, r.x, 0}); x < std::min({to, r.x + r.n, B.size()}); ++x) {
                const double w = r.sum[static_cast<size_t>(x - r.x)] - r.sum[static_cast<size_t>(x - r.x) + 1];
                if (w <= 0) continue;
                const uint8_t y = raw[r.rev ? r.n - 1 - (x - r.x) : x - r.x];
                fn(x, r.rev ? 3 - (y & 3) : y & 3, w);
            }
        };
        for (const Laid& r : reads) if (!r.turned) each(r, 0, B.size(), [&](int x, int letter, double) { others[{x, letter}].insert(r.molecule); });
        const auto other = [&](const Laid& r, int from, int to) {
            double sum = 0;
            bool shared = false;
            each(r, from, to, [&](int x, int letter, double w) { sum += w; shared = shared || others[{x, letter}].size() > 1; });
            return shared || sum > log4(oneplace::kLossRatio * r.n);
        };
        Sides found;
        found.letters = a > b ? B.letters(lo, hi) : 0;
        std::set<int> across, fromA, fromB;
        vector<char> fits(reads.size(), 0);
        for (size_t k = 0; k < reads.size(); ++k) {
            const Laid& r = reads[k];
            fits[k] = !r.turned && !other(r, 0, B.size());
            if (r.turned || other(r, lo, hi)) continue;
            const bool ofA = r.odds(0, lo) >= tell && !other(r, 0, lo), ofB = r.odds(hi, B.size()) >= tell && !other(r, hi, B.size());
            if (ofA && ofB && fits[k]) { across.insert(r.molecule); found.letters = std::max(found.letters, std::min(r.odds(0, hi), r.odds(lo, B.size()))); }
            else if (ofA && other(r, hi, B.size())) fromA.insert(r.molecule);
            else if (ofB && other(r, 0, lo)) fromB.insert(r.molecule);
        }
        found.across = static_cast<int>(across.size());
        for (const int m : fromA) found.leaveA += !across.count(m);
        for (const int m : fromB) found.leaveB += !across.count(m);
        vector<int> lengths;
        vector<std::pair<const Laid*, const Laid*>> reaches;       // the reads of each molecule that reaches over the stretch, as they lie; the second may be none
        for (const Molecule& m : molecules) {
            int from = B.size(), to = 0, mates = 0;
            const Laid* read[2] = {nullptr, nullptr};
            for (const int k : m.read) if (k >= 0 && fits[static_cast<size_t>(k)]) { const Laid& r = reads[static_cast<size_t>(k)]; from = std::min(from, r.x); to = std::max(to, r.x + r.n); read[mates++] = &r; }
            if (to - from > reach) continue;
            if (mates == 2 && read[1]->x < read[0]->x) std::swap(read[0], read[1]);
            const auto over = [&](int by) { return from <= lo - kTell + by && to >= hi + kTell + by; };
            found.over += over(0);
            if (over(0) && mates == 2) lengths.push_back(to - from);
            if (over(0)) reaches.push_back({read[0], read[1]});
            found.besideA += over(-wide);
            found.besideB += over(wide);
        }
        // Another distance: `d` letters more. A molecule that reaches over the stretch is longer by them, and has as many places to do so as it has letters to spare.
        const auto places = [&](int d) { double sum = 1e-9; for (int l = std::max(1, wide + d); l < static_cast<int>(length.size()); ++l) sum += length[static_cast<size_t>(l)] * (l - wide - d + 1); return sum; };
        const double usual = places(0);
        const auto longer = [&](int d) {
            double sum = static_cast<double>(lengths.size()) * std::log(usual / places(d));
            for (const int l : lengths) sum += std::log(lengthAt(l + d) / lengthAt(l));
            return std::exp(std::min(300.0, sum));
        };
        found.apart = 0;
        for (int u = 1; u <= reach; ++u) {
            const double again = std::max(shifted(B, 0, B.size(), lo, hi, u), shifted(B, 0, B.size(), lo, hi, -u));
            for (const int d : {-u, u}) {
                const double fit = a > b ? shifted(B, 0, hi, lo, B.size(), d) : 0;
                found.apart += std::min(1.0, repeated(found.letters) / repeated(std::max(fit, again))) * std::pow(4.0, std::min(0.0, fit)) * longer(d);
            }
        }
        // Does what lies there stand once more, in the same direction, so many letters on? Then there may be a row of such units, and one more of them than the
        // two contigs show. A molecule may lie as before in a longer row, as long as it does not leave the letters that the units share. Else its reads
        // stand further apart, and one read cannot.
        const auto unitMore = [&](int d) {
            // Of the places [from, from + l) that reach over the stretch, those within [a, b].
            const auto shared = [&](int l, int a, int b) { return std::max(0, std::min(b, lo - kTell) - std::max(a, hi + kTell - l) + 1); };
            const auto leaves = [&](int l) { return shared(l, hi + d - l + 1, lo - d - 1); };
            const auto apart = [&](int l, int n, int m) { return shared(l, lo - d + m - l, hi + d - n); };      // their reads have n and m letters
            std::map<std::pair<int, int>, double> usually;    // what a molecule with such reads says on average where there is no unit more
            double chance = 0;
            for (const auto& m : reaches) {
                const Laid &x = *m.first, &y = m.second ? *m.second : x;
                const int from = x.x, l = std::max(x.x + x.n, y.x + y.n) - from;
                double now = shared(l, from, from) - (leaves(l) && from > hi + d - l && from < lo - d);
                if (m.second && x.x + x.n <= hi + d && y.x >= lo - d) now += lengthAt(l + d) / lengthAt(l);
                const auto kind = usually.insert({{x.n, m.second ? y.n : 0}, 0});
                if (double& mean = kind.first->second; kind.second) {
                    double all = 0;
                    for (int i = m.second ? wide : l; i <= (m.second ? reach : l); ++i) {
                        const double share = m.second ? lengthAt(i) : 1;
                        all += share * (i - wide + 1);
                        mean += share * (i - wide + 1 - leaves(i)) + (m.second ? lengthAt(i + d) * apart(i, x.n, y.n) : 0);
                    }
                    mean /= all;
                }
                chance += std::log(std::max(kRisk, now) / std::max(kRisk, kind.first->second));
            }
            return std::exp(std::min(300.0, chance));
        };
        vector<double> row(static_cast<size_t>(reach) + 1, 0);      // by letters more: that so many are whole units
        const int size = std::max(hi - lo, endstate::kSeen), first = std::max(0, (lo + hi - size) / 2), last = std::min(B.size(), first + size);
        // Where b shows such a unit and a does not, the end of the unit between them is that of b's units and not that of a: as many reads as go across would come
        // from b, pass the stretch and say something else than a. So few of them did. Where both show one nothing can be said.
        const auto fewer = [&](int other) {
            const auto atMost = [&](int from) { double sum = 0; for (int i = 0; i <= other; ++i) sum += std::exp(std::lgamma(from + i + 1.0) - std::lgamma(from + 1.0) - std::lgamma(i + 1.0) - (from + i + 1) * std::log(2.0)); return sum; };
            return atMost(found.across) / atMost(0);
        };
        for (int u = 1; u <= reach; ++u) {
            double odds[2];                                   // that a shows it, that b does
            for (const int by : {-u, u}) {
                int seen = 0, changed = 0;
                for (int i = std::max(first, -by); i < std::min(last, B.size() - by); ++i) {
                    const char x = B.text[static_cast<size_t>(i)], y = B.text[static_cast<size_t>(i + by)];
                    if (x == 'N' || y == 'N') continue;
                    ++seen;
                    changed += x != y;
                }
                odds[by > 0] = std::pow(4.0, std::min(500.0, sameText(seen, changed))) / (2 * reach);
            }
            const double best = std::max(odds[0], odds[1]);
            if (best <= 1) continue;                          // over so many distances such chances add up to nothing but noise
            double share = best / (1 + best) * (odds[0] > 1 && odds[1] > 1 ? 1 : fewer(odds[1] > 1 ? found.leaveB : found.leaveA));
            for (int d = u; d <= reach; d += u, share /= 2) row[static_cast<size_t>(d)] = std::max(row[static_cast<size_t>(d)], share);      // each unit more is as likely as not
        }
        for (int d = 1; d <= reach; ++d) if (row[static_cast<size_t>(d)] > 0) found.turn += row[static_cast<size_t>(d)] * unitMore(d);
        return found;
    }

    // ---- the letters ----
    void letters(const Bench& B, const vector<Laid>& reads, double foreign, Proof& p) const {
        const int n = B.to - B.from;
        p.text.assign(static_cast<size_t>(n), 'N');
        if (!n) return;
        // which places does more than one molecule know?
        vector<std::set<int>> who(static_cast<size_t>(B.size()));
        for (const Laid& r : reads) for (int x = std::max(r.lo, 0); x < std::min(r.hi, B.size()); ++x) if (x >= std::min(B.from, B.startB) - 1 && x <= std::max(B.to, B.endA)) who[static_cast<size_t>(x)].insert(r.molecule);
        struct Said { int letter, quality; std::array<int, 4> best{{0, 0, 0, 0}}; };   // the letter of a molecule; for each letter that its reads say, the best quality
        vector<std::map<int, Said>> call(static_cast<size_t>(n));                 // by molecule
        std::map<int, double> alone;                                              // by molecule: that it is a foreign one here
        for (const Laid& r : reads) {
            // what others bear out of its letters behind the contig on which it stands
            double held = 0;
            const bool fromA = !r.loose && r.lo < B.endA, fromB = !r.loose && r.hi > B.startB;
            for (int x = std::max(0, r.lo); x < std::min(r.hi, B.size()); ++x) {
                const bool inA = x < B.endA, inB = x >= B.startB;
                if ((fromA && inA && !(fromB && !inB)) || (fromB && inB && !fromA)) continue;
                const bool others = (inA && !fromA) || (inB && !fromB) || (inA && inB) || (fromA && fromB && (inA || inB)) || (x < static_cast<int>(who.size()) && who[static_cast<size_t>(x)].size() > 1);
                if (others) held += r.odds(x, x + 1);
            }
            if (fromA && fromB) held = std::max(held, std::min(r.odds(r.lo, B.endA), r.odds(B.startB, r.hi)));
            const double w = foreign * std::pow(4.0, -held), f = w / (w + 1 - foreign);
            const auto a = alone.insert({r.molecule, f});
            if (!a.second) a.first->second = std::min(a.first->second, f);
            const uint8_t* raw = bases(r);
            for (int x = std::max(r.lo, B.from); x < std::min(r.hi, B.to); ++x) {
                const uint8_t y = raw[r.rev ? r.n - 1 - (x - r.x) : x - r.x];
                if (!y) continue;
                const int b = r.rev ? 3 - (y & 3) : y & 3, q = y >> 2;
                auto& c = call[static_cast<size_t>(x - B.from)];
                const auto k = c.insert({r.molecule, Said{b, q}});
                Said& t = k.first->second;
                if (!k.second) { if (t.letter != b) t.quality = 0; else t.quality = std::max(t.quality, q); }
                t.best[static_cast<size_t>(b)] = std::max(t.best[static_cast<size_t>(b)], q);
            }
        }
        for (const Laid& r : reads) if (r.turned) alone[r.molecule] = std::max(alone[r.molecule], 0.5);     // as likely folded as not
        std::set<int> bearing;
        for (int i = 0; i < n; ++i) {
            const auto& said = call[static_cast<size_t>(i)];
            double v[4] = {0, 0, 0, 0};
            for (const auto& c : said) {
                const double f = alone[c.first];
                if (fairForeign) {                                                 // two reads of a molecule that differ: each as far as its quality goes
                    for (int b = 0; b < 4; ++b) {
                        double w = 1;
                        for (int o = 0; o < 4; ++o) if (const int q = c.second.best[static_cast<size_t>(o)]) w *= o == b ? 1 - error[static_cast<size_t>(q)] : error[static_cast<size_t>(q)] / 3;
                        v[b] += std::log((1 - f) * w + f / 4);
                    }
                    continue;
                }
                if (!c.second.quality) continue;
                const double e = error[static_cast<size_t>(c.second.quality)];
                for (int b = 0; b < 4; ++b) v[b] += std::log((1 - f) * (b == c.second.letter ? 1 - e : e / 3) + f / 4);
            }
            const int best = static_cast<int>(std::max_element(v, v + 4) - v);
            double rest = 0;
            for (int b = 0; b < 4; ++b) if (b != best) rest += std::exp(v[b] - v[best]);
            if (rest / (1 + rest) > kRisk) continue;
            p.text[static_cast<size_t>(i)] = "ACGT"[best];
            if (std::count_if(said.begin(), said.end(), [&](const auto& c) { return fairForeign ? c.second.best[static_cast<size_t>(best)] > 0 : c.second.quality && c.second.letter == best; }) < 2) p.lone.push_back({i, rest / (1 + rest)});
            for (const auto& c : said) bearing.insert(c.first);
        }
        p.molecules = static_cast<int>(bearing.size());
        if (!miscount.empty()) countedOnce(B, reads, call, p);
    }

    // A long row of one letter: reads miscount it more often than they misread a letter, so its length is not as sure as its letters are. The
    // chance that all molecules that show it from before it to behind it miscount it is held against the same bar as any other letter, and beyond
    // it the letter of the row that the fewest molecules know is an open one. With a single molecule the table names the chance in any case.
    template <class Call> void countedOnce(const Bench& B, const vector<Laid>& reads, const Call& call, Proof& p) const {
        string t = B.text;
        for (size_t i = 0; i < p.text.size(); ++i) if (p.text[i] != 'N') t[static_cast<size_t>(B.from) + i] = p.text[i];
        for (int x = B.from; x < B.to;) {
            const char c = t[static_cast<size_t>(x)];
            if (code(c) > 3) { ++x; continue; }
            int from = x, to = x + 1;
            while (from > 0 && t[static_cast<size_t>(from - 1)] == c) --from;
            while (to < B.size() && t[static_cast<size_t>(to)] == c) ++to;
            x = to;
            const double once = miscounts(miscount, to - from);
            if (once <= misread) continue;
            std::set<int> all;
            for (const Laid& r : reads) if (!r.turned && r.lo < from && r.hi > to) all.insert(r.molecule);
            double wrong = allMiscount(once, all.size());
            const bool open = wrong > kRisk;
            if (!open && all.size() > 1) continue;
            int at = -1;
            size_t fewest = 0;
            for (int i = std::max(from, B.from); i < std::min(to, B.to); ++i) {
                const size_t k = call[static_cast<size_t>(i - B.from)].size();
                if (at < 0 || k <= fewest) { at = i - B.from; fewest = k; }
            }
            for (const Lone& q : p.lone) if (q.at == at) wrong = std::max(wrong, q.wrong);
            p.lone.erase(std::remove_if(p.lone.begin(), p.lone.end(), [&](const Lone& q) { return q.at == at; }), p.lone.end());
            p.lone.push_back({at, wrong, open});
        }
        ::steady::sort(p.lone.begin(), p.lone.end(), [](const Lone& a, const Lone& b) { return a.at < b.at; });
    }

    // ---- the distance ----
    // How often does this sample leave so many letters between two neighbours? From all that the solvers named, estimates with their spread.
    void learnGaps(const vector<Join>& joins, const vector<Join>& links) {
        const size_t n = joins.size() + links.size();
        vector<double> all;
        for (const auto* v : {&joins, &links}) for (const Join& j : *v) all.push_back(j.gap);
        ::steady::sort(all.begin(), all.end());
        const double apart = n ? all[n * 3 / 4] - all[n / 4] : 0, own = std::max(1.0, 0.9 * apart / 1.34 * std::pow(static_cast<double>(n) + 1, -0.2));
        gapWidth = own;
        gaps.assign(static_cast<size_t>(2 * reach + 1), 1.0 / (2 * reach + 1));          // one that says nothing: from -reach on
        for (const auto* v : {&joins, &links})
            for (const Join& j : *v) {
                const double sd = std::sqrt(own * own + (j.exact ? 0 : j.spread * j.spread));
                for (int g = -reach; g <= reach; ++g) gaps[static_cast<size_t>(g + reach)] += bell(g - j.gap, sd);
            }
    }
    static double bell(double x, double sd) { return std::exp(-0.5 * x * x / (sd * sd)) / (sd * 2.5066); }
    // `mine`: the gap of the join that is asked about. It is no witness for itself.
    double usual(int gap, int mine) const { return std::max(gaps[static_cast<size_t>(std::max(0, std::min(gap + reach, 2 * reach)))] - bell(gap - mine, gapWidth), 1.0 / (2 * reach + 1)); }
    // Pairs with a mate on either contig when `gap` letters lie between them, for every pair that begins at a place: only long ones reach across.
    double across(int gap) const {
        const int k = std::max(0, std::min(gap + 2 * kWord + reach, static_cast<int>(wide.size()) - 1));
        return wide[static_cast<size_t>(k)];
    }
    // How much likelier the lengths of these molecules are when the gap is u letters longer.
    double longer(const vector<int>& lengths, int gap, int u) const {
        double sum = 0;
        for (const int l : lengths) sum += std::log(lengthAt(l + u) / lengthAt(l) * across(gap) / across(gap + u));
        return std::exp(std::min(300.0, sum));
    }
    // log4 odds of "the same letters" when what [c, d) says is moved by `by` over what [a, b) says.
    double shifted(const Bench& B, int a, int b, int c, int d, int by) const {
        static const double match = log4(4 * (1 - kRisk)), miss = log4(4 * kRisk / 3);
        a = std::max(a, 0); c = std::max(c, 0);
        b = std::min(b, B.size()); d = std::min(d, B.size());
        double sum = 0;
        for (int i = std::max(a, c + by); i < std::min(b, d + by); ++i) {
            const char x = B.text[static_cast<size_t>(i)], y = B.text[static_cast<size_t>(i - by)];
            if (x != 'N' && y != 'N') sum += x == y ? match : miss;
            if (sum < -30) break;
        }
        return sum;
    }
    // The letters of a read, held against a text at one shift: the best stretch that lies before letter i, that ends there, that begins there,
    // that lies behind. What a read says outside its best stretch is of elsewhere, and speaks for nothing.
    struct Held {
        vector<float> before, upTo, onFrom, behind;
        explicit Held(const vector<float>& sum) {
            const size_t n = sum.size();
            before.assign(n, 0); upTo.assign(n, 0); onFrom.assign(n, 0); behind.assign(n, 0);
            for (size_t i = 1; i < n; ++i) { upTo[i] = std::max(0.f, upTo[i - 1] + sum[i] - sum[i - 1]); before[i] = std::max(before[i - 1], upTo[i]); }
            for (size_t i = n - 1; i-- > 0;) { onFrom[i] = std::max(0.f, onFrom[i + 1] + sum[i + 1] - sum[i]); behind[i] = std::max(behind[i + 1], onFrom[i]); }
        }
    };
    const uint8_t* bases(const Laid& r) const { return r.own ? r.own : s.reads.raw(r.id, r.mate); }
    // The read at every shift from -kTell to kTell.
    vector<Held> shifts(const Laid& r, const string& t) const {
        vector<Held> held;
        vector<float> odds;
        for (int e = -kTell; e <= kTell; ++e) { judge(bases(r), r.n, r.x + e, r.rev, t, odds); held.emplace_back(odds); }
        return held;
    }
    // How likely has the text a letter too many or too few because a read does? Every read is held against the text, and against the one that is
    // `e` letters longer at a place; that the read itself slipped there explains either. A place that a single read crosses hangs on that read.
    double slipped(const Bench& B, const vector<Laid>& reads, Proof& p, bool seam = false) const {
        const int lo = std::min(B.endA, B.startB), hi = std::max(B.endA, B.startB);
        if (hi <= lo && !seam) return 0;
        // open letters say what most of the reads there say
        string t = B.text;
        vector<std::array<double, 4>> said(static_cast<size_t>(hi - lo), {{0, 0, 0, 0}});
        for (const Laid& r : reads) {
            if (r.turned) continue;
            const uint8_t* raw = bases(r);
            for (int x = std::max(lo, r.lo); x < std::min(hi, r.hi); ++x) {
                const uint8_t y = raw[r.rev ? r.n - 1 - (x - r.x) : x - r.x];
                if (y) said[static_cast<size_t>(x - lo)][static_cast<size_t>(r.rev ? 3 - (y & 3) : y & 3)] += same[y >> 2];
            }
        }
        for (int x = lo; x < hi; ++x) {
            const auto& v = said[static_cast<size_t>(x - lo)];
            const size_t top = static_cast<size_t>(std::max_element(v.begin(), v.end()) - v.begin());
            if (t[static_cast<size_t>(x)] == 'N' && v[top] > 0) t[static_cast<size_t>(x)] = "ACGT"[top];
        }
        p.said = t.substr(static_cast<size_t>(B.from), static_cast<size_t>(B.to - B.from));
        const size_t n = static_cast<size_t>(hi - lo + 1), ways = static_cast<size_t>(2 * kTell + 1);     // a letter more or less before each letter of the text, and behind the last
        // Most slips are a run of one letter that is miscounted, and a long one far more often than a short one. The share of a run is that of
        // all places in it together.
        vector<double> one(n, slips[1]);
        if (!miscount.empty())
            for (size_t i = 0; i < n; ++i) {
                const size_t at = static_cast<size_t>(lo) + i;
                for (size_t x = at ? at - 1 : 0; x <= at && x < t.size(); ++x) {
                    if (code(t[x]) > 3) continue;
                    size_t from = x, to = x + 1;
                    while (from > 0 && t[from - 1] == t[x]) --from;
                    while (to < t.size() && t[to] == t[x]) ++to;
                    one[i] = std::max(one[i], miscounts(miscount, static_cast<int>(to - from)) / static_cast<double>(to - from + 1));
                }
            }
        // The shares count both ways to err together, and here each way is asked on its own.
        const double way = allReads ? 0.5 : 1;
        const double tell = log4(oneplace::kLossRatio);
        const auto slip = [&](int e, size_t i) { return log4(way * (std::abs(e) == 1 ? one[i] : slips[static_cast<size_t>(std::abs(e))])); };
        vector<vector<double>> sum(ways, vector<double>(n, 0)), there(sum);
        vector<vector<int>> clearly(ways, vector<int>(n, 0));                // reads that say so by the agreed risk each
        // Every read on its own; `seam`: every molecule, for a letter that it lost before it was read is missing in both of its mates.
        vector<vector<const Laid*>> units;
        std::map<int, size_t> unit;
        for (const Laid& r : reads) {
            if (r.turned || r.x + r.n <= lo || (seam ? r.x > hi : r.x >= hi)) continue;
            p.shown += seam && !r.own && r.lo + kTell <= lo && r.hi >= hi + kTell;
            const auto at = seam && !r.own ? unit.insert({r.molecule, units.size()}) : std::make_pair(unit.end(), true);
            if (at.second) units.emplace_back();
            units[at.second ? units.size() - 1 : at.first->second].push_back(&r);
        }
        for (const vector<const Laid*>& u : units) {
            double fits = 0;
            for (vector<double>& v : there) std::fill(v.begin(), v.end(), 0.0);
            for (const Laid* read : u) {
                const Laid& r = *read;
                const vector<Held> held = shifts(r, t);
                const Held& straight = held[static_cast<size_t>(kTell)];
                const auto in = [&](int x) { return static_cast<size_t>(std::max(0, std::min(r.n, x - r.x))); };
                const auto both = [&](const Held& l, int p, const Held& g, int q) { return std::max({l.before[in(p)], g.behind[in(q)], l.upTo[in(p)] + g.onFrom[in(q)]}); };
                // `seam`: a read speaks for another length only where it knows the letters on both sides of the place in the other text. A stretch that fits
                // letters away says nothing of this place, and one or two letters behind it fit by chance in any read of elsewhere.
                const auto on = [&](int p, int q, int e, int more, int gone) {
                    double v = std::max<double>(straight.before[in(p)], straight.behind[in(p + gone)]);
                    const auto whole = [&](double a, double b) { if (std::min(a, b) >= tell) v = std::max(v, a + b); };
                    whole(straight.upTo[in(p)], held[static_cast<size_t>(kTell - e)].onFrom[in(p + more)]);
                    whole(held[static_cast<size_t>(kTell + e)].upTo[in(q)], straight.onFrom[in(p + gone)]);
                    return v;
                };
                fits += straight.before.back();
                for (int e = -kTell; e <= kTell; ++e) {
                    if (!e) continue;
                    for (size_t i = 0; i < n; ++i) {
                        // The true text has e letters more before this one (e < 0: this and the next -e are too many). The read keeps the place of its first
                        // letter, or that of its last.
                        const int c = lo + static_cast<int>(i), gone = std::max(0, -e), more = std::max(0, e);
                        there[static_cast<size_t>(e + kTell)][i] += seam ? on(c, c + gone - more, e, more, gone)
                            : std::max(both(straight, c, held[static_cast<size_t>(kTell - e)], c + more), both(held[static_cast<size_t>(kTell + e)], c + gone - more, straight, c + gone));
                    }
                }
            }
            double here = fits;
            for (int e = -kTell; e <= kTell; ++e)
                if (e) for (size_t i = 0; i < n; ++i) here = std::max(here, slip(e, i) + there[static_cast<size_t>(e + kTell)][i]);
            for (int e = -kTell; e <= kTell; ++e) {
                if (!e) continue;
                const size_t k = static_cast<size_t>(e + kTell);
                for (size_t i = 0; i < n; ++i) { const double v = std::max(there[k][i], slip(e, i) + fits) - here; sum[k][i] += v; clearly[k][i] += v >= tell; }
            }
        }
        double all = 0, most = -1e300;
        for (size_t k = 0; k < ways; ++k) {
            if (k == static_cast<size_t>(kTell)) continue;
            for (size_t i = 0; i < n; ++i) {
                all += std::pow(4.0, std::min(100.0, sum[k][i]));
                if (sum[k][i] > most) { most = sum[k][i]; p.length = {static_cast<int>(k) - kTell, lo + static_cast<int>(i) - B.from, clearly[k][i], std::pow(4.0, std::min(100.0, most))}; }
            }
        }
        return all;
    }

    void distance(const Bench& B, const vector<Laid>& reads, const vector<Molecule>& molecules, vector<Leave>& left, double foreign, Proof& p) const {
        const int gap = B.startB - B.endA, told = ownGap ? B.gap : gap;       // what the law of the distances is asked for
        if (told != gap) fired::add(fired::LayerLawGap, 1, "contigs=" + std::to_string(B.stands[0].size) + "," + std::to_string(B.stands[1].size) + " distance_before=" + std::to_string(gap) + " distance=" + std::to_string(told));
        // The chain: 0 = contig a, 1 = contig b, then the short pieces between them and the reads that show more than one of them does.
        struct Node { int lo, hi; const Laid* r; };
        vector<Node> node{{0, B.endA, nullptr}, {B.startB, B.size(), nullptr}};
        for (size_t i = 2; i < B.stands.size(); ++i) node.push_back({std::max(B.stands[i].at, B.from), std::min(B.stands[i].at + B.stands[i].size, B.to), nullptr});
        for (const Laid& r : reads) {
            if (r.turned || r.hi - r.lo < kTell) continue;
            if ((r.lo >= 0 && r.hi <= B.endA) || r.lo >= B.startB) continue;
            node.push_back({r.lo, r.hi, &r});
        }
        auto tie = [&](const Node& x, const Node& y) {
            const int a = std::max(std::max(x.lo, y.lo), 0), b = std::min(std::min(x.hi, y.hi), B.size());
            if (b <= a) return 0.0;
            const double all = B.letters(a, b);
            return (x.r ? x.r->odds(a, b) : all) + (y.r ? y.r->odds(a, b) : all) - all;
        };
        const size_t n = node.size();
        vector<double> best(n, 0);
        vector<int> from(n, -1);
        vector<char> in(n, 0);
        vector<size_t> order;
        best[0] = 1e300;
        for (size_t round = 0; round < n; ++round) {                         // the tree of the strongest ties
            size_t k = n;
            for (size_t i = 0; i < n; ++i) if (!in[i] && best[i] > 0 && (k == n || best[i] > best[k])) k = i;
            if (k == n) break;
            in[k] = 1;
            order.push_back(k);
            for (size_t i = 0; i < n; ++i) {
                if (in[i]) continue;
                const double t = tie(node[k], node[i]);
                if (t > best[i]) { best[i] = t; from[i] = static_cast<int>(k); }
            }
        }
        if (!in[1]) return;                                                  // nothing leads across
        double worst = 0;
        p.weakest = 1e300;
        double sum = 0;
        vector<vector<Run>> repeats(static_cast<size_t>(reach) + 1);         // what the record repeats, by the distance
        for (int u = 1; u <= reach && u < B.size(); ++u) runs(B.text, u, [&](const Run& r) { if (r.score > kTell) repeats[static_cast<size_t>(u)].push_back(r); });
        const vector<Border> ends = borders(left);
        vector<double> row(static_cast<size_t>(2 * reach) + 1, 0);           // by the other distance: that a row of repeats goes on
        for (int k = 1; k > 0; k = from[static_cast<size_t>(k)]) {            // every tie on the way: what if its word stands twice?
            const double w = best[static_cast<size_t>(k)];
            const Node &x = node[static_cast<size_t>(from[static_cast<size_t>(k)])], &y = node[static_cast<size_t>(k)];
            vector<char> behind(n, 0);                                       // on b's side of this tie
            behind[static_cast<size_t>(k)] = 1;
            for (const size_t i : order) if (from[i] >= 0 && behind[static_cast<size_t>(from[i])] && i != static_cast<size_t>(k)) behind[i] = 1;
            std::map<const Laid*, bool> side;
            for (size_t i = 2; i < n; ++i) if (node[i].r && in[i]) side[node[i].r] = behind[i] != 0;
            vector<int> lengths;
            for (const Molecule& m : molecules) {
                if (m.read[0] < 0 || m.read[1] < 0) continue;
                const Laid &f = reads[static_cast<size_t>(m.read[0])], &g = reads[static_cast<size_t>(m.read[1])];
                auto where = [&](const Laid& r) {                             // 0 = a's side, 1 = b's, -1 = both or unknown
                    const auto i = side.find(&r);
                    if (i != side.end()) return i->second ? 1 : 0;
                    const bool a = r.hi <= B.endA, b = r.lo >= B.startB;
                    return a && !b ? 0 : b && !a ? 1 : -1;
                };
                if (where(f) == 0 && where(g) == 1) lengths.push_back(g.x + g.n - f.x);
            }
            if (w < p.weakest) { p.weakest = w; p.pairs = static_cast<int>(lengths.size()); }
            const int lo = std::max(std::max(x.lo, y.lo), 0), hi = std::min(std::min(x.hi, y.hi), B.size());
            // The letters that both sides of this tie know: all that says how the two sides lie to each other. If they stand again one unit further
            // on, there may be a unit more than is written.
            int first = B.size(), last = 0;
            for (const size_t i : order) { if (behind[i]) first = std::min(first, node[i].lo); else last = std::max(last, node[i].hi); }
            const auto within = [&](int a, int b) { return first > a - kTell && last < b + kTell; };
            const auto other = [&](int d, double odds) { double& r = row[static_cast<size_t>(d + reach)]; r = std::max(r, odds * longer(lengths, gap, d) * usual(told + d, told) / usual(told, told)); };
            for (int u = 1; u < static_cast<int>(repeats.size()); ++u) {
                int most = 0;
                for (const Run& r : repeats[static_cast<size_t>(u)]) if (within(r.from, r.to + u)) most = std::max(most, r.score);
                if (most) other(u, longerRow(most, u));
            }
            // A read that jumps shows it: the letters between are there once more, or not at all. One can be a foreign one; it makes the other distance
            // as likely as this, and each further molecule as much likelier as foreign ones are rare. (A few letters are a matter of slipped().)
            std::map<int, std::set<uint32_t>> jumps;
            for (const Leave& l : left) {
                const int u = std::abs(l.jump);
                if (u <= kTell || u > reach) continue;
                int a = l.right == (l.jump > 0) ? l.at - u : l.at, b = a + u;
                if (l.jump > 0) {
                    for (const Run& r : repeats[static_cast<size_t>(u)]) if (r.from < b && r.to + u > a) { a = std::min(a, r.from); b = std::max(b, r.to + u); }     // a row of more than one
                    if (within(a, b)) jumps[l.jump].insert(l.id);
                } else if (a < last && b > first) jumps[l.jump].insert(l.id);
            }
            for (const auto& u : jumps) { other(u.first, std::pow(0.5 / foreign, static_cast<double>(u.second.size()) - 1)); p.jumps = std::max(p.jumps, static_cast<int>(u.second.size())); }
            // Where the letters that tie the two sides belong to a stretch that the genome has more than once, the two sides can be of two copies:
            // only a molecule that knows letters beyond the stretch, on both sides, says that these two belong together. The stretch: from where
            // reads leave to the left to where others leave to the right, seen by two molecules at one of its ends at least.
            for (const Border& e : ends) {
                if (e.right ? e.at < last - kTell : e.at > first + kTell) continue;
                bool over = false;                                           // it ends before the tie
                for (const Border& o : ends) over |= o.right != e.right && (e.right ? o.at < e.at && o.at >= last : o.at > e.at && o.at <= first);
                if (over) continue;
                for (const Leave& l : left) {
                    if (l.right == e.right || l.foreign || (l.right ? l.at < last - kTell : l.at > first + kTell)) continue;
                    const int begin = e.right ? l.at : e.at, end = e.right ? e.at : l.at;
                    vector<char> knows(molecules.size(), 0);
                    for (const Laid& r : reads) {
                        if (r.turned) continue;
                        if (r.odds(std::max(r.lo, 0), std::min(r.hi, begin)) >= log4(oneplace::kLossRatio)) knows[static_cast<size_t>(r.molecule)] |= 1;
                        if (r.odds(std::max(r.lo, end), r.hi) >= log4(oneplace::kLossRatio)) knows[static_cast<size_t>(r.molecule)] |= 2;
                    }
                    if (!std::count(knows.begin(), knows.end(), 3)) p.copy = true;
                }
            }
            for (int u = 1; u <= reach; ++u) {
                // Does the word on which the two agree stand u letters further on, or back, in what is laid out here? Then it may well stand there
                // once more, or once less.
                const double again = std::max(lo + u < B.size() ? shifted(B, 0, B.size(), lo, hi, u) : 0, hi - u > 0 ? shifted(B, 0, B.size(), lo, hi, -u) : 0);
                for (const int d : {-u, u}) {
                    // If the two belong u letters nearer or farther, they must fit there too; and that they fit here is a repeat: how
                    // often do as many letters stand twice, when as many as are seen do?
                    const double fit = shifted(B, x.lo, x.hi, y.lo, y.hi, d);
                    const double odds = std::min(1.0, repeated(w) / repeated(std::max(fit, again))) * std::pow(4.0, std::min(0.0, fit)) * longer(lengths, gap, d) * usual(told + d, told) / usual(told, told);
                    if (odds > worst) { worst = odds; p.other = d; }
                    sum += odds;
                }
            }
        }
        for (int d = -reach; d <= reach; ++d) {
            const double odds = row[static_cast<size_t>(d + reach)];
            if (odds > worst) { worst = odds; p.other = d; }
            p.row += odds;
        }
        // Reads that hang over an end. One that says something else than the join is a foreign one if the join is right, and one in two would say
        // so if it is not: that counts for every other distance. And for a place where the ends do not belong together at all: there two
        // solvers would have to be wrong at once, each with the agreed risk, and the reads that agree speak against it. Where none agrees and
        // some contradict, the two leant on the same bad read: that is one mistake, not two.
        const int agree = p.hanging - p.foreign;
        const double both = !agree && p.foreign ? kRisk : kRisk * kRisk;
        sum = std::pow(0.5 / foreign, p.foreign) * (sum + both * std::pow(0.5 / (1 - foreign), agree));
        p.slip = slipped(B, reads, p);
        sum += p.row + p.slip;                                               // neither a unit more nor a slipped letter explains what the foreign ones say
        p.wrong = sum < 1e300 ? sum / (1 + sum) : 1;                         // also when a hundred reads contradict and the number has no end
    }
};

Witnesses::Witnesses(const State& s, int threads) : impl_(new Impl(s, threads)) {}
Witnesses::~Witnesses() { delete impl_; }

vector<Proof> Witnesses::weigh(const vector<Join>& joins, const vector<Join>& links) {
    impl_->learnGaps(joins, links);
    vector<Proof> r(joins.size());
    vector<Bench> bench(joins.size());
    vector<vector<Laid>> reads(joins.size());
    vector<vector<Molecule>> molecules(joins.size());
    vector<vector<Leave>> left(joins.size());
    parallel(joins.size(), impl_->threads, [&](size_t i) {
        bench[i] = impl_->bench(joins[i]);
        impl_->lay(joins[i], bench[i], reads[i], molecules[i], left[i], r[i]);
    });
    double hanging = 0, foreign = 0;
    for (const Proof& p : r) { hanging += p.hanging; foreign += p.foreign; }
    // How often such a read says something else though all is well: at the other joins. Before anything is seen it is one in a hundred.
    vector<double> share;
    for (const Proof& p : r) share.push_back(std::min(0.5, (foreign - p.foreign + 1) / (hanging - p.hanging + oneplace::kLossRatio)));
    parallel(joins.size(), impl_->threads, [&](size_t i) {
        impl_->distance(bench[i], reads[i], molecules[i], left[i], share[i], r[i]);
        impl_->letters(bench[i], reads[i], share[i], r[i]);
    });
    return r;
}

int Witnesses::most() { return kTell; }

vector<Proof> Witnesses::crossing(const vector<Join>& joins, const vector<vector<Outside>>& outside) {
    vector<Proof> r(joins.size());
    parallel(joins.size(), impl_->threads, [&](size_t i) {
        const Bench B = impl_->bench(joins[i]);
        vector<Laid> reads;
        vector<Molecule> molecules;
        vector<Leave> left;
        impl_->lay(joins[i], B, reads, molecules, left, r[i]);
        for (const Outside& o : i < outside.size() ? outside[i] : vector<Outside>()) {
            Laid x;
            x.own = o.letters.data();
            x.n = static_cast<int>(o.letters.size());
            x.x = B.from + joins[i].trimA + o.at;
            x.rev = o.rev;
            impl_->judge(x.own, x.n, x.x, x.rev, B.text, x.sum);
            Impl::stretch(x);
            reads.push_back(std::move(x));
        }
        r[i].slip = impl_->slipped(B, reads, r[i], true);
    });
    return r;
}

double sameText(int n, int other) { return n + (std::lgamma(other + 1.0) + std::lgamma(n - other + 1.0) - std::lgamma(n + 2.0)) / std::log(4.0) - other * log4(3); }

vector<Sides> Witnesses::sides(const vector<Join>& joins) const {
    vector<Sides> r(joins.size());
    parallel(joins.size(), impl_->threads, [&](size_t i) { r[i] = impl_->sides(joins[i]); });
    return r;
}

string Witnesses::learned() const {
    const Impl& m = *impl_;
    string r = "learned words_that_stand_twice_within_a_molecule";
    for (const int k : {10, 12, 14, 17, 20, 25, 30, 40, 64}) r += say(" %d:%.2g", k, m.twice[static_cast<size_t>(k)] * m.reach);
    r += "; repeated_stretches_within_a_molecule";
    for (const int k : {10, 12, 14, 17, 20, 30, 64, 150}) r += say(" %d:%.0f", k, m.rows[std::min(m.rows.size() - 1, static_cast<size_t>(k))]);
    r += "; a_letter_too_many_or_too_few_per_letter";
    for (size_t e = 1; e < m.slips.size(); ++e) r += say(" %zu:%.2g", e, m.slips[e]);
    if (!m.miscount.empty()) {
        r += "; miscounted_runs";
        for (const int l : {3, 4, 5, 6, 7, 8, 9, 10, 11, 12}) r += say(" %d:%.2g", l, miscounts(m.miscount, l));
    }
    return r;
}

}  // namespace secondlayer
}  // namespace ts
