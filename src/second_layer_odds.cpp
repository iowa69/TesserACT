// See second_layer_odds.h.
#include "second_layer_odds.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>

#include "envflags.h"
#include "rule_count.h"
#include "second_layer_parallel.h"
#include "second_layer_runs.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {
namespace odds {

using namespace endstate;

namespace {

constexpr double kLossRatio = oneplace::kLossRatio;   // the agreed price: one wrong join for a hundred open ends

// Contig end b (end_state.h: 2 * contig + right) follows end a.
struct Bond {
    int a = -1, b = -1;
    int gap = 0;                         // letters between the two; negative: so many letters they share
    std::string text;                    // out of a, into b: the letters between, or the shared ones; N = not proven
    bool exact = false;                  // the distance is proven: a join. Else a link
    double p = 0, pGap = 0;              // probability that they are neighbours; of just this distance
    double spread = 0;                   // of the distance
};

double logAdd(double a, double b) {
    if (a < b) std::swap(a, b);
    return b < a - 40 ? a : a + std::log1p(std::exp(b - a));
}

// ---- contigs in a row ----------------------------------------------------------------------------------------------------------------------
struct Step { int contig = 0; bool turned = false; int bond = -1; };       // bond: what ties it to the step before
using Way = std::vector<Step>;

// Follows the bonds. Every contig stands in one way; a way begins at the end that comes first with its longest contig as it was written.
std::vector<Way> ways(const std::vector<string>& seqs, const std::vector<Bond>& bonds) {
    const int n = static_cast<int>(seqs.size());
    std::vector<int> at(2 * n, -1);
    for (size_t i = 0; i < bonds.size(); ++i) at[bonds[i].a] = at[bonds[i].b] = static_cast<int>(i);
    std::vector<char> done(n, 0);
    std::vector<Way> r;
    for (int c = 0; c < n; ++c) {
        if (done[c]) continue;
        int e = 2 * c;                                          // walk out of the left end as far as it goes
        while (at[e] >= 0) {
            const Bond& b = bonds[at[e]];
            e = (b.a == e ? b.b : b.a) ^ 1;
            if (e == 2 * c) break;                              // a ring: add() lets none in
        }
        Way w;
        for (int bond = -1;;) {                                 // and back from there
            w.push_back({e >> 1, (e & 1) != 0, bond});
            done[e >> 1] = 1;
            const int far = e ^ 1;
            bond = at[far];
            if (bond < 0) break;
            e = bonds[bond].a == far ? bonds[bond].b : bonds[bond].a;
            if (done[e >> 1]) break;
        }
        size_t longest = 0;
        for (size_t i = 1; i < w.size(); ++i) if (seqs[w[i].contig].size() > seqs[w[longest].contig].size()) longest = i;
        if (w[longest].turned) {
            Way t;
            for (size_t i = w.size(); i-- > 0;) t.push_back({w[i].contig, !w[i].turned, i + 1 < w.size() ? w[i + 1].bond : -1});
            w.swap(t);
        }
        r.push_back(std::move(w));
    }
    return r;
}
string spell(const Way& w, const std::vector<string>& seqs, const std::vector<Bond>& bonds, std::vector<int>* at) {
    string r;
    for (size_t i = 0; i < w.size(); ++i) {
        const string own = w[i].turned ? rc(seqs[w[i].contig]) : seqs[w[i].contig];
        size_t from = 0;
        if (i) {
            const Bond& b = bonds[w[i].bond];
            const string text = b.b >> 1 == w[i].contig && ((b.b & 1) != 0) == w[i].turned ? b.text : rc(b.text);
            from = std::min<size_t>(own.size(), b.gap < 0 ? static_cast<size_t>(-b.gap) : 0);
            r.resize(r.size() - std::min(r.size(), from));      // letters that both contigs hold are written once
            r += b.gap < 0 && text.size() > from ? text.substr(0, from) : text;
        }
        if (at) at->push_back(static_cast<int>(r.size()) - static_cast<int>(from));
        r.append(own, from, string::npos);
    }
    return r;
}

// ---- how surprising is a text? -------------------------------------------------------------------------------------------------------
// The probability of the next letter after the letters before it: words of this genome (its contigs, both strands) of up to kOrder letters,
// each length drawn towards the next shorter one; and beside it, for every period, "the text repeats itself". A shared stretch is worth as
// much as it is surprising: ten letters of a common word say less than ten rare ones, and a second unit of a tandem repeat says nothing.
class Language {
public:
    static constexpr int kOrder = 11;
    void learn(const State& s) {
        for (int k = 0; k <= kOrder; ++k) count_[k].assign(size_t(1) << 2 * (k + 1), 0);
        for (const Contig& c : s.contigs) {
            uint32_t f = 0, r = 0;
            int good = 0;
            for (const char x : c.seq) {
                const int b = code(x);
                if (b > 3) { good = 0; continue; }
                f = f << 2 | static_cast<uint32_t>(b);
                r = r >> 2 | static_cast<uint32_t>(3 - b) << 2 * kOrder;
                if (++good <= kOrder) continue;
                ++count_[kOrder][f & (count_[kOrder].size() - 1)];
                ++count_[kOrder][r & (count_[kOrder].size() - 1)];
            }
        }
        // a shorter word is the sum of the longer ones that end with it
        for (int k = kOrder; k > 0; --k)
            for (size_t w = 0; w < count_[k].size(); ++w) count_[k - 1][w & (count_[k - 1].size() - 1)] += count_[k][w];
        // The weight of the shorter word: the one that foretells the genome best when each place is left out of its own count.
        double best = -1e300;
        for (const double c : {0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0}) {
            double sum = 0;
            for (size_t w = 0; w < count_[kOrder].size(); w += 97)
                if (count_[kOrder][w]) sum += count_[kOrder][w] * std::log(at(static_cast<uint32_t>(w), kOrder, c, 1));
            if (sum > best) { best = sum; weight_ = c; }
        }
        for (int k = 0; k <= kOrder; ++k) {
            log_[k].resize(count_[k].size());
            for (size_t w = 0; w < log_[k].size(); ++w) {
                const double shorter = k ? std::exp(log_[k - 1][w & (log_[k - 1].size() - 1)]) : 0.25;
                const size_t row = w & ~size_t(3);
                double all = 0;
                for (int z = 0; z < 4; ++z) all += count_[k][row + z];
                log_[k][w] = static_cast<float>(std::log((count_[k][w] + weight_ * shorter) / (all + weight_)));
            }
        }
        for (auto& c : count_) std::vector<uint32_t>().swap(c);
        // how often a text begins to repeat itself: places whose last twelve letters are those one period before
        size_t seen = 0, tandem = 0;
        for (const Contig& c : s.contigs)
            for (size_t i = 64 + 12; i < c.seq.size(); i += 101) {
                ++seen;
                for (int u = 1; u <= kPeriods; ++u) if (c.seq.compare(i - 12, 12, c.seq, i - 12 - u, 12) == 0) { ++tandem; break; }
            }
        tandem_ = std::log((tandem + 1.0) / (seen + 1.0) / kPeriods);
    }
    double weight() const { return weight_; }
    double tandem() const { return std::exp(tandem_) * kPeriods; }

    static constexpr int kPeriods = 60;
    // Walks along a text: probabilities of the four letters at the next place, then the letter that stands there.
    class Reader {
    public:
        explicit Reader(const Language& l) : l_(l) { run_.fill(0); odds_.fill(0); }
        void next(double* p) const {
            const int k = std::min<int>(kOrder, static_cast<int>(text_.size()));
            for (int z = 0; z < 4; ++z) p[z] = std::exp(l_.log_[k][(word_ << 2 | z) & (l_.log_[k].size() - 1)]);
            double all = 1;
            double extra[4] = {0, 0, 0, 0};
            const int n = static_cast<int>(text_.size());
            for (int u = 1; u <= kPeriods && u <= n; ++u) {
                const double w = std::exp(l_.tandem_ + odds_[u]), go = (run_[u] + 1.0) / (run_[u] + 2.0);
                for (int z = 0; z < 4; ++z) extra[z] += w * (z == text_[n - u] ? go : (1 - go) / 3);
                all += w;
            }
            for (int z = 0; z < 4; ++z) p[z] = (p[z] + extra[z]) / all;
        }
        void take(int b) {   // b > 3: unknown, everything begins anew
            if (b > 3) { text_.clear(); word_ = 0; run_.fill(0); odds_.fill(0); return; }
            const int n = static_cast<int>(text_.size()), k = std::min(kOrder, n);
            const double plain = l_.log_[k][(word_ << 2 | static_cast<uint32_t>(b)) & (l_.log_[k].size() - 1)];
            for (int u = 1; u <= kPeriods && u <= n; ++u) {
                if (text_[n - u] == b) { odds_[u] += std::log((run_[u] + 1.0) / (run_[u] + 2.0)) - plain; ++run_[u]; }
                else { odds_[u] = 0; run_[u] = 0; }
            }
            text_.push_back(static_cast<uint8_t>(b));
            word_ = word_ << 2 | static_cast<uint32_t>(b);
        }
    private:
        const Language& l_;
        std::vector<uint8_t> text_;
        uint32_t word_ = 0;
        std::array<int, kPeriods + 1> run_;
        std::array<double, kPeriods + 1> odds_;
    };

private:
    double at(uint32_t w, int k, double c, int out) const {
        const size_t row = (w & (count_[k].size() - 1)) & ~size_t(3);
        double all = 0;
        for (int z = 0; z < 4; ++z) all += count_[k][row + z];
        const double shorter = k ? at(w, k - 1, c, out) : 0.25;
        return (std::max(0.0, static_cast<double>(count_[k][w & (count_[k].size() - 1)]) - out) + c * shorter) / (std::max(0.0, all - out) + c);
    }
    std::array<std::vector<uint32_t>, kOrder + 1> count_;
    std::array<std::vector<float>, kOrder + 1> log_;
    double weight_ = 1, tandem_ = 0;
};

// ---- what the library says --------------------------------------------------------------------------------------------------------------
struct Law {
    std::vector<double> length;          // log density of the length of a molecule
    int reach = 0;
    double strays = 0;                   // share of molecules whose mates do not belong together
    std::array<std::array<float, 2>, 64> letter;   // by quality: log probability of a read letter that is right; of one certain wrong letter
    double places = 0;                   // where a stray mate can fall: both strands of the genome
    std::vector<double> miscount;        // by length: how often a read shows a run of one letter longer or shorter than it is
    double miscounts(int run) const { return secondlayer::miscounts(miscount, run); }
    void learnRuns(const State& s) { miscount = miscountedRuns(s); }
    double at(int l) const { return l < 0 || l >= static_cast<int>(length.size()) ? length.empty() ? 0 : -1e9 : length[l]; }
    void learn(const State& s) {
        const auto& h = s.lib.insert;
        reach = s.lib.reach;
        const int n = std::min<int>(static_cast<int>(h.size()), 2 * reach + 50);
        double all = 0, mean = 0, square = 0;
        for (int i = 0; i < n; ++i) { all += h[i]; mean += h[i] * i; square += h[i] * i * i; }
        mean /= std::max(1.0, all);
        const double sd = std::sqrt(std::max(1.0, square / std::max(1.0, all) - mean * mean));
        const double width = std::max(1.0, 1.06 * sd * std::pow(std::max(1.0, all), -0.2));   // Silverman's rule
        const int w = static_cast<int>(3 * width);
        std::vector<double> f(n, 0.0);
        std::vector<double> k(2 * w + 1);
        double ks = 0;
        for (int i = -w; i <= w; ++i) ks += k[i + w] = std::exp(-0.5 * i * i / (width * width));
        for (int i = 0; i < n; ++i)
            if (h[i] > 0) for (int j = std::max(0, i - w); j <= std::min(n - 1, i + w); ++j) f[j] += h[i] * k[j - i + w] / ks;
        length.resize(n);
        for (int i = 0; i < n; ++i) length[i] = std::log((f[i] + 1.0 / n) / (all + 1.0));     // one molecule more, of any length
        strays = s.lib.strayMate + 1.0 / (all + 1.0);
        double seen = 0, wrong = 0;
        for (int q = 0; q < 64; ++q) { seen += static_cast<double>(s.lib.seenQ[q]); wrong += static_cast<double>(s.lib.wrongQ[q]); }
        const double usual = (wrong + 1) / (seen + 100);
        for (int q = 0; q < 64; ++q) {
            double e = (static_cast<double>(s.lib.wrongQ[q]) + 100 * usual) / (static_cast<double>(s.lib.seenQ[q]) + 100);
            e = std::min(0.75, std::max(1e-5, e));
            letter[q] = {static_cast<float>(std::log(1 - e)), static_cast<float>(std::log(e / 3))};
        }
        for (const Contig& c : s.contigs) places += 2.0 * static_cast<double>(c.seq.size());
    }
};

// ---- clusters: letters that lie fast to each other ---------------------------------------------------------------------------------------
struct Column {                          // what is known of one letter
    float l[4] = {0, 0, 0, 0};           // log likelihood of the four letters, the best at 0
    float p[4] = {1, 1, 1, 1};           // the same, not as logarithm
    bool blank() const { return p[0] + p[1] + p[2] + p[3] > 3.999f; }
    void level() {
        const float top = std::max(std::max(l[0], l[1]), std::max(l[2], l[3]));
        for (int z = 0; z < 4; ++z) { l[z] -= top; p[z] = std::exp(l[z]); }
    }
};
struct Cluster {
    int lo = 0;                          // place of the first column on the axis of the cluster
    std::vector<Column> c;
    int hi() const { return lo + static_cast<int>(c.size()); }
    bool empty() const { return c.empty(); }
    Column& at(int x) { return c[x - lo]; }
    const Column& at(int x) const { return c[x - lo]; }
    void widen(int a, int b) {
        const Column none;
        if (c.empty()) { lo = a; c.assign(b - a, none); return; }
        if (a < lo) { c.insert(c.begin(), lo - a, none); lo = a; }
        if (b > hi()) c.resize(b - lo, none);
    }
    void add(const Cluster& o, int shift) {
        widen(o.lo + shift, o.hi() + shift);
        for (int x = o.lo; x < o.hi(); ++x) {
            Column& k = at(x + shift);
            for (int z = 0; z < 4; ++z) k.l[z] += o.at(x).l[z];
            k.level();
        }
    }
};
int bestOf(const Column& c, double* margin = nullptr) {
    int b = 0;
    for (int z = 1; z < 4; ++z) if (c.l[z] > c.l[b]) b = z;
    if (margin) { double second = -1e300; for (int z = 0; z < 4; ++z) if (z != b) second = std::max(second, static_cast<double>(c.l[z])); *margin = c.l[b] - second; }
    return b;
}

// The same letters read from the other side: x becomes -1 - x on the other strand.
Cluster flip(const Cluster& a) {
    Cluster r;
    r.lo = -a.hi();
    r.c.resize(a.c.size());
    for (size_t i = 0; i < a.c.size(); ++i)
        for (int z = 0; z < 4; ++z) { Column& k = r.c[a.c.size() - 1 - i]; k.l[3 - z] = a.c[i].l[z]; k.p[3 - z] = a.c[i].p[z]; }
    return r;
}
Cluster fromRead(const uint8_t* raw, int n, bool turn, const Law& law) {   // in the direction of the axis, its first column at 0
    Cluster r;
    r.c.resize(n);
    for (int i = 0; i < n; ++i) {
        const int j = turn ? n - 1 - i : i;
        const uint8_t y = raw[j];
        const std::array<float, 2>& p = law.letter[y >> 2];
        Column& k = r.c[i];
        for (int z = 0; z < 4; ++z) k.l[z] = y ? p[1] : 0;
        if (y) k.l[turn ? 3 - (y & 3) : y & 3] = p[0];
        k.level();
    }
    return r;
}

// log of P(letters | the two lie on each other like this) / P(letters | they have nothing to do with each other): b's place 0 on a's place d.
// `shared`: columns that both know. Gives up (returns `least`) when it cannot reach `least` any more.
double overlap(const Cluster& a, const Cluster& b, int d, const Language& language, double least, int* shared = nullptr) {
    const int lo = std::max(a.lo, b.lo + d), hi = std::min(a.hi(), b.hi() + d);
    if (shared) *shared = 0;
    if (hi <= lo) return 0;
    double sum = 0;
    int both = 0;
    // first every letter for two bits: cheap, and nearly always enough to say no
    for (int x = lo; x < hi; ++x) {
        const Column &p = a.at(x), &q = b.at(x - d);
        double j = 0, i = 0, k = 0;
        if (p.blank() || q.blank()) continue;
        for (int z = 0; z < 4; ++z) { const double u = p.p[z], v = q.p[z]; j += u * v; i += u; k += v; }
        ++both;
        sum += std::log(std::max(j * 4, 1e-30) / (i * k));
        if (sum + 1.4 * (hi - 1 - x) < least) return least;
    }
    if (shared) *shared = both;
    if (sum <= least) return least;
    // then by the language of this genome, along the letters that the two agree on
    sum = 0;
    Language::Reader r(language);
    for (int x = lo; x < hi; ++x) {
        const Column &p = a.at(x), &q = b.at(x - d);
        double w[4], j = 0, i = 0, k = 0, top = -1;
        int best = 4;
        r.next(w);
        for (int z = 0; z < 4; ++z) {
            const double u = p.p[z], v = q.p[z];
            j += w[z] * u * v;
            i += w[z] * u;
            k += w[z] * v;
            if (u * v > top) { top = u * v; best = z; }
        }
        sum += std::log(std::max(j, 1e-30) / (i * k));
        r.take(best);
    }
    return std::max(sum, least);
}

// The same for two copies of one text that have grown apart: log of P(letters | copies, at any age) / P(letters | nothing to do with each other).
double copies(const Cluster& a, const Cluster& b, int d) {
    static constexpr double kApart[5] = {0.01, 0.03, 0.06, 0.12, 0.2};
    const int lo = std::max(a.lo, b.lo + d), hi = std::min(a.hi(), b.hi() + d);
    double sum[5] = {0, 0, 0, 0, 0};
    for (int x = lo; x < hi; ++x) {
        const Column &p = a.at(x), &q = b.at(x - d);
        if (p.blank() || q.blank()) continue;
        double j = 0, i = 0, k = 0;
        for (int z = 0; z < 4; ++z) { j += p.p[z] * q.p[z]; i += p.p[z]; k += q.p[z]; }
        for (int e = 0; e < 5; ++e) sum[e] += std::log((1 - kApart[e]) * 4 * j / (i * k) + kApart[e]);   // the other letter: as good as any
    }
    double all = -1e300;
    for (const double x : sum) all = logAdd(all, x - std::log(5.0));
    return all;
}

// ---- chains of contigs, and what the molecules say about their ends -----------------------------------------------------------------------
// At first every contig is a chain of its own. END 2 * chain = its left end, 2 * chain + 1 = its right end. The axis of an end points out
// of it: the last letter of the chain stands at -1, the first unknown one at 0.
struct Chain {
    Way pieces;
    std::vector<int> at;                 // chain place of the first letter of every piece
    string seq;                          // N where nothing is known
    bool closed = false;
};
struct Stand {                           // where one mate stands on a chain, in the direction of the chain
    int chain = -1, at = 0;              // chain place of the read's leftmost letter (it may hang over)
    bool forward = true;
    int from = 0, to = 0;                // the part of the read that fits, counted from its leftmost letter
    int diffs = 0, score = 0;
    bool sure = true;                    // no other place explains this part of the read as well
    bool twin = false;                   // ... but another one nearly does
    double foreign = -1e9;               // log: a copy of this place that the contigs do not hold, against this place
    double other = 0;                    // probability that it belongs to another place of the contigs
};
struct Over { uint32_t id; int mate; int x; Cluster text; bool fits; };        // a read that stands fast on the end and hangs over it; x: its first letter
struct Loose { uint32_t id; int mate; int five; int length; Cluster text; };   // a read with no place of its own whose mate stands before the end, pointing out; five: the mate's first letter
struct Tie { uint32_t id; int five, other, otherFive; double foreign, otherForeign; double moved; };     // a molecule with one mate here and one before another end (axis of that end)
struct Pool {
    std::vector<Over> over;
    std::vector<Loose> loose;
    std::vector<Tie> ties;
    double copied = 0;                   // probability that the place has a copy that the contigs do not hold
    double foreign = 0;                  // if so: share of the reads near this end that belong to the copy
    int reads = 0, twins = 0;            // that many were asked; that many have another place that is as good or nearly so
    std::vector<double> odds;            // one by one: log of "foreign" against "from here"
    int away = 0;                        // molecules that point out of here and whose other mate stands where it cannot belong to a near neighbour
    int out = 0;                         // molecules that point out of this end, no matter where their mates are
};

class Site {                             // the evidence, seen through the chains as they are now
public:
    Site(const State& s, const Law& law, const std::vector<Bond>& bonds) : s_(s), law_(law), where_(s.contigs.size(), {-1, 0}) {
        std::vector<string> seqs;
        std::vector<char> closed;
        for (const Contig& c : s.contigs) { seqs.push_back(c.seq); closed.push_back(c.closed); }
        for (const Way& w : ways(seqs, bonds)) {
            Chain k;
            k.seq = spell(w, seqs, bonds, &k.at);
            k.pieces = w;
            k.closed = w.size() == 1 && closed[w[0].contig];
            for (size_t i = 0; i < w.size(); ++i) where_[w[i].contig] = {static_cast<int>(chains.size()), static_cast<int>(i)};
            chains.push_back(std::move(k));
        }
    }
    std::vector<Chain> chains;
    int length(int e) const { return static_cast<int>(chains[e >> 1].seq.size()); }
    // axis place of a chain place
    int axis(int e, int p) const { return (e & 1) ? p - length(e) : -1 - p; }
    // the contig end that stands at the end of the chain
    int contigEnd(int e) const {
        const Chain& k = chains[e >> 1];
        const Step& p = (e & 1) ? k.pieces.back() : k.pieces.front();
        return 2 * p.contig + (((e & 1) != 0) != p.turned);
    }
    bool dead(int e) const {             // the graph of the first layer has no way on behind this end
        const State::Exit x = s_.exit(contigEnd(e));
        return x.seg < 0 || s_.out[x.seg].empty();
    }

    // A copy differs from its contig in some share of the letters, evenly; a misread letter has the quality to show for it.
    double foreign(const Fragment& f, int mate, const Hit& h) const {
        const uint8_t* raw = s_.reads.raw(f.id, mate);
        if (!raw) return -1e9;
        static constexpr double kApart[4] = {0.003, 0.01, 0.03, 0.1};
        double here = 0, there[4] = {0, 0, 0, 0};
        const int n = s_.reads.length(f.id, mate);
        const string& q = s_.contigs[h.target].seq;
        for (int i = h.from; i < h.to; ++i) {
            const int j = h.rev ? n - 1 - i : i;
            const uint8_t y = raw[j];
            const int g = code(q[h.pos + i]);
            if (!y || g > 3) continue;
            const bool same = (h.rev ? 3 - (y & 3) : y & 3) == g;
            const std::array<float, 2>& p = law_.letter[y >> 2];
            const double right = std::exp(p[0]), wrong = std::exp(p[1]);
            here += p[same ? 0 : 1];
            for (int k = 0; k < 4; ++k) there[k] += std::log(same ? (1 - kApart[k]) * right + kApart[k] * wrong : kApart[k] / 3 * right + (1 - kApart[k] / 3) * wrong);
        }
        double all = -1e300;
        for (const double x : there) all = logAdd(all, x - std::log(4.0));
        return all - here;
    }

    // log probability of the letters [a, b) of the read (as sequenced) at that place
    double letters(const Fragment& f, int mate, const Hit& h, int a, int b) const {
        const uint8_t* raw = s_.reads.raw(f.id, mate);
        const int n = s_.reads.length(f.id, mate);
        const string& q = s_.contigs[h.target].seq;
        double sum = 0;
        for (int i = a; raw && i < b; ++i) {
            const uint8_t y = raw[i];
            const int x = h.pos + (h.rev ? n - 1 - i : i);
            if (!y || x < 0 || x >= static_cast<int>(q.size())) continue;
            const int g = code(q[x]);
            if (g <= 3) sum += law_.letter[y >> 2][(h.rev ? 3 - (y & 3) : y & 3) == g ? 0 : 1];
        }
        return sum;
    }

    std::vector<Stand> stands(const Fragment& f, int mate) const {
        std::vector<Stand> r;
        const Hit* h = s_.hit(f, mate);
        const int k = s_.onContigs(f, mate), n = s_.reads.length(f.id, mate);
        for (int i = 0; i < k; ++i) {
            const std::pair<int, int> w = where_[h[i].target];
            if (w.first < 0) continue;
            const Step& p = chains[w.first].pieces[w.second];
            const int start = chains[w.first].at[w.second];
            const int len = static_cast<int>(s_.contigs[h[i].target].seq.size());
            Stand t;
            t.chain = w.first;
            t.at = start + (p.turned ? len - h[i].pos - n : h[i].pos);
            t.forward = (h[i].rev != 0) == p.turned;
            t.from = p.turned ? n - h[i].to : h[i].from;
            t.to = p.turned ? n - h[i].from : h[i].to;
            t.diffs = h[i].diffs;
            t.score = score(h[i]);
            t.foreign = foreign(f, mate, h[i]);
            // other places of the same part of the read
            const int a = h[i].rev ? n - h[i].to : h[i].from, b = h[i].rev ? n - h[i].from : h[i].to;
            for (int j = 0; j < k; ++j) {
                if (j == i) continue;
                const int u = h[j].rev ? n - h[j].to : h[j].from, v = h[j].rev ? n - h[j].from : h[j].to;
                if (2 * (std::min(b, v) - std::max(a, u)) < std::min(b - a, v - u)) continue;
                if (score(h[j]) >= t.score - kAsGood) t.sure = false;
                else t.twin = true;
                const double w = std::exp(std::min(300.0, letters(f, mate, h[j], std::max(a, u), std::min(b, v)) - letters(f, mate, h[i], std::max(a, u), std::min(b, v))));
                t.other = 1 - (1 - t.other) / (1 + w);
            }
            r.push_back(t);
        }
        // a read may show the same place through two pieces that overlap in the chain
        std::vector<Stand> once;
        for (const Stand& t : r) {
            bool have = false;
            for (Stand& o : once) if (o.chain == t.chain && o.at == t.at && o.forward == t.forward) { have = true; o.from = std::min(o.from, t.from); o.to = std::max(o.to, t.to); }
            if (!have) once.push_back(t);
        }
        return once;
    }

    Pool pool(int e) const {
        Pool P;
        const int k = e >> 1;
        std::set<uint32_t> near;
        const Chain& K = chains[k];
        for (size_t i = 0; i < K.pieces.size(); ++i) {
            const Step& p = K.pieces[i];
            const int len = static_cast<int>(s_.contigs[p.contig].seq.size());
            const int last = (e & 1) ? K.at[i] + len - 1 : K.at[i];          // its letter next to the end
            if (axis(e, last) < -law_.reach) continue;
            for (const uint32_t f : s_.atEnd[2 * p.contig + (((e & 1) != 0) != p.turned)]) near.insert(f);
        }
        for (const uint32_t i : near) {
            const Fragment& f = s_.fragments[i];
            if (f.copy) continue;
            const std::vector<Stand> t[2] = {stands(f, 0), stands(f, 1)};
            for (int m = 0; m < 2; ++m) {
                const int n = s_.reads.length(f.id, m), no = s_.reads.length(f.id, 1 - m);
                const uint8_t *raw = s_.reads.raw(f.id, m), *other = s_.reads.raw(f.id, 1 - m);
                if (!raw) continue;
                for (const Stand& h : t[m]) {
                    if (h.chain != k) continue;
                    const int x = (e & 1) ? axis(e, h.at) : axis(e, h.at + n - 1);     // leftmost letter on the axis
                    const bool out = h.forward == ((e & 1) != 0);
                    const int from = (e & 1) ? h.from : n - h.to, to = (e & 1) ? h.to : n - h.from;
                    if (x + n <= -law_.reach) continue;
                    ++P.reads;
                    P.twins += !h.sure || h.twin;
                    if (h.sure) P.odds.push_back(h.foreign);
                    // does the mate hold it here when its own letters do not?
                    bool held = h.sure;
                    if (!held)
                        for (const Stand& o : t[1 - m])
                            if (o.chain == k && o.sure && o.forward != h.forward) {
                                const int xo = (e & 1) ? axis(e, o.at) : axis(e, o.at + no - 1), l = out ? xo + no - x : x + n - xo;
                                held |= l > 0 && l <= law_.reach;
                            }
                    if (held && x + n > 0 && x + from < 0) {
                        Over v;
                        v.id = f.id;
                        v.mate = m;
                        v.x = x;
                        v.text = fromRead(raw, n, !out, law_);
                        v.fits = x + to >= 0;                                          // its letters fit up to the end, and then it goes on
                        if (!v.fits && gapMates_ && upToEnd(K.seq, e, v.text, x, to)) { v.fits = true; fired::add(fired::LayerGapMates); }
                        P.over.push_back(std::move(v));
                    }
                    if (!out || !h.sure || x >= 0 || from > 5) continue;
                    ++P.out;
                    // where is its mate?
                    bool placed = false, inside = false;
                    for (const Stand& o : t[1 - m]) {
                        if (o.chain == k) {
                            const int xo = (e & 1) ? axis(e, o.at) : axis(e, o.at + no - 1);
                            if (o.forward != h.forward && xo + no > x && xo + no - x <= law_.reach) inside = true;
                        }
                        if (o.sure && (o.to - o.from) * 2 > no) placed = true;
                    }
                    if (inside) continue;
                    if (!placed) {
                        Loose v;
                        v.id = f.id;
                        v.mate = 1 - m;
                        v.five = x;
                        v.length = no;
                        if (other && no > 0) { v.text = fromRead(other, no, true, law_); P.loose.push_back(std::move(v)); }
                        continue;
                    }
                    bool tied = false;
                    for (const Stand& o : t[1 - m]) {
                        if (!o.sure || o.chain == k || (o.to - o.from) * 2 <= no) continue;
                        const int b = 2 * o.chain + (o.forward ? 1 : 0);               // the end that it points out of, back to where we stand
                        const int xb = (b & 1) ? axis(b, o.at) : axis(b, o.at + no - 1);
                        if (-x - xb > 2 * law_.reach) continue;
                        P.ties.push_back({f.id, x, b, xb, h.foreign, o.foreign, 1 - (1 - h.other) * (1 - o.other)});
                        tied = true;
                    }
                    P.away += !tied;
                }
            }
        }
        return P;
    }

private:
    // The part of a read that fits best stops short of the end, for a poor letter stands between. Are its letters from there to the end still
    // likelier of this place than of any other?
    static bool upToEnd(const string& chain, int e, const Cluster& read, int x, int from) {
        double odds = 0;
        for (int i = from; x + i < 0; ++i) {
            const int u = x + i, b = (e & 1) ? code(chain[chain.size() + u]) : code(comp(chain[-1 - u]));
            const Column& c = read.at(i);
            if (b > 3 || c.blank()) continue;
            double all = 0;
            for (int z = 0; z < 4; ++z) all += std::exp(static_cast<double>(c.l[z]));
            odds += c.l[b] - std::log(all / 4);
        }
        return odds > 0;
    }

    const State& s_;
    const Law& law_;
    const bool gapMates_ = env::on("TESSERACT_LAYER_GAP_MATES", false);
    std::vector<std::pair<int, int>> where_;     // of every contig: chain, piece
};

// Which ends lie in a text that has a copy the contigs do not hold? The reads of the copy would have to lie here as well, and they differ
// from the contig as a copy would. The copy is as deep as any other stretch of this genome, so its share is known but for that. Elsewhere
// only the few reads differ that sequencing spoils. How many ends are such, and how many reads are spoilt, comes from the ends themselves
// (`of`: one kind of ends), by expectation-maximisation; one end more, half copied, is always added.
struct Copies { double ends = 0.5, spoilt = 0; };
constexpr int kDepths = 50;
using Depths = std::array<double, kDepths>;                     // of the genome: the depth of as long a stretch as an end is looked at, by its quantiles
double depthAt(const Contig& c, bool right, int windows) {      // near an end
    const std::vector<float>& d = c.depth[right ? 1 : 0];
    double sum = 0;
    int n = 0;
    for (int i = 0; i < windows && i < static_cast<int>(d.size()); ++i) { sum += d[i]; ++n; }
    return n ? sum / n : 0;
}
Depths depthsOf(const State& s) {
    const int windows = std::max(1, s.lib.reach / kWindow);
    std::vector<double> d;
    for (const Contig& c : s.contigs)
        for (size_t i = 0; i + windows <= c.depth[0].size(); i += windows) {
            double sum = 0;
            for (int k = 0; k < windows; ++k) sum += c.depth[0][i + k];
            d.push_back(sum / windows);
        }
    ::steady::sort(d.begin(), d.end());
    Depths r;
    r.fill(1);
    for (int k = 0; k < kDepths && !d.empty(); ++k) r[k] = d[static_cast<size_t>((k + 0.5) / kDepths * static_cast<double>(d.size()))];
    return r;
}
Copies findCopies(const State& s, const Site& site, const Depths& depths, std::vector<Pool>& pools, const std::vector<int>& of, int threads) {
    const int windows = std::max(1, s.lib.reach / kWindow);
    std::vector<double> any(of.size(), 0);                      // log of the mean over all depths of the copy of P(reads | its share), against share 0
    parallel(of.size(), threads, [&](size_t i) {
        Pool& p = pools[of[i]];
        const int f = site.contigEnd(of[i]);
        const double here = std::max(depthAt(s.contigs[f >> 1], f & 1, windows), 1e-3);
        double all = -1e300, sum = 0;
        for (const double d : depths) {
            const double share = std::min(0.99, std::max(0.01, d / (d + here)));
            double l = 0;
            for (const double o : p.odds) l += o > 30 ? std::log(share) + o : std::log(1 - share + share * std::exp(o));
            const double before = all;
            all = logAdd(all, l);
            sum = before < -1e299 ? share : sum * std::exp(before - all) + share * std::exp(l - all);
        }
        any[i] = all - std::log(static_cast<double>(kDepths));
        p.foreign = sum;
    });
    double reads = 0;
    Copies c;
    c.spoilt = 0.01;                                            // where the search begins, not where it ends
    for (const int e : of) reads += static_cast<double>(pools[e].odds.size());
    for (int round = 0; round < 100 && reads > 0; ++round) {
        double ends = 0, asked = 0, bad = 0, n = 0;
        for (size_t i = 0; i < of.size(); ++i) {
            Pool& p = pools[of[i]];
            if (p.odds.empty()) { p.copied = c.ends; continue; }
            double plain = 0, r = 0;
            for (const double o : p.odds) {
                const double w = o > 30 ? std::log(c.spoilt) + o : std::log(1 - c.spoilt + c.spoilt * std::exp(o));
                plain += w;
                r += std::exp(std::min(0.0, std::log(c.spoilt) + o - w));
            }
            const double x = std::log(c.ends) + any[i], y = std::log(1 - c.ends) + plain;
            p.copied = std::exp(x - logAdd(x, y));
            ends += p.copied;
            asked += 1;
            bad += (1 - p.copied) * r;
            n += (1 - p.copied) * static_cast<double>(p.odds.size());
        }
        c.ends = (ends + 0.5) / (asked + 1);
        c.spoilt = (bad + 0.5) / (n + 1);
    }
    return c;
}

// ---- one place: two ends, and everything that may lie between them -------------------------------------------------------------------------
constexpr double kSure = kLossRatio / (kLossRatio + 1);     // from here on a statement is worth its risk
constexpr double kDust = -30;            // likelihood ratios below this are as good as none

// Lays the letters of an end together: the contig's own, and the reads that stand on it and go on behind it.
Cluster tail(const Site& site, const State& s, const Law& law, int e, const std::vector<Over>& over, const std::set<std::pair<uint32_t, int>>* without = nullptr) {
    const string& q = site.chains[e >> 1].seq;
    const int n = std::min<int>(static_cast<int>(q.size()), 2 * s.lib.readMax);
    Cluster c;
    c.widen(-n, 0);
    const float right = static_cast<float>(std::log(1 - 1e-3)), wrong = static_cast<float>(std::log(1e-3 / 3));
    for (int x = -n; x < 0; ++x) {
        const int b = (e & 1) ? code(q[q.size() + x]) : code(comp(q[-1 - x]));
        if (b > 3) continue;
        for (int z = 0; z < 4; ++z) c.at(x).l[z] = z == b ? right : wrong;
        c.at(x).level();
    }
    (void)law;
    for (const Over& o : over) {
        if (!o.fits || (without && without->count({o.id, o.mate}))) continue;
        Cluster t = o.text;                                                    // only what lies behind the end is new
        const int cut = std::max(0, -o.x);
        if (cut >= static_cast<int>(t.c.size())) continue;
        Cluster u;
        u.lo = 0;
        u.c.assign(t.c.begin() + cut, t.c.end());
        c.add(u, o.x + cut);
    }
    return c;
}

struct Place {
    int a = -1, b = -1;
    int ties = 0, bridges = 0, looseA = 0, looseB = 0, laid = 0;   // molecules on both ends; reads that stand on both; loose ones, and how many reads found their place
    double foreign = 0;                  // probability that all ties are reads of another copy
    double fit = 0;                      // log: the shared letters (and the lengths) if the two are neighbours, against no knowledge of the letters
    double copies = 0;                   // log: the shared letters if they are two copies of one text, against the same
    double letters = 0;                  // log, of the best distance alone, without the lengths
    int shared = 0;                      // columns that both sides know there
    string text;                         // the letters of these columns
    int elsewhere = 0;                   // places of the contigs that show them too
    string between;                      // at the most likely distance: the letters of the gap, or of the overlap; N where nothing is proven
    int gap = 0;                         // most likely letters between the two ends (negative: they overlap)
    double pGap = 0;                     // probability of just this distance
    double counted = 1;                  // that no run of one letter in the gap is longer or shorter than the few reads there show it
    double middle = 0, spread = 0;       // median and half the width of the middle two thirds
    int from = 0;                        // the distances: probability of from, from + 1, ...
    std::vector<float> at;
    double beyond(int d) const {         // probability of a distance of d or more
        double sum = 0;
        for (size_t i = 0; i < at.size(); ++i) if (from + static_cast<int>(i) >= d) sum += at[i];
        return sum;
    }
    // the decision
    double weight = 0, p = 0;            // log odds of these two against false evidence; probability that they are neighbours and nothing else is
    string why;
};

// Molecules that tie clusters: length = place of the right one's cluster on the axis of the left one's + c.
struct Rope { int left, right, c; };

struct Curve {                           // over every distance: log weight
    int lo = 0;
    std::vector<double> w;
    double total = -1e300, plain = -1e300;   // plain: by the lengths alone
    int top = 0;
    double p = 0, letters = 0;
    int shared = 0;
};

class Layout {
public:
    Layout(const Law& law, const Language& language) : law_(law), language_(language) {}
    std::vector<Cluster> clusters;
    std::vector<int> owner, shift;       // of every item: its cluster, and its place 0 on the axis of the cluster
    std::vector<Rope> ropes;             // between items
    int reach() const { return law_.reach; }
    int item(Cluster c) {
        clusters.push_back(std::move(c));
        owner.push_back(static_cast<int>(clusters.size()) - 1);
        shift.push_back(0);
        return static_cast<int>(owner.size()) - 1;
    }
    // Every distance of cluster q from cluster p that the ropes allow; without a rope, every one at which they could lie in one gap.
    Curve curve(int p, int q, int least = INT_MIN) const {
        Curve r;
        std::vector<std::pair<int, int>> ends;                      // sign, constant: length = sign * d + constant
        for (const Rope& k : ropes) {
            const int l = owner[k.left], g = owner[k.right];
            if (l == p && g == q) ends.push_back({1, shift[k.right] - shift[k.left] + k.c});
            else if (l == q && g == p) ends.push_back({-1, shift[k.right] - shift[k.left] + k.c});
        }
        const Cluster &A = clusters[p], &B = clusters[q];
        int lo = A.lo - B.hi() - law_.reach, hi = A.hi() - B.lo + law_.reach;
        for (const auto& e : ends) {
            if (e.first > 0) { lo = std::max(lo, -e.second); hi = std::min(hi, 2 * law_.reach - e.second); }
            else { lo = std::max(lo, e.second - 2 * law_.reach); hi = std::min(hi, e.second); }
        }
        lo = std::max(lo, least);
        if (hi < lo) return r;
        r.lo = lo;
        r.w.resize(hi - lo + 1);
        const double flat = -std::log(static_cast<double>(hi - lo + 1));
        for (int d = lo; d <= hi; ++d) {
            double w = ends.empty() ? flat : 0;
            for (const auto& e : ends) w += law_.at(e.first * d + e.second);
            r.w[d - lo] = w;
        }
        // the letters
        double best = -1e300;
        for (int d = lo; d <= hi; ++d) {
            if (r.w[d - lo] < -1e8) continue;
            int shared = 0;
            const double l = overlap(A, B, d, language_, kDust, &shared);
            double& w = r.w[d - lo];
            r.plain = logAdd(r.plain, w);
            w += l;
            if (w > best) { best = w; r.top = d; r.letters = l; r.shared = shared; }
            r.total = logAdd(r.total, w);
        }
        r.p = r.total > -1e299 ? std::exp(best - r.total) : 0;
        return r;
    }
    void join(int p, int q, int d) {     // q's place 0 on place d of p
        clusters[p].add(clusters[q], d);
        clusters[q] = Cluster();
        for (size_t i = 0; i < owner.size(); ++i) if (owner[i] == q) { owner[i] = p; shift[i] += d; }
    }

private:
    const Law& law_;
    const Language& language_;
};

// Lays every loose read where its letters and its mate put it beyond doubt; the two contig ends (items 0 and 1) are never laid together here.
int settle(Layout& L, const Language& language) {
    int laid = 0;
    // first onto the two ends, as long as they grow
    for (const int end : {0, 1}) {
        for (bool more = true; more;) {
            more = false;
            const int p = L.owner[end];
            std::vector<std::pair<double, std::pair<int, int>>> sure;
            for (int q = 0; q < static_cast<int>(L.clusters.size()); ++q) {
                if (q == p || q == L.owner[1 - end] || L.clusters[q].empty()) continue;
                const Curve c = L.curve(p, q);
                if (c.letters > 0 && c.p > kSure) sure.push_back({-c.p, {q, c.top}});
            }
            ::steady::sort(sure.begin(), sure.end());
            for (const auto& x : sure) {                        // the first ones may contradict the next
                if (overlap(L.clusters[p], L.clusters[x.second.first], x.second.second, language, 0) <= 0) continue;
                L.join(p, x.second.first, x.second.second);
                ++laid;
                more = true;
            }
        }
    }
    // then onto each other: only those that share a word can be sure
    for (bool more = true; more;) {
        more = false;
        const int a = L.owner[0], b = L.owner[1], n = static_cast<int>(L.clusters.size());
        constexpr int k = 8;                                     // less is never beyond doubt where some hundred places are possible
        std::vector<std::vector<std::pair<int, int>>> at(size_t(1) << 2 * k);
        struct Try { double p; int left, right, at; };
        std::vector<Try> sure;
        for (int q = 0; q < n; ++q) {
            if (q == a || q == b || L.clusters[q].empty()) continue;
            const Cluster& C = L.clusters[q];
            std::set<std::pair<int, int>> tried;                 // cluster, distance
            uint32_t w = 0;
            int good = 0;
            std::vector<std::pair<uint16_t, int>> own;
            for (int x = C.lo; x < C.hi(); ++x) {
                double margin;
                const int z = bestOf(C.at(x), &margin);
                if (margin < 1) { good = 0; continue; }
                w = w << 2 | static_cast<uint32_t>(z);
                if (++good < k) continue;
                own.push_back({static_cast<uint16_t>(w), x});
                for (const auto& o : at[static_cast<uint16_t>(w)]) tried.insert({o.first, o.second - x});   // place of q's 0 on the other one
            }
            for (const auto& o : own) at[o.first].push_back({q, o.second});
            for (auto i = tried.begin(); i != tried.end();) {
                const int p = i->first;
                const Cluster& P = L.clusters[p];
                const double flat = -std::log(static_cast<double>(P.c.size() + C.c.size() + 2 * L.reach()));
                double total = 0, best = 0;                      // apart from each other: weight 1
                int top = 0;
                for (; i != tried.end() && i->first == p; ++i) {
                    const double l = overlap(P, C, i->second, language, 0) + flat;
                    total = logAdd(total, l);
                    if (l > best) { best = l; top = i->second; }
                }
                if (best > 0 && std::exp(best - total) > kSure) sure.push_back({std::exp(best - total), p, q, top});
            }
        }
        ::steady::sort(sure.begin(), sure.end(), [](const Try& x, const Try& y) { return x.p != y.p ? x.p > y.p : std::make_pair(x.left, x.right) < std::make_pair(y.left, y.right); });
        std::vector<std::pair<int, int>> now(n);                 // where every cluster went in this round
        for (int q = 0; q < n; ++q) now[q] = {q, 0};
        for (const Try& t : sure) {
            const auto p = now[t.left], q = now[t.right];
            if (p.first == q.first) continue;
            const int d = p.second + t.at - q.second;            // q's cluster on the axis of p's
            if (overlap(L.clusters[p.first], L.clusters[q.first], d, language, 0) <= 0) continue;
            L.join(p.first, q.first, d);
            for (auto& x : now) if (x.first == q.first) x = {p.first, x.second + d};
            ++laid;
            more = true;
        }
        for (const int end : {0, 1}) {                           // the larger ones may now reach an end
            for (int q = 0; more && q < n; ++q) {
                if (L.clusters[q].empty() || q == L.owner[0] || q == L.owner[1]) continue;
                const Curve c = L.curve(L.owner[end], q);
                if (c.letters > 0 && c.p > kSure) { L.join(L.owner[end], q, c.top); ++laid; }
            }
        }
    }
    return laid;
}

Place study(const Site& site, const State& s, const Law& law, const Language& language, int a, int b, const Pool& A, const Pool& B) {
    Place r;
    r.a = a;
    r.b = b;
    std::set<std::pair<uint32_t, int>> onA;
    for (const Over& o : A.over) if (o.fits) onA.insert({o.id, o.mate});
    for (const Over& o : B.over) if (o.fits) r.bridges += onA.count({o.id, o.mate}) > 0;
    Layout L(law, language);
    L.item(tail(site, s, law, a, A.over));
    L.item(flip(tail(site, s, law, b, B.over, &onA)));
    for (const Tie& t : A.ties) if (t.other == b) { L.ropes.push_back({0, 1, -t.five - t.otherFive}); ++r.ties; }
    struct Read { uint32_t id; int item, lo; Cluster text; };
    std::vector<Read> reads;                                // all that lie over the place; lo: first letter, on the axis of the item
    for (const Over& o : A.over) if (o.fits) reads.push_back({o.id, 0, o.x, o.text});
    for (const Over& o : B.over) if (o.fits && !onA.count({o.id, o.mate})) { Cluster t = flip(o.text); reads.push_back({o.id, 1, t.lo - o.x, t}); }
    std::set<std::pair<uint32_t, int>> used = onA;
    for (const Over& o : B.over) if (o.fits) used.insert({o.id, o.mate});
    for (const Loose& f : A.loose) {
        if (!used.insert({f.id, f.mate}).second) continue;
        const int i = L.item(f.text);
        reads.push_back({f.id, i, f.text.lo, f.text});
        L.ropes.push_back({0, i, f.length - f.five});
        ++r.looseA;
    }
    for (const Loose& f : B.loose) {
        if (!used.insert({f.id, f.mate}).second) continue;
        const int i = L.item(flip(f.text));                 // its letters on -length .. -1
        reads.push_back({f.id, i, -f.text.hi(), flip(f.text)});
        L.ropes.push_back({i, 1, f.length - f.five});       // leftmost letter at y - length: length of the molecule = -(y - length) - five
        ++r.looseB;
    }
    r.laid = settle(L, language);
    const int p = L.owner[0], q = L.owner[1];
    // A word of the graph's length stands once in the graph. Two contigs that share a longer one hold it twice on purpose: that is a repeat, no overlap.
    const Curve c = L.curve(p, q, -s.overlap - L.shift[1] + L.shift[0]);
    if (c.total < -1e299) { r.fit = -1e9; return r; }
    const int turn = L.shift[1] - L.shift[0];
    r.gap = c.top + turn;
    r.letters = c.letters;
    r.shared = c.shared;
    r.pGap = c.p;
    r.from = c.lo + turn;
    r.at.resize(c.w.size());
    double sum = 0;
    int lo = 0, mid = 0, hi = 0;
    for (size_t i = 0; i < c.w.size(); ++i) {
        r.at[i] = static_cast<float>(c.w[i] < -1e8 ? 0 : std::exp(c.w[i] - c.total));
        const double next = sum + r.at[i];
        const int d = r.from + static_cast<int>(i);
        if (sum < 1.0 / 6 && next >= 1.0 / 6) lo = d;
        if (sum < 0.5 && next >= 0.5) mid = d;
        if (sum < 5.0 / 6 && next >= 5.0 / 6) hi = d;
        sum = next;
    }
    r.middle = mid;
    r.spread = 0.5 * (hi - lo);
    r.fit = c.total - c.plain;
    const Cluster &P = L.clusters[p], &Q = L.clusters[q];
    for (int x = std::max(P.lo, Q.lo + c.top); x < std::min(P.hi(), Q.hi() + c.top); ++x) {
        const Column &u = P.at(x), &v = Q.at(x - c.top);
        if (u.blank() || v.blank()) continue;
        Column w;
        for (int z = 0; z < 4; ++z) w.l[z] = u.l[z] + v.l[z];
        r.text += "ACGT"[bestOf(w)];
    }
    // the letters that this makes sure
    auto sure = [](const Column& k) { const int b = bestOf(k); return k.p[b] >= kSure * (k.p[0] + k.p[1] + k.p[2] + k.p[3]) ? "ACGT"[b] : 'N'; };
    for (int x = std::min(0, r.gap); x < std::max(0, r.gap); ++x) {
        const int u = x + L.shift[0], v = u - c.top;
        Column k;
        if (u >= P.lo && u < P.hi()) k = P.at(u);
        if (v >= Q.lo && v < Q.hi()) { for (int z = 0; z < 4; ++z) k.l[z] += Q.at(v).l[z]; }
        k.level();
        r.between += sure(k);
    }
    // The runs of one letter that no contig holds from end to end: every read over one of them has counted it, and all would have to be wrong.
    const string &one = site.chains[a >> 1].seq, &two = site.chains[b >> 1].seq;
    const int nOne = static_cast<int>(one.size()), nTwo = static_cast<int>(two.size()), left = std::min(0, r.gap), right = std::max(0, r.gap);
    auto letter = [&](int x) {
        if (x < left) return -x > nOne ? 'N' : (a & 1) ? one[nOne + x] : comp(one[-1 - x]);
        if (x < right) return r.between[x - left];
        const int y = x - r.gap;
        return y >= nTwo ? 'N' : (b & 1) ? comp(two[nTwo - 1 - y]) : two[y];
    };
    int x = left - 1;
    while (x > -nOne && letter(x - 1) == letter(x)) --x;
    while (x <= right) {
        int y = x + 1;
        while (y - r.gap < nTwo && letter(y) == letter(x)) ++y;
        if (letter(x) != 'N' && !(y < 0 && y < right) && !(x > r.gap && x > left)) {
            std::set<uint32_t> who;
            for (const Read& t : reads) {
                const int own = L.owner[t.item];
                if (own != p && own != q) continue;
                const int first = t.lo + (own == p ? L.shift[t.item] - L.shift[0] : L.shift[t.item] - L.shift[1] + r.gap);
                bool same = first < x && first + static_cast<int>(t.text.c.size()) > y;
                for (int z = x - 1; same && z <= y; ++z) same = letter(z) == 'N' || "ACGT"[bestOf(t.text.c[z - first])] == letter(z);
                if (same) who.insert(t.id);
            }
            r.counted *= 1 - allMiscount(law.miscounts(y - x), who.size());
        }
        x = y;
    }
    r.pGap *= r.counted;
    r.copies = c.letters > 0 ? copies(L.clusters[p], L.clusters[q], c.top) : -1e9;
    if (r.ties) {
        r.foreign = 1;
        for (const Tie& t : A.ties) {
            if (t.other != b) continue;
            auto of = [](const Pool& p, double odds) { const double x = p.foreign * std::exp(std::min(odds, 300.0)); return p.copied * x / (x + 1 - p.foreign); };
            r.foreign *= 1 - (1 - of(A, t.foreign)) * (1 - of(B, t.otherForeign)) * (1 - t.moved);
        }
    }
    return r;
}

// Pairs of ends whose letters behind (and before) the end share a word that is long enough to be worth a look.
// `loose`: from this one on the texts do not know where they lie behind their end.
std::set<std::pair<int, int>> byWords(const std::vector<int>& ends, const std::vector<Cluster>& tails, const Law& law, const Language& language, int shortest, int threads, size_t loose) {
    int k = 1;                                              // so long that a word of one end stands by chance in less than one other place of all tails
    size_t all = 0;
    for (const Cluster& c : tails) all += c.c.size();
    while (std::pow(4.0, k) < 2.0 * static_cast<double>(all)) ++k;
    auto words = [&](const Cluster& c, auto fn) {
        uint64_t w = 0;
        int good = 0;
        for (int x = c.lo; x < c.hi(); ++x) {
            double margin;
            const int b = bestOf(c.at(x), &margin);
            if (margin < 1) { good = 0; continue; }
            w = (w << 2 | static_cast<uint64_t>(b)) & ((uint64_t(1) << 2 * k) - 1);
            if (++good >= k) fn(w, x - k + 1);
        }
    };
    std::vector<std::vector<std::pair<int, int>>> at(size_t(1) << 2 * k);   // tail (seen from the other side), place
    std::vector<Cluster> turned(tails.size());
    for (size_t i = 0; i < tails.size(); ++i) {
        turned[i] = flip(tails[i]);
        words(turned[i], [&](uint64_t w, int x) { at[w].push_back({static_cast<int>(i), x}); });
    }
    std::vector<std::vector<std::pair<int, int>>> found(tails.size());
    const double least = std::log(2.0 * static_cast<double>(tails.size())) + std::log(2.0 * law.reach);
    parallel(tails.size(), threads, [&](size_t i) {
        std::set<std::pair<int, int>> tried;
        words(tails[i], [&](uint64_t w, int x) {
            for (const auto& o : at[w]) {
                if (o.first <= static_cast<int>(i) || ends[o.first] / 2 == ends[i] / 2) continue;
                if (!tried.insert({o.first, x - o.second}).second) continue;
                if (x - o.second < -shortest && i < loose && static_cast<size_t>(o.first) < loose) continue;
                if (overlap(tails[i], turned[o.first], x - o.second, language, 0) >= least) found[i].push_back(std::minmax(ends[i], ends[o.first]));     // one pair, one name: the texts are not in the order of the ends
            }
        });
    });
    std::set<std::pair<int, int>> r;
    for (const auto& v : found) r.insert(v.begin(), v.end());
    return r;
}

struct Work {
    std::vector<int> ends;
    std::vector<Pool> pools;
    std::vector<Place> places;
    Copies copies;
    double tied = 0, plain = 0;          // share of the dead ends with a molecule to another end; with letters only
    int longest = 0;                     // an overlap that is longer than this the first layer has seen, and refused
    double outAll = 0, open = 0;         // molecules that point out of any end; letters behind (and just before) all dead ends, where a text can match by chance
    std::map<int, double> again;         // by length: how many other places of the contigs share a word of this length with a place of them, on average
    // With the mates that lie behind the ends (TESSERACT_LAYER_GAP_MATES) there are many more letters behind them, and in all these a text can match by
    // chance. A pair pays for the search that found it, and for no other: two ends that meet in letters which the contigs and the reads over their ends show
    // are asked as if there were no mates, and only a pair that needs the letters of the mates pays for all of them. No pair is in both questions.
    // Each has its own share of ends that find their neighbour so, and so each join keeps its risk below one in a hundred by itself.
    std::vector<int> known;              // by end: letters behind it that the reads over it show; empty without the mates
    double plainKnown = 0, openKnown = 0;
    bool meets(const Place& p) const { return !known.empty() && known[static_cast<size_t>(p.a)] + known[static_cast<size_t>(p.b)] > p.gap; }
};

// How many other places share a word of n letters with a place, on average over all places of the contigs, both strands.
double repeated(const State& s, int n) {
    std::vector<uint64_t> w;
    const uint64_t kBase = 0x9E3779B97F4A7C15ULL | 1;
    uint64_t top = 1;
    for (int i = 1; i < n; ++i) top *= kBase;
    size_t seen = 0;
    for (const Contig& c : s.contigs)
        for (int turn = 0; turn < 2; ++turn) {
            const string q = turn ? rc(c.seq) : c.seq;
            uint64_t h = 0;
            int good = 0;
            for (size_t i = 0; i < q.size(); ++i) {
                const int b = code(q[i]);
                if (b > 3) { good = 0; h = 0; continue; }
                if (good >= n) h -= top * static_cast<uint64_t>(code(q[i - n]) + 1);
                h = h * kBase + static_cast<uint64_t>(b) + 1;
                if (++good < n) continue;
                ++seen;
                const uint64_t m = mix(h);
                if (m % 16 == 0) w.push_back(m);                // one word of sixteen, but every place of it
            }
        }
    ::steady::sort(w.begin(), w.end());
    double pairs = 0;
    for (size_t i = 0; i < w.size();) {
        size_t j = i;
        while (j < w.size() && w[j] == w[i]) ++j;
        pairs += static_cast<double>(j - i) * static_cast<double>(j - i - 1);
        i = j;
    }
    return (pairs * 16 + 1) / (static_cast<double>(seen) + 1);
}

int letterCount(const Place& p) { return std::min(p.shared, static_cast<int>(p.letters / std::log(4.0))); }

// Weighs every pair against false evidence, and every end's candidates against each other.
void decide(const Site& site, const State& s, const Law& law, Work& w) {
    // molecules that point out of any end, against all read starts: where the mate of a stray may fall
    const double starts = 2.0 * static_cast<double>(std::max<uint64_t>(1, s.lib.pairs));
    std::map<int, std::vector<int>> of;                         // end: its places
    for (size_t i = 0; i < w.places.size(); ++i) {
        Place& p = w.places[i];
        of[p.a].push_back(static_cast<int>(i));
        of[p.b].push_back(static_cast<int>(i));
        const double a = w.pools[p.a].out + 1.0, b = w.pools[p.b].out + 1.0;
        if (!p.ties) {
            // Nothing but letters. By chance, or by one of the short repeats of this genome, some other end shows them as well: as often as
            // a place of the contigs shares so long a word with others. And never where a copy shows itself.
            const Pool &A = w.pools[p.a], &B = w.pools[p.b];
            const auto n = w.again.find(letterCount(p));
            const bool meets = w.meets(p);
            const double open = meets ? w.openKnown : w.open, plain = meets ? w.plainKnown : w.plain;
            const double chance = (n == w.again.end() ? 1 : n->second) * open / law.places;
            p.foreign = std::min(1.0, A.copied + B.copied);
            p.weight = p.elsewhere || A.twins || B.twins || p.pGap < 1 - barRisk() ? -50 : std::log(plain) - std::log(chance + plain * p.foreign);
            continue;
        }
        const double strayed = std::log(law.strays * std::max(a, b) * w.outAll / starts) + (p.ties - 1) * std::log(law.strays * a * b / starts) - std::lgamma(p.ties + 1.0);
        p.weight = std::log(w.tied) + p.fit - logAdd(strayed, std::log(p.foreign + 1e-300) + std::max(0.0, p.fit));
    }
    // That all of it is false evidence, and nobody was seen, is one doubt about a pair and not one for each of its ends.
    const bool once = env::on("TESSERACT_LAYER_DOUBT_ONCE", false);
    auto side = [&](int e, size_t i, double* nobody) {          // log probability that i is the neighbour of e, seen from e; and that nobody is
        const std::vector<int>& c = of[e];
        auto last = [&](const Place& x) { return site.length(x.a == e ? x.b : x.a) - s.overlap; };
        double mine = 0, all = 0;                               // nobody: weight 1
        for (const int x : c) {
            const Place& X = w.places[x];
            double sum = X.weight;
            for (const int y : c) {
                if (x == y) continue;
                const Place& Y = w.places[y];
                // Y behind X: how much of its distances leave room for X?
                double room = 0, sumX = 0;
                size_t j = 0;
                for (size_t k = 0; k < Y.at.size(); ++k) {
                    while (j < X.at.size() && X.from + static_cast<int>(j) + last(X) <= Y.from + static_cast<int>(k)) sumX += X.at[j++];
                    room += Y.at[k] * sumX;
                }
                sum += logAdd(0, Y.weight + std::log(room + 1e-300));
            }
            all = logAdd(all, sum);
            if (x == static_cast<int>(i)) mine = sum;
        }
        *nobody = std::exp(-all);
        return mine - all;
    };
    size_t surer = 0;
    for (size_t i = 0; i < w.places.size(); ++i) {
        Place& p = w.places[i];
        if (p.weight < 0) { p.p = 0; continue; }
        double a = 0, b = 0;
        const double twice = std::max(0.0, std::exp(side(p.a, i, &a)) + std::exp(side(p.b, i, &b)) - 1);
        p.p = once ? std::min(1.0, twice + std::min(a, b)) : twice;
        surer += once && p.p >= 1 - barRisk() && twice < 1 - barRisk();
    }
    if (surer) fired::add(fired::LayerDoubtOnce, surer);
}

void look(const Site& site, const State& s, const Law& law, const Language& language, int threads, Work& w) {
    w.ends.clear();
    for (int e = 0; e < 2 * static_cast<int>(site.chains.size()); ++e) if (!site.chains[e >> 1].closed && site.dead(e)) w.ends.push_back(e);
    w.pools.assign(2 * site.chains.size(), Pool());
    parallel(w.pools.size(), threads, [&](size_t e) { w.pools[e] = site.pool(static_cast<int>(e)); });
    // So long a word stands by chance in no second place, whichever of the ends is asked. Two contigs that share a longer one were in the hands
    // of the first layer; it closes such overlaps itself, and what it leaves is a repeat.
    w.longest = static_cast<int>(std::log(kLossRatio * law.places * static_cast<double>(w.ends.size() + 1)) / std::log(4.0));
    w.outAll = 0;
    for (const Pool& p : w.pools) w.outAll += p.out;
    std::vector<int> other;
    for (int e = 0, i = 0; e < static_cast<int>(w.pools.size()); ++e) {
        if (i < static_cast<int>(w.ends.size()) && w.ends[i] == e) ++i;
        else other.push_back(e);
    }
    const Depths depths = depthsOf(s);
    w.copies = findCopies(s, site, depths, w.pools, w.ends, threads);
    findCopies(s, site, depths, w.pools, other, threads);
    double tied = 0;
    for (const int e : w.ends) tied += !w.pools[e].ties.empty();
    w.tied = (tied + 1) / (w.ends.size() + 2.0);
    std::vector<Cluster> tails(w.ends.size());
    parallel(w.ends.size(), threads, [&](size_t i) { tails[i] = tail(site, s, law, w.ends[i], w.pools[w.ends[i]].over); });
    // The mates that lie behind an end show what comes there as well as the reads that hang over it: laid on those where that is beyond doubt, and
    // each on its own where it is not.
    std::vector<int> whose = w.ends;
    w.known.clear();
    w.openKnown = 0;
    if (env::on("TESSERACT_LAYER_GAP_MATES", false)) {
        w.known.assign(w.pools.size(), 0);
        for (size_t i = 0; i < w.ends.size(); ++i) w.openKnown += s.overlap + (w.known[static_cast<size_t>(w.ends[i])] = std::max(0, tails[i].hi()));
        std::vector<std::vector<Cluster>> apart(w.ends.size());
        parallel(w.ends.size(), threads, [&](size_t i) {
            const Pool& P = w.pools[w.ends[i]];
            if (P.loose.empty()) return;
            Layout L(law, language);
            L.item(tails[i]);
            L.item(Cluster());                                         // no other end yet
            std::set<std::pair<uint32_t, int>> used;
            for (const Over& o : P.over) if (o.fits) used.insert({o.id, o.mate});
            for (const Loose& f : P.loose) if (used.insert({f.id, f.mate}).second) L.ropes.push_back({0, L.item(f.text), f.length - f.five});
            settle(L, language);
            tails[i] = L.clusters[L.owner[0]];
            for (size_t c = 0; c < L.clusters.size(); ++c) if (static_cast<int>(c) != L.owner[0] && !L.clusters[c].empty()) apart[i].push_back(std::move(L.clusters[c]));
        });
        for (size_t i = 0; i < apart.size(); ++i) for (Cluster& c : apart[i]) { whose.push_back(w.ends[i]); tails.push_back(std::move(c)); }
    }
    std::set<std::pair<int, int>> todo = byWords(whose, tails, law, language, s.overlap, threads, w.ends.size());
    for (const int a : w.ends) for (const Tie& t : w.pools[a].ties) if (!site.chains[t.other >> 1].closed && t.other / 2 != a / 2) todo.insert(std::minmax(a, t.other));
    std::vector<std::pair<int, int>> list(todo.begin(), todo.end());
    w.places.assign(list.size(), Place());
    parallel(list.size(), threads, [&](size_t i) { w.places[i] = study(site, s, law, language, list[i].first, list[i].second, w.pools[list[i].first], w.pools[list[i].second]); });
    // what the letters alone are worth
    w.open = 0;
    for (const Cluster& c : tails) w.open += s.overlap + std::max(0, c.hi());     // for those apart from their end that is too much by an overlap
    std::set<int> lengths;
    std::vector<size_t> bare;
    for (size_t i = 0; i < w.places.size(); ++i) if (!w.places[i].ties && w.places[i].pGap >= 1 - barRisk()) { bare.push_back(i); lengths.insert(letterCount(w.places[i])); }
    const std::vector<int> all(lengths.begin(), lengths.end());
    std::vector<double> again(all.size());
    parallel(all.size(), std::min(threads, 4), [&](size_t i) { again[i] = repeated(s, all[i]); });
    w.again.clear();
    for (size_t i = 0; i < all.size(); ++i) w.again[all[i]] = again[i];
    parallel(bare.size(), threads, [&](size_t i) {
        Place& p = w.places[bare[i]];
        const string other = rc(p.text);
        for (size_t c = 0; c < s.contigs.size(); ++c) {
            const string& q = s.contigs[c].seq;
            const int n = static_cast<int>(q.size()), m = static_cast<int>(p.text.size());
            for (const string* t : {static_cast<const string*>(&p.text), &other})
                for (size_t x = q.find(*t); x != string::npos; x = q.find(*t, x + 1)) {
                    // its own place at one of the two ends?
                    bool own = false;
                    for (const int e : {p.a, p.b}) {
                        const int f = site.contigEnd(e);
                        own |= f / 2 == static_cast<int>(c) && ((f & 1) ? n - static_cast<int>(x) : static_cast<int>(x) + m) <= s.overlap + m;
                    }
                    p.elsewhere += !own;
                }
        }
    });
    double plain = 0, known = 0;
    for (const size_t i : bare) (w.meets(w.places[i]) ? known : plain) += 2.0 * !w.places[i].elsewhere;
    w.plain = (plain + 1) / (w.ends.size() + 2.0);
    w.plainKnown = (known + 1) / (w.ends.size() + 2.0);
    decide(site, s, law, w);
}

string number(const char* format, double x) { char b[64]; std::snprintf(b, sizeof b, format, x); return b; }

string line(const Site& site, const State& s, const Work& w, const Place& p, int round, const string& decision) {
    const Pool &A = w.pools[p.a], &B = w.pools[p.b];
    string r = "place round=" + std::to_string(round) + " a=" + s.endName(site.contigEnd(p.a)) + " b=" + s.endName(site.contigEnd(p.b));
    r += " molecules=" + std::to_string(p.ties) + " spans=" + std::to_string(p.bridges) + " loose=" + std::to_string(p.looseA) + "+" + std::to_string(p.looseB) + " laid=" + std::to_string(p.laid);
    r += " shared=" + std::to_string(p.shared) + " letters=" + number("%.1f", p.fit) + " elsewhere=" + std::to_string(p.elsewhere) + " copy=" + number("%.2g", A.copied) + "/" + number("%.2g", B.copied);
    r += " foreign=" + number("%.2g", p.foreign) + " odds=" + number("%.1f", p.weight) + " p=" + number("%.5f", p.p);
    r += " gap=" + std::to_string(p.gap) + " runs=" + number("%.4f", p.counted) + " p_gap=" + number("%.5f", p.pGap) + " median=" + number("%.0f", p.middle) + "+-" + number("%.0f", p.spread);
    return r + " -> " + decision;
}

// Why is it left open? The first reason that holds.
string reason(const Site& site, const Work& w, const Place& p) {
    if (!site.dead(p.a) || !site.dead(p.b)) return "open: the graph goes on behind one of the two";
    if (p.weight < std::log(bar()) && !p.ties) return p.elsewhere || w.pools[p.a].twins || w.pools[p.b].twins ? "open: letters only, and the text has copies" : "open: letters only, and too few";
    if (p.weight < std::log(bar())) return p.fit < 0 && p.weight - p.fit > std::log(bar()) ? "open: the letters speak against it" : "open: strays or a copy explain the molecules as well";
    if (p.p < 1 - barRisk()) return "open: another end is as good a neighbour";
    return "open";
}
}  // namespace

Decided solve(const State& s, int threads) {
    Decided f;
    if (s.contigs.empty() || s.lib.pairs == 0) { f.idle = "no contigs, or no reads"; return f; }
    Law law;
    law.learn(s);
    law.learnRuns(s);
    string runs = "learned miscounted_runs";
    for (int l = 3; l <= std::min(12, s.lib.readMax); ++l) runs += " " + std::to_string(l) + ":" + number("%.2g", law.miscounts(l));
    f.log.push_back(runs);
    Language language;
    language.learn(s);
    f.log.push_back("library reach=" + std::to_string(law.reach) + " strays=" + number("%.3g", law.strays) + " genome=" + number("%.0f", law.places / 2) + " word_weight=" + number("%.0f", language.weight()) + " tandem=" + number("%.3g", language.tandem()));
    Work w;
    std::vector<Bond> all;                                      // contigs joined for good, and later the links as well
    // First only what is proven to the letter, as often as it opens new places; then neighbours whose distance is only estimated.
    for (int round = 1, exact = 1; exact >= 0; ++round) {
        const Site site(s, law, all);
        look(site, s, law, language, threads, w);
        f.log.push_back("learned round=" + std::to_string(round) + (exact ? " kind=joins" : " kind=links") + " dead_ends=" + std::to_string(w.ends.size()) + " pairs=" + std::to_string(w.places.size()) + " copied_ends=" + number("%.3g", w.copies.ends) + " spoilt_reads=" + number("%.3g", w.copies.spoilt) + " tied_ends=" + number("%.3g", w.tied) + " letters_only=" + number("%.3g", w.plain) + " open_letters=" + number("%.0f", w.open) +
                        (w.known.empty() ? string() : " in_letters_of_reads_over_the_ends letters_only=" + number("%.3g", w.plainKnown) + " open_letters=" + number("%.0f", w.openKnown)) + " longest_overlap=" + std::to_string(w.longest));
        std::vector<int> group(site.chains.size());
        for (size_t i = 0; i < group.size(); ++i) group[i] = static_cast<int>(i);
        auto find = [&](int x) { while (group[x] != x) x = group[x] = group[group[x]]; return x; };
        std::vector<size_t> order;
        for (size_t i = 0; i < w.places.size(); ++i) order.push_back(i);
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) { return w.places[x].weight > w.places[y].weight; });
        std::vector<string> what(w.places.size());
        size_t made = 0;
        for (const size_t i : order) {
            const Place& p = w.places[i];
            const bool near = site.dead(p.a) && site.dead(p.b) && p.p >= 1 - barRisk(), known = p.pGap >= 1 - barRisk() && p.gap >= -w.longest;
            if (!near) { what[i] = reason(site, w, p); continue; }
            if (exact && !known) { what[i] = "neighbours, distance not proven"; continue; }
            const int x = find(p.a >> 1), y = find(p.b >> 1);
            if (x == y) { what[i] = "open: would close a ring"; continue; }
            group[x] = y;
            Bond b;
            b.a = site.contigEnd(p.a);
            b.b = site.contigEnd(p.b);
            b.p = p.p;
            b.pGap = p.pGap;
            b.spread = p.spread;
            b.exact = exact != 0;
            if (exact) {
                b.gap = p.gap;
                b.text = p.between;
                what[i] = "joined";
            } else {
                b.gap = std::max(kShortestRun, static_cast<int>(p.middle));   // what hangs over either end alone is not proven by the other
                b.text = string(b.gap, 'N');
                what[i] = "linked";
            }
            all.push_back(b);
            ++made;
        }
        for (size_t i = 0; i < w.places.size(); ++i)
            if (what[i] == "joined" || what[i] == "linked" || (made == 0 && !exact)) f.log.push_back(line(site, s, w, w.places[i], round, what[i]));
        if (made == 0 && !exact)                                 // the last round: what is not named, and would confirm another solver
            for (size_t i = 0; i < w.places.size(); ++i) {
                const Place& p = w.places[i];
                if (site.dead(p.a) && site.dead(p.b) && p.p > 0.5 && p.p < 1 - barRisk() && p.pGap >= 1 - barRisk() && p.gap >= -w.longest) {
                    Join j;
                    j.a = site.contigEnd(p.a);
                    j.b = site.contigEnd(p.b);
                    j.gap = p.gap;
                    j.exact = true;
                    j.trimA = j.trimB = std::max(0, -p.gap);
                    j.text = p.between;
                    j.p = p.p * p.pGap;
                    j.pGap = p.pGap;
                    f.leaning.push_back(std::move(j));
                }
            }
        if (made == 0 && !exact) {                               // the last word on every end that stays open
            std::set<int> seen;
            for (const Place& p : w.places) { seen.insert(p.a); seen.insert(p.b); }
            for (const int e : w.ends)
                if (!seen.count(e)) f.log.push_back("place round=" + std::to_string(round) + " a=" + s.endName(site.contigEnd(e)) + " reads=" + std::to_string(w.pools[e].reads) + " over=" + std::to_string(w.pools[e].over.size()) + " loose=" + std::to_string(w.pools[e].loose.size()) + " -> open: nothing leads to another end");
        }
        if (made == 0) --exact;
    }
    for (const Bond& b : all) {
        Join j;
        j.a = b.a;
        j.b = b.b;
        j.gap = b.gap;
        j.exact = b.exact;
        j.p = b.p;
        if (b.exact) {
            j.trimA = j.trimB = std::max(0, -b.gap);            // letters that both hold: b.text says them once
            j.text = b.text;
            j.p *= b.pGap;
            j.pGap = b.pGap;
        } else j.spread = b.spread;
        (b.exact ? f.joins : f.links).push_back(std::move(j));
    }
    return f;
}

}  // namespace odds
}  // namespace secondlayer
}  // namespace ts
