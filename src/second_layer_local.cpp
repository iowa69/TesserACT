// See second_layer_local.h.
#include "second_layer_local.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <map>
#include <set>

#include "base_certainty.h"
#include "second_layer_parallel.h"
#include "second_layer_say.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {
namespace local {

using certainty::Observation;
using endstate::code;
using endstate::Fragment;
using endstate::Hit;
using endstate::rc;
using endstate::State;
using std::string;
using std::vector;

namespace {

struct Learned {
    double molecules = 0;            // plain pairs the lengths come from
    int median = 0, reach = 0;
    double error = 0;                // of a letter of a read, on average
    double stray = 0;                // share of molecules whose mates lie on places that have nothing to do with each other
    double strays = 0, strayOf = 0;  // counted
    double places = 0;               // where a stray mate can lie: both strands of all contigs
    int telling = 0;                 // letters in a row that name one place of the sample
    double ends = 0;                 // open contig ends
    double copies[2] = {0, 0};       // share of claims whose molecules come from a copy: the only claim at both its ends; others
    double contigError = 0;          // letters of the contigs that the molecules of the claims do not bear out
    double depth = 0;                // half of all letters have no more
    double scatter[2] = {0, 0};      // of ln depth: over one window, over the longest stretch measured
    double several[2][3] = {};       // share of contigs that stand for several places: shorter than a molecule or not; graph ends 0, 1, 2
    double tails = 0;                // share of contig ends that run into a repeat
};

// One claim: end b follows end a. Ends as in end_state.h: walk out of end a, `text`, into end b.
struct Place {
    int a = -1, b = -1;
    int round = 0;                   // the last one in which it was asked
    int molecules = 0, good = 0;     // that name the two ends; that fit the distance and nothing else better
    double expected = 0;             // that should, were none lost
    double odds = 0;                 // ln: this neighbour against stray molecules, for one certain end
    double byMolecules = 0;          // the part of it that the molecules carry; the letters alone could be those of a copy
    double distance = 0, spread = 0; // letters between the ends (negative: they overlap)
    double pDistance = 0;            // of the likeliest one
    bool written = false;            // only the written letters go together; the reads that hang over the ends belong to another place
    int rivals = 0;                  // other claims at these ends that exclude it
    int beyond = 0;                  // molecules that reach beyond what the rivals can explain
    double copy = 0, repeat = 0, both = 0;   // probabilities: a copy of one of the ends; a repeat on the way; both stand for several places
    double p = 0;
    string why;                      // empty: joined
};

// A join that was made. trimA letters of a and trimB of b are replaced by the text.
struct Pairing {
    int a = -1, b = -1;
    int trimA = 0, trimB = 0;
    string text;
    bool exact = false;              // the distance is proven: every letter of the text is a letter of the genome or an N that stands for one
    int distance = 0;                // between the untrimmed ends; estimated unless exact
    double spread = 0, p = 0;
    double pGap = 0;                 // of just this distance
    int molecules = 0, round = 0;
};

struct Plan {
    Learned learned;
    vector<Place> places;            // everything that was looked at, by ends
    vector<Pairing> joins;
    vector<Pairing> leaning;         // see Decided
    string idle;                     // why nothing was asked
};


constexpr double kPrice = certainty::kWrongCost;
constexpr double kRisk = 1.0 / (kPrice + 1.0);   // what may be wrong when a wrong statement costs kPrice missed ones
constexpr double kNever = -1e300;
const double kBlind = std::log(0.25);            // a letter about which nothing is known
constexpr int kWord = 23;                        // letters a mate needs in a contig to be found there (end_state.cpp)
constexpr int kTell = 4;                         // letters that differ by chance in all but one of kPrice cases: 4^4 > kPrice
constexpr int kOpenRun = 10;                     // N of a run whose length is not proven, at least
constexpr int kOrder = 5;                        // letters that foretell the next one

double logSum(double a, double b) {
    if (a < b) std::swap(a, b);
    return b <= kNever ? a : a + std::log1p(std::exp(b - a));
}

// ---- what the sample says about itself ------------------------------------------------------------------------------------------------
struct Law {
    vector<double> f;                            // density of the length of a molecule
    std::array<double, 64> ok{}, bad{};          // log probability of the right and of one certain wrong letter, by quality
    certainty::Calibration column;               // the same for judging a column
    double okMean = 0, badMean = 0;
    double phi = 0;                              // density of a stray mate at one place
    double typical = 0;                          // mean density of the length of a molecule
    vector<double> next;                         // probability of a letter after kOrder others
    Learned learned;

    int size() const { return static_cast<int>(f.size()); }
    double length(int l) const { return l > 0 && l < size() ? f[l] : 0; }
    // the same when the place itself is known to `sd` letters only
    double length(int l, double sd) const {
        if (sd < 1) return length(l);
        double all = 0;
        for (int k = -3; k <= 3; ++k) all += std::exp(-0.125 * k * k) * length(l + static_cast<int>(std::lround(0.5 * k * sd)));
        return all / 4.4603;
    }

    void learn(const State& s) {
        const endstate::Library& L = s.lib;
        const int n = std::min<int>(static_cast<int>(L.insert.size()), 2 * L.reach + 1);
        double all = 0, sum = 0, square = 0;
        for (int i = 0; i < n; ++i) { all += L.insert[i]; sum += L.insert[i] * i; square += L.insert[i] * i * i; }
        learned.molecules = all;
        learned.median = L.insertMedian;
        learned.reach = L.reach;
        f.assign(static_cast<size_t>(std::max(n, 0)), 0);
        if (all < 1) return;
        const double sd = std::sqrt(std::max(1.0, square / all - sum / all * (sum / all)));
        const double width = std::max(1.0, 0.9 * sd * std::pow(all, -0.2));   // Silverman's rule
        const int w = static_cast<int>(3 * width);
        vector<double> kernel;
        double total = 0;
        for (int i = -w; i <= w; ++i) { kernel.push_back(std::exp(-0.5 * i * i / (width * width))); total += kernel.back(); }
        for (int i = 0; i < n; ++i)
            if (L.insert[i] > 0)
                for (int j = std::max(1, i - w); j <= std::min(n - 1, i + w); ++j) f[j] += L.insert[i] * kernel[j - i + w] / total;
        for (double& x : f) { x = (x + 1.0 / n) / (all + 1); typical += x * x; }
        double seen = 0, wrong = 0;
        for (int q = 0; q < 64; ++q) { seen += static_cast<double>(L.seenQ[q]); wrong += static_cast<double>(L.wrongQ[q]); }
        const double mean = certainty::shrink(wrong, seen, 0.01, 100);
        learned.error = mean;
        for (int q = 0; q < 64; ++q) {
            const double e = std::min(0.75, certainty::shrink(static_cast<double>(L.wrongQ[q]), static_cast<double>(L.seenQ[q]), mean, 100));
            ok[q] = std::log(1 - e);
            bad[q] = std::log(e / 3);
            column.error[q] = e;
        }
        okMean = std::log(1 - mean);
        badMean = std::log(mean / 3);
        double g = 0;
        size_t open = 0;
        for (const auto& c : s.contigs) { g += static_cast<double>(c.seq.size()); open += c.closed ? 0 : 2; }
        learned.places = 2 * std::max(1.0, g);
        learned.ends = static_cast<double>(std::max<size_t>(open, 2));
        learned.telling = static_cast<int>(std::ceil(std::log(learned.places * kPrice) / std::log(4.0)));
        letters(s);
    }
    void letters(const State& s) {
        const size_t words = size_t(1) << (2 * kOrder);
        next.assign(4 * words, 1);
        for (const auto& c : s.contigs)
            for (const string& t : {c.seq, rc(c.seq)}) {
                size_t w = 0;
                int good = 0;
                for (const char x : t) {
                    const int b = code(x);
                    if (b > 3) { good = 0; continue; }
                    if (good >= kOrder) next[4 * w + static_cast<size_t>(b)] += 1;
                    w = (w << 2 | static_cast<size_t>(b)) & (words - 1);
                    ++good;
                }
            }
        for (size_t w = 0; w < words; ++w) {
            const double all = next[4 * w] + next[4 * w + 1] + next[4 * w + 2] + next[4 * w + 3];
            for (size_t b = 0; b < 4; ++b) next[4 * w + b] /= all;
        }
    }
};

// ---- the molecules ----------------------------------------------------------------------------------------------------------------------
struct Spot { int contig = -1, pos = 0; bool rev = false; int from = 0, to = 0; double w = 0; };   // contig >= contigs: a side road of the graph
struct Mol {
    uint32_t id = 0;
    int length[2] = {0, 0};
    vector<Spot> at[2];
};

// One letter of a read as it stands on the strand asked for: 0..3, 4 = N.
struct Letters {
    const uint8_t* raw;
    int n;
    bool turned;
    int base(int i) const {
        const uint8_t x = raw[turned ? n - 1 - i : i];
        return !x ? 4 : turned ? 3 - (x & 3) : x & 3;
    }
    int quality(int i) const { return raw[turned ? n - 1 - i : i] >> 2; }
};

// ---- chains of contigs --------------------------------------------------------------------------------------------------------------------
struct Item { int contig; bool turned; int at; double spread; };     // spread: of its place, against the item before
struct Chain { vector<Item> items; string text; };
struct Seat { int chain = -1; bool turned = false; int at = 0; double before = 0; };   // of a contig; `before`: variance of its place from the left end

// ---- a contig end with everything its reads tell ------------------------------------------------------------------------------------------
// Places are counted outwards: the last letter of the chain is -1, the first one behind it 0.
struct Laid { uint32_t mol; uint8_t mate; int at; bool turned; double risk; };
struct Column { std::array<double, 4> p{{0.25, 0.25, 0.25, 0.25}}; int reads = 0; };
struct Tip {
    int in = 0, out = 0;
    vector<Column> column;                       // [-in, out)
    vector<Laid> reads;
    double risk = 0;                             // that a mate was laid at a wrong place
    const Column& at(int x) const { return column[static_cast<size_t>(x + in)]; }
    int best(int x) const { const auto& p = at(x).p; return static_cast<int>(std::max_element(p.begin(), p.end()) - p.begin()); }
};

struct Tie { uint32_t mol; uint8_t spot[2]; int xa, xb, ya, yb; double odds, plain; double spread; };   // letters from the first base of each mate to the tip; from its innermost fitting base
// How well letters fit that should be the same: every column holds ln of (another letter / the written one) given its calls.
struct Unlike { double same = 0; vector<double> odd; double columns() const { return same + static_cast<double>(odd.size()); } };
// Copies of a place, by the share of their letters that differ.
constexpr int kKinds = 3;
struct Copies {
    double share[2] = {0.02, 0.02};              // of the claims that are the only one at both their ends; of the others
    double own = 1e-3;                           // letters of a contig that its own reads do not bear out
    std::array<double, kKinds> kind{{1, 0.5, 0.5}};
    static double unlike(int k) { return 0.25 / (1 << (2 * (kKinds - 1 - k))); }   // 1/64, 1/16, 1/4
};
struct Claim {
    int a = -1, b = -1;                          // a < b
    vector<Tie> ties;
    int lo = 0;
    vector<double> curve;                        // ln, by distance from lo on
    double total = kNever, linksOnly = kNever;
    int mode = 0;
    double mean = 0, spread = 0, pMode = 0, expected = 0;
    int overlap = 0;
    double overlapOdds = 0;
    bool bare = false;                           // the hanging reads do not go with it
    int good = 0;                                // ties that fit the distance
    vector<double> below;                        // cumulative probability of the distance
    double lettersOnly = kNever;                 // ln odds of the letters without the molecules
    double real = 0;                             // the two are neighbours, against stray molecules and copies letter for letter
    Unlike side[3];                              // reads on a against a's letters, on b against b's, and the two tips against each other
    int crowded = 0;                             // 1: another claim at one of its ends
    double copy = 0;                             // that one of these is only a copy of what the reads come from
    double repeat = 0, both = 0;                 // that a repeat lies on the way; that both chains stand for several places
    int rivals = 0, beyond = 0;                  // other claims at its ends that exclude it; molecules that reach beyond what those explain
    double p = 0;                                // that the two are neighbours, all in all
};

struct Solver {
    const State& s;
    const int threads;
    Law law;
    std::unique_ptr<const certainty::Judge> judged;   // by law.column
    vector<Mol> mols;
    vector<Chain> chains;
    vector<Seat> seat;
    vector<vector<uint32_t>> atContig;           // molecules with a spot near an end of the contig
    vector<Tip> tips;                            // by chain end
    vector<char> fresh;                          // the tip has to be made again
    Plan plan;
    std::map<std::pair<int, int>, Place> asked;  // by contig ends
    Copies copies;

    Solver(const State& st, int th) : s(st), threads(std::max(1, th)) {}

    int contigs() const { return static_cast<int>(s.contigs.size()); }
    int ends() const { return 2 * static_cast<int>(chains.size()); }
    int length(int e) const { return static_cast<int>(chains[e >> 1].text.size()); }

    double likelihood(uint32_t id, int mate, int n, const Hit& h) const {
        const uint8_t* raw = s.reads.raw(id, mate);
        if (!raw) return (h.to - h.from - h.diffs) * law.okMean + h.diffs * law.badMean + (n - h.to + h.from) * kBlind;
        const string& t = s.isContig(h) ? s.contigs[h.target].seq : s.segments[size_t(h.target) - s.contigs.size()].seq;
        const Letters r{raw, n, h.rev != 0};
        double l = 0;
        for (int i = 0; i < n; ++i) {
            const int b = r.base(i);
            if (b > 3) continue;
            const int p = h.pos + i;
            const int c = i < h.from || i >= h.to || p < 0 || p >= static_cast<int>(t.size()) ? 4 : code(t[p]);
            l += c > 3 ? kBlind : c == b ? law.ok[r.quality(i)] : law.bad[r.quality(i)];
        }
        return l;
    }
    void readMolecules() {
        mols.resize(s.fragments.size());
        parallel(s.fragments.size(), threads, [&](size_t i) {
            const Fragment& f = s.fragments[i];
            Mol& m = mols[i];
            m.id = f.id;
            if (f.copy) return;
            for (int k = 0; k < 2; ++k) {
                m.length[k] = s.reads.length(f.id, k);
                const Hit* h = s.hit(f, k);
                double best = kNever;
                vector<double> l;
                for (int j = 0; j < f.n[k]; ++j) {
                    l.push_back(likelihood(f.id, k, m.length[k], h[j]));
                    best = std::max(best, l.back());
                }
                for (int j = 0; j < f.n[k]; ++j) {
                    if (!s.isContig(h[j]) && s.segments[size_t(h[j].target) - s.contigs.size()].inContigs > 0) continue;
                    const double w = std::exp(l[j] - best);
                    if (w < 1e-6) continue;
                    m.at[k].push_back({h[j].target, h[j].pos, h[j].rev != 0, h[j].from, h[j].to, w});
                }
            }
        });
        atContig.assign(s.contigs.size(), {});
        for (uint32_t i = 0; i < mols.size(); ++i)
            for (const auto& side : mols[i].at)
                for (const Spot& x : side)
                    if (x.contig < contigs() && (atContig[x.contig].empty() || atContig[x.contig].back() != i)) atContig[x.contig].push_back(i);
    }
    // The share of stray molecules: a mate that stands in one place and points so far into its own contig that its partner must be there.
    void strays() {
        double of = static_cast<double>(s.lib.plain), stray = 0;
        for (const Mol& m : mols) {
            if (m.at[0].size() != 1 || m.at[1].size() != 1 || m.at[0][0].contig >= contigs() || m.at[1][0].contig >= contigs()) continue;
            bool deep = false;
            for (int k = 0; k < 2; ++k) {
                const Spot& x = m.at[k][0];
                const int n = static_cast<int>(s.contigs[x.contig].seq.size());
                deep = deep || (x.rev ? x.pos + m.length[k] : n - x.pos) > law.learned.reach;
            }
            if (!deep) continue;
            ++of;
            stray += !inside(m.at[0][0], m.at[1][0], m.length[0], m.length[1]);
        }
        law.learned.strays = stray;
        law.learned.strayOf = of;
        law.learned.stray = (stray + 1) / (of + 1);
        law.phi = law.learned.stray / law.learned.places;
    }
    bool inside(const Spot& x, const Spot& y, int nx, int ny) const {
        if (x.contig != y.contig || x.rev == y.rev) return false;
        const int l = x.rev ? x.pos + nx - y.pos : y.pos + ny - x.pos;
        return l > 0 && l < 2 * law.learned.reach;
    }

    // ---- places on chains ----
    void seats() {
        seat.assign(s.contigs.size(), {});
        for (size_t c = 0; c < chains.size(); ++c) {
            double before = 0;
            for (const Item& i : chains[c].items) { before += i.spread * i.spread; seat[i.contig] = {static_cast<int>(c), i.turned, i.at, before}; }
        }
    }
    struct Stand { int chain; int pos; bool rev; int from, to; double before; };   // of a read on the forward strand of its chain; from, to: fitting part
    Stand stand(const Spot& x, int n) const {
        if (x.contig >= contigs()) return {-1 - x.contig, x.pos, x.rev, x.pos + x.from, x.pos + x.to, 0};
        const Seat& t = seat[x.contig];
        const int len = static_cast<int>(s.contigs[x.contig].seq.size());
        if (!t.turned) return {t.chain, t.at + x.pos, x.rev, t.at + x.pos + x.from, t.at + x.pos + x.to, t.before};
        return {t.chain, t.at + len - x.pos - n, !x.rev, t.at + len - x.pos - x.to, t.at + len - x.pos - x.from, t.before};
    }
    // Density of a pair of places: one molecule of a known length, or a stray one.
    double together(const Stand& x, const Stand& y, int nx, int ny) const {
        if (x.chain != y.chain || x.rev == y.rev) return law.phi;
        const int l = x.rev ? x.pos + nx - y.pos : y.pos + ny - x.pos;
        return std::max(law.phi, law.length(l, std::sqrt(std::abs(x.before - y.before))));
    }
    // How much of the molecule's evidence stands behind each place of a mate, given all places of the other one.
    void shares(const Mol& m, vector<double>* share) const {
        for (int k = 0; k < 2; ++k) share[k].assign(m.at[k].size(), 0);
        if (m.at[0].empty() || m.at[1].empty()) {
            for (int k = 0; k < 2; ++k) {
                double all = 0;
                for (const Spot& x : m.at[k]) all += x.w;
                for (size_t i = 0; i < m.at[k].size(); ++i) share[k][i] = m.at[k][i].w / all;
            }
            return;
        }
        double all = 0;
        for (size_t i = 0; i < m.at[0].size(); ++i) {
            const Stand x = stand(m.at[0][i], m.length[0]);
            for (size_t j = 0; j < m.at[1].size(); ++j) {
                const double w = m.at[0][i].w * m.at[1][j].w * together(x, stand(m.at[1][j], m.length[1]), m.length[0], m.length[1]);
                share[0][i] += w;
                share[1][j] += w;
                all += w;
            }
        }
        for (int k = 0; k < 2; ++k) for (double& x : share[k]) x /= all;
    }

    // ---- drawing out a tip ----
    struct Near { uint32_t mol; uint8_t mate; Stand at; };
    void observe(const Tip& t, vector<vector<Observation>>& seen, const Laid& r) const {
        const Mol& m = mols[r.mol];
        const Letters l{s.reads.raw(m.id, r.mate), m.length[r.mate], r.turned};
        for (int i = 0; i < l.n; ++i) {
            const int x = r.at + i, b = l.base(i);
            if (x < -t.in || b > 3) continue;
            if (static_cast<size_t>(x + t.in) >= seen.size()) seen.resize(static_cast<size_t>(x + t.in) + 1);
            Observation o;
            o.fragment = r.mol;
            o.base = static_cast<uint8_t>(b);
            o.quality = static_cast<uint8_t>(l.quality(i));
            o.strand = r.turned;
            seen[static_cast<size_t>(x + t.in)].push_back(o);
        }
    }
    // The odds of the letters of a column. `written`: the letter of the contig, which counts as one average call; 4 = none.
    Column judge(const vector<Observation>& seen, int written) const {
        Column c;
        c.reads = static_cast<int>(seen.size());
        if (!seen.empty()) {
            vector<Observation> calls = seen;
            const certainty::Evidence e = (*judged)(calls.data(), calls.data() + calls.size());
            const double all = e.of(0) + e.of(1) + e.of(2) + e.of(3);
            if (all > 0) for (size_t b = 0; b < 4; ++b) c.p[b] = e.of(b) / all;
        }
        if (written < 4) {
            double all = 0;
            for (int b = 0; b < 4; ++b) all += c.p[b] *= b == written ? 1 - law.learned.error : law.learned.error / 3;
            for (double& x : c.p) x /= all;
        }
        return c;
    }
    // Lays a read at every place its molecule allows. at[l]: ln of place l; returns the best with the probability that it is wrong.
    bool layMate(const Tip& t, const Letters& r, int first, int& best, double& risk) const {
        const int n = r.n;
        vector<std::array<double, 4>> call(static_cast<size_t>(n));   // probability of the call under each letter
        for (int i = 0; i < n; ++i) {
            const int b = r.base(i);
            for (int c = 0; c < 4; ++c) call[i][c] = b > 3 ? 0.25 : std::exp(c == b ? law.ok[r.quality(i)] : law.bad[r.quality(i)]);
        }
        double all = 0, top = kNever;
        for (int l = n; l < law.size(); ++l) {
            const int at = first + l - n;                             // of the first letter, on the strand that leaves
            double sum = std::log(law.f[l]);
            if (at < t.out) {
                double low = 0;
                const int hi = std::min(n, t.out - at);
                for (int i = std::max(0, -t.in - at); i < hi && low > -60; ++i) {
                    const auto& p = t.at(at + i).p;
                    const auto& q = call[i];
                    low += std::log(4 * (p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3]));
                }
                sum += low;
                if (low <= -60) continue;
            }
            all = top <= kNever ? sum : logSum(all, sum);
            if (sum > top) { top = sum; best = at; }
        }
        if (top <= kNever) return false;
        risk = 1 - std::exp(top - all);
        return best < t.out && risk <= barRisk();
    }
    void draw(int e) {
        Tip& t = tips[e];
        t = Tip();
        const Chain& c = chains[e >> 1];
        const int n = length(e), side = e & 1;
        t.in = std::min(n, law.learned.reach + s.lib.readMax);
        const string inner = side ? c.text.substr(static_cast<size_t>(n - t.in)) : rc(c.text.substr(0, static_cast<size_t>(t.in)));
        vector<int> written;
        for (const char x : inner) written.push_back(code(x));
        vector<vector<Observation>> seen(static_cast<size_t>(t.in));
        // the reads that stand here, and the molecules that point out of the end
        vector<Laid> outward;                                         // at: place of the first base of the anchored mate
        std::set<uint32_t> asked;
        vector<double> share[2];
        for (auto i = c.items.begin(); i != c.items.end(); ++i) {
            const int far = side ? n - i->at - static_cast<int>(s.contigs[i->contig].seq.size()) : i->at;   // from its near end to the tip
            if (far > law.size()) continue;
            for (const uint32_t k : atContig[i->contig]) {
                if (!s.reads.raw(mols[k].id, 0) || !asked.insert(k).second) continue;
                const Mol& m = mols[k];
                shares(m, share);
                for (uint8_t a = 0; a < 2; ++a)
                    for (size_t j = 0; j < m.at[a].size(); ++j) {
                        if (share[a][j] < 0.5) continue;
                        const Stand x = stand(m.at[a][j], m.length[a]);
                        if (x.chain != (e >> 1)) continue;
                        const int at = side ? x.pos - n : -(x.pos + m.length[a]);
                        const bool turned = x.rev == (side == 1);
                        if (at + m.length[a] > -s.lib.readMax) t.reads.push_back({k, a, at, turned, 0});
                        bool away = !turned;                          // the partner stands on no contig
                        for (const Spot& y : m.at[1 - a]) away = away && y.contig >= contigs();
                        if (away && m.length[1 - a] > 0) outward.push_back({k, static_cast<uint8_t>(1 - a), at, true, 0});
                    }
            }
        }
        auto order = [](const Laid& x, const Laid& y) { return std::tie(x.at, x.mol, x.mate) < std::tie(y.at, y.mol, y.mate); };
        ::steady::sort(t.reads.begin(), t.reads.end(), order);
        ::steady::sort(outward.begin(), outward.end(), order);
        for (const Laid& r : t.reads) observe(t, seen, r);
        auto refresh = [&](int from, int to) {
            t.out = static_cast<int>(seen.size()) - t.in;
            t.column.resize(seen.size());
            for (int x = std::max(from, -t.in); x < std::min(to, t.out); ++x)
                t.column[static_cast<size_t>(x + t.in)] = judge(seen[static_cast<size_t>(x + t.in)], x < 0 ? written[static_cast<size_t>(x + t.in)] : 4);
        };
        refresh(-t.in, 1 << 30);
        // the mates that stand nowhere, the surest first; each one can be the ground for the next
        while (!outward.empty()) {
            size_t pick = outward.size();
            int where = 0;
            double least = 1;
            for (size_t i = 0; i < outward.size(); ++i) {
                const Mol& m = mols[outward[i].mol];
                int at = 0;
                double risk = 1;
                if (layMate(t, {s.reads.raw(m.id, outward[i].mate), m.length[outward[i].mate], true}, outward[i].at, at, risk) && risk < least) { least = risk; pick = i; where = at; }
            }
            if (pick == outward.size()) break;
            Laid r = outward[pick];
            outward.erase(outward.begin() + static_cast<long>(pick));
            r.at = where;
            r.risk = least;
            t.risk += least;
            t.reads.push_back(r);
            observe(t, seen, r);
            refresh(where, where + mols[r.mol].length[r.mate]);
        }
    }
    // The same tip without the reads in `gone` (sorted by molecule and mate).
    Tip without(int e, const vector<std::pair<uint32_t, uint8_t>>& gone) const {
        const Tip& t = tips[e];
        Tip u;
        u.in = t.in;
        u.risk = t.risk;
        vector<vector<Observation>> seen(static_cast<size_t>(u.in));
        const Chain& c = chains[e >> 1];
        const string inner = (e & 1) ? c.text.substr(c.text.size() - static_cast<size_t>(u.in)) : rc(c.text.substr(0, static_cast<size_t>(u.in)));
        for (const Laid& r : t.reads)
            if (!std::binary_search(gone.begin(), gone.end(), std::make_pair(r.mol, r.mate))) { u.reads.push_back(r); observe(u, seen, r); }
        u.out = static_cast<int>(seen.size()) - u.in;
        u.column.resize(seen.size());
        for (int x = -u.in; x < u.out; ++x)
            u.column[static_cast<size_t>(x + u.in)] = x < -2 * s.lib.readMax ? t.at(x) : judge(seen[static_cast<size_t>(x + u.in)], x < 0 ? code(inner[static_cast<size_t>(x + u.in)]) : 4);
        return u;
    }

    // ---- two ends ----
    // ln odds of the letters where the two tips lie on each other at distance d, against two texts that have nothing to do with each other
    double match(const Tip& a, const vector<double>& surprise, const Tip& b, int d, int* columns = nullptr) const {
        const int lo = std::max(-a.in, d - b.out), hi = std::min(a.out, d + b.in);
        double sum = 0;
        for (int x = lo; x < hi; ++x) {
            const auto& p = a.at(x).p;
            const auto& q = b.at(d - 1 - x).p;
            const double* m = &surprise[static_cast<size_t>(4 * (x + a.in))];
            const double same = p[0] * q[3] + p[1] * q[2] + p[2] * q[1] + p[3] * q[0], any = m[0] * q[3] + m[1] * q[2] + m[2] * q[1] + m[3] * q[0];
            sum += std::log(same / any);
            if (sum < -60) return kNever;
        }
        if (columns) *columns = std::max(0, hi - lo);
        return sum;
    }
    // Probability of each letter at every place of a tip when only the letters before it are known.
    vector<double> surprise(const Tip& a) const {
        vector<double> m(4 * a.column.size(), 0.25);
        size_t w = 0;
        int good = 0;
        for (int x = -a.in; x < a.out; ++x) {
            const size_t i = static_cast<size_t>(x + a.in);
            if (good >= kOrder) for (size_t b = 0; b < 4; ++b) m[4 * i + b] = law.next[4 * w + b];
            const int b = a.best(x);
            if (a.at(x).p[static_cast<size_t>(b)] < 0.5) { good = 0; continue; }
            w = (w << 2 | static_cast<size_t>(b)) & ((size_t(1) << (2 * kOrder)) - 1);
            ++good;
        }
        return m;
    }
    double density(int e) const {                                     // molecules that begin at one letter near the end
        const Item& i = (e & 1) ? chains[e >> 1].items.back() : chains[e >> 1].items.front();
        const auto& d = s.contigs[i.contig].depth[((e & 1) != 0) != i.turned];
        double sum = 0;
        const size_t n = std::min(d.size(), static_cast<size_t>(law.learned.reach / endstate::kWindow + 1));
        for (size_t k = 0; k < n; ++k) sum += d[k];
        return n ? sum / static_cast<double>(n) / (2.0 * std::max(1, s.lib.readMax)) : 0;
    }
    // Molecules that should tie the two at distance d when none is lost there.
    double expected(int la, int lb, int d, double rho) const {
        double sum = 0;
        for (int l = 2; l < law.size(); l += 4) {
            const int lo = std::max(-la, d + kWord - l), hi = std::min(-kWord, d + lb - l);
            if (hi > lo) sum += 4 * law.f[l] * (hi - lo);
        }
        return sum * rho;
    }
    // The end as it is written, without the reads that hang over it.
    Tip bare(int e) const {
        Tip t;
        t.in = tips[e].in;
        const string& x = chains[e >> 1].text;
        const string inner = (e & 1) ? x.substr(x.size() - static_cast<size_t>(t.in)) : rc(x.substr(0, static_cast<size_t>(t.in)));
        for (const char b : inner) t.column.push_back(judge({}, code(b)));
        return t;
    }
    // match() for every distance from lo to hi. A stretch that repeats itself fits at several distances; the letters cannot tell how often it
    // comes, so that the longest overlap must not win because it has the most letters: all of them get the odds of the best.
    vector<double> matches(const Tip& a, const vector<double>& surprise, const Tip& b, int lo, int hi) const {
        vector<double> m;
        for (int d = lo; d <= hi; ++d) m.push_back(match(a, surprise, b, d));
        vector<int> border;
        for (int d = lo; d <= hi; ++d) {
            const double best = m[static_cast<size_t>(d - lo)];
            if (best < -kBlind * law.learned.telling) continue;
            const int from = std::max(-a.in, d - b.out), n = std::min(a.out, d + b.in) - from;
            border.assign(static_cast<size_t>(n) + 1, 0);             // length of the longest beginning that is also the end, by length
            border[0] = -1;
            for (int i = 0, k = -1; i < n;) {
                while (k >= 0 && a.best(from + i) != a.best(from + k)) k = border[static_cast<size_t>(k)];
                border[static_cast<size_t>(++i)] = ++k;
            }
            for (int k = border[static_cast<size_t>(n)]; k >= law.learned.telling; k = border[static_cast<size_t>(k)]) {
                const int other = d + n - k;
                if (other > hi) break;
                double& x = m[static_cast<size_t>(other - lo)];
                if (x > kNever / 2) x = std::max(x, best);
            }
        }
        return m;
    }
    bool differ(const Tip& a, const Tip& b, int d) const {
        double same = 0, other = 0;
        for (int x = d; x < 0; ++x) (a.best(x) == 3 - b.best(d - 1 - x) ? same : other) += 1;
        for (int k = 0; k < kKinds; ++k) {
            const double u = copies.unlike(k);
            if (copies.kind[k] * copies.share[0] * std::exp(std::min(600.0, same * std::log(1 - u) + other * std::log(u / copies.own))) > 1) return true;
        }
        return false;
    }
    void weigh(Claim& c, const Tip& A, const vector<double>& next, const Tip& B, int keepA = 0, int keepB = 0) const {
        const int la = length(c.a), lb = length(c.b), reach = law.learned.reach;
        c.lo = -std::min(reach, std::min(la, lb));
        const int hi = reach;
        const double rho = std::min(density(c.a), density(c.b)), prior = std::log(1.0 / (2.0 * reach + 1));
        c.curve.assign(static_cast<size_t>(hi - c.lo + 1), kNever);
        c.total = c.linksOnly = c.lettersOnly = kNever;
        vector<const Tie*> ties;
        for (const Tie& t : c.ties) if (t.ya > keepA && t.yb > keepB) ties.push_back(&t);
        double top = kNever, mu0 = 0, mu1 = 0;
        vector<double> weak;
        // The reads that hang over an end can come from another place that shares it. Then only the written letters can say something.
        const Tip bareA = bare(c.a), bareB = bare(c.b);
        const vector<double> bareNext = surprise(bareA);
        const double foreign = std::log(copies.share[c.crowded]), own = std::log(1 - copies.share[c.crowded]);
        c.bare = false;
        const vector<double> byTips = matches(A, next, B, c.lo, hi);
        vector<double> byText = matches(bareA, bareNext, bareB, c.lo, hi);
        for (int d = c.lo; d < 0; ++d)                                // two texts that differ here and there are two copies, not one place
            if (byText[static_cast<size_t>(d - c.lo)] > 0 && differ(bareA, bareB, d)) byText[static_cast<size_t>(d - c.lo)] = kNever;
        for (int d = c.lo; d <= hi; ++d) {
            const int k = (d - c.lo) & 15;
            if (k == 0) { mu0 = d == c.lo ? expected(la, lb, d, rho) : mu1; mu1 = expected(la, lb, d + 16, rho); }
            const double drawn = own + byTips[static_cast<size_t>(d - c.lo)], written = foreign + byText[static_cast<size_t>(d - c.lo)], m = logSum(drawn, written);
            if (m < kNever / 2) continue;
            const double mu = mu0 + (mu1 - mu0) * k / 16.0;
            double strong = 0;
            int n = 0;
            weak.clear();
            for (const Tie* t : ties) {
                const double r = t->odds * law.length(t->xa + t->xb + d, t->spread);
                if (r > 1e4) { strong += std::log(r); ++n; }
                else if (r > 1e-3) weak.push_back(r);
            }
            // the share of molecules that this place lets through is not known
            double sum = kNever;
            constexpr int kSteps = 10;
            for (int i = 0; i < kSteps; ++i) {
                const double t = (i + 0.5) / kSteps;
                double l = strong + n * std::log(t) - t * mu;
                for (const double r : weak) l += std::log1p(t * r);
                sum = logSum(sum, l);
            }
            sum += prior - std::log(double(kSteps));
            c.linksOnly = logSum(c.linksOnly, sum);
            c.curve[static_cast<size_t>(d - c.lo)] = sum + m;
            c.total = logSum(c.total, sum + m);
            c.lettersOnly = logSum(c.lettersOnly, prior + m);
            if (sum + m > top) { top = sum + m; c.mode = d; c.expected = mu; c.bare = written > drawn; }
        }
        if (top <= kNever) return;
        double m1 = 0, m2 = 0, run = 0;
        c.below.assign(c.curve.size(), 0);
        for (size_t i = 0; i < c.curve.size(); ++i) {
            const double p = c.curve[i] <= kNever ? 0 : std::exp(c.curve[i] - c.total), d = c.lo + static_cast<double>(i);
            m1 += p * d;
            m2 += p * d * d;
            run += p;
            c.below[i] = run;
        }
        c.mean = m1;
        c.spread = std::sqrt(std::max(0.0, m2 - m1 * m1));
        c.pMode = std::exp(top - c.total);
        c.overlapOdds = match(A, next, B, c.mode, &c.overlap);
        // Any end could follow an end, and as many could look as if they did because they hold a copy: letters alone prove nothing.
        const double any = std::log(static_cast<double>(std::max(2, ends()))), x = c.total - any, y = c.lettersOnly - any;
        c.real = std::exp(x - logSum(x, logSum(0, y)));
        c.good = 0;
        for (const Tie* t : ties) c.good += t->odds * law.length(t->xa + t->xb + c.mode, t->spread) > 1;
    }

    vector<Claim> claims() const {
        std::map<std::pair<int, int>, vector<Tie>> by;
        for (uint32_t k = 0; k < mols.size(); ++k) {
            const Mol& m = mols[k];
            if (m.at[0].empty() || m.at[1].empty()) continue;
            vector<Stand> x[2];
            bool between = false;
            for (int a = 0; a < 2; ++a) for (const Spot& p : m.at[a]) x[a].push_back(stand(p, m.length[a]));
            for (const Stand& p : x[0]) for (const Stand& q : x[1]) between = between || (p.chain >= 0 && q.chain >= 0 && p.chain != q.chain);
            if (!between) continue;
            double all = 0;
            for (size_t i = 0; i < x[0].size(); ++i)
                for (size_t j = 0; j < x[1].size(); ++j) all += m.at[0][i].w * m.at[1][j].w * together(x[0][i], x[1][j], m.length[0], m.length[1]);
            for (size_t i = 0; i < x[0].size(); ++i)
                for (size_t j = 0; j < x[1].size(); ++j) {
                    const Stand &p = x[0][i], &q = x[1][j];
                    if (p.chain < 0 || q.chain < 0 || p.chain == q.chain || finished(p.chain) || finished(q.chain)) continue;
                    const int a = 2 * p.chain + !p.rev, b = 2 * q.chain + !q.rev, la = length(a), lb = length(b);
                    Tie t;
                    t.mol = k;
                    t.spot[0] = static_cast<uint8_t>(i);
                    t.spot[1] = static_cast<uint8_t>(j);
                    t.xa = p.rev ? p.pos + m.length[0] : la - p.pos;
                    t.xb = q.rev ? q.pos + m.length[1] : lb - q.pos;
                    t.ya = p.rev ? p.to : la - p.from;
                    t.yb = q.rev ? q.to : lb - q.from;
                    if (t.xa <= 0 || t.xb <= 0 || t.xa + t.xb > law.size() + law.learned.reach) continue;
                    t.plain = m.at[0][i].w * m.at[1][j].w / all;      // as if there were no hidden copies
                    t.odds = m.at[0][i].w * m.at[1][j].w / (all + m.at[0][i].w * m.at[1][j].w * hidden(m, static_cast<int>(i), static_cast<int>(j)));
                    const double va = p.rev ? p.before : seatEnd(p.chain) - p.before, vb = q.rev ? q.before : seatEnd(q.chain) - q.before;
                    t.spread = std::sqrt(std::max(0.0, va) + std::max(0.0, vb));
                    if (a > b) { std::swap(t.xa, t.xb); std::swap(t.ya, t.yb); }
                    by[{std::min(a, b), std::max(a, b)}].push_back(t);
                }
        }
        vector<Claim> out;
        for (auto& x : by) {
            Claim c;
            c.a = x.first.first;
            c.b = x.first.second;
            c.ties = std::move(x.second);
            const int n = law.learned.reach;                          // which of the two comes first is a matter of their letters, not of the order of the file
            if (outward(c.b, std::min(n, length(c.b))) < outward(c.a, std::min(n, length(c.a)))) {
                std::swap(c.a, c.b);
                for (Tie& t : c.ties) { std::swap(t.xa, t.xb); std::swap(t.ya, t.yb); }
            }
            out.push_back(std::move(c));
        }
        parallel(out.size(), threads, [&](size_t i) { ask(out[i]); if (out[i].real > barRisk()) compare(out[i]); });
        return out;
    }
    bool finished(int chain) const { return s.contigs[chains[chain].items[0].contig].closed; }   // a circle or the spike-in: no ends
    double seatEnd(int chain) const { return seat[chains[chain].items.back().contig].before; }
    vector<std::pair<uint32_t, uint8_t>> both(int a, int b) const {   // reads that stand in both tips
        vector<std::pair<uint32_t, uint8_t>> x, y, z;
        for (const Laid& r : tips[a].reads) x.push_back({r.mol, r.mate});
        for (const Laid& r : tips[b].reads) y.push_back({r.mol, r.mate});
        ::steady::sort(x.begin(), x.end());
        ::steady::sort(y.begin(), y.end());
        std::set_intersection(x.begin(), x.end(), y.begin(), y.end(), std::back_inserter(z));
        return z;
    }
    void ask(Claim& c, int keepA = 0, int keepB = 0) const {
        const vector<double> next = surprise(tips[c.a]);
        const auto z = both(c.a, c.b);
        if (z.empty()) weigh(c, tips[c.a], next, tips[c.b], keepA, keepB);
        else weigh(c, tips[c.a], next, without(c.b, z), keepA, keepB);
    }

    // ---- the place itself, or a copy of it? ----
    void compare(Claim& c) const {
        std::map<std::pair<int, int>, std::array<double, 4>> column[2];   // by contig and place: ln of the calls under each letter
        for (const Tie& t : c.ties) {
            if (t.plain * law.length(t.xa + t.xb + c.mode, t.spread) <= 1) continue;
            const Mol& m = mols[t.mol];
            for (int k = 0; k < 2; ++k) {
                const Spot& x = m.at[k][t.spot[k]];
                const uint8_t* raw = s.reads.raw(m.id, k);
                if (!raw) continue;
                const string& text = s.contigs[x.contig].seq;
                const Letters r{raw, m.length[k], x.rev};
                const Stand p = stand(x, m.length[k]);
                const int side = 2 * p.chain + !p.rev == c.a ? 0 : 1;
                for (int i = std::max(0, -x.pos); i < r.n && x.pos + i < static_cast<int>(text.size()); ++i) {
                    const int b = r.base(i);
                    if (b > 3 || code(text[x.pos + i]) > 3) continue;
                    auto& l = column[side][{x.contig, x.pos + i}];
                    for (int z = 0; z < 4; ++z) l[z] += z == b ? law.ok[r.quality(i)] : law.bad[r.quality(i)];
                }
            }
        }
        for (int k = 0; k < 2; ++k) {
            c.side[k] = Unlike();
            for (const auto& y : column[k]) {
                const int w = code(s.contigs[y.first.first].seq[y.first.second]);
                double other = kNever;
                for (int z = 0; z < 4; ++z) if (z != w) other = logSum(other, y.second[z]);
                add(c.side[k], other - std::log(3.0) - y.second[w]);
            }
        }
        c.side[2] = Unlike();
        if (c.bare) return;
        const Tip &A = tips[c.a], &B = tips[c.b];
        for (int x = std::max(-A.in, c.mode - B.out); x < std::min(A.out, c.mode + B.in); ++x) {
            const auto &p = A.at(x).p, &q = B.at(c.mode - 1 - x).p;
            const double same = p[0] * q[3] + p[1] * q[2] + p[2] * q[1] + p[3] * q[0];
            add(c.side[2], std::log((1 - same) / 3) - std::log(same));
        }
    }
    static void add(Unlike& u, double odd) { if (odd < -5) ++u.same; else u.odd.push_back(odd); }
    // ln odds of the letters of a copy that differs in the share u of its letters against those of the place itself
    double letters(const Unlike& x, double u) const {
        double l = x.same * std::log((1 - u) / (1 - copies.own));
        for (const double r : x.odd) {
            const double e = std::exp(std::min(r, 600.0));
            l += std::log((1 - u + u * e) / (1 - copies.own + copies.own * e));
        }
        return l;
    }
    // A copy: the molecules come from a place that looks like the end of a, or from one that looks like the end of b.
    // part[2 * k + side]: ln odds for the k-th kind of copy.
    double copied(const Claim& c, std::array<double, 2 * kKinds>* part = nullptr, int first = 0) const {
        double l = kNever;
        if (part) part->fill(kNever);
        for (int k = first; k < kKinds; ++k) {
            const double both = std::log(copies.share[c.crowded] / (1 - copies.share[c.crowded])) + std::log(copies.kind[k] / 2) + letters(c.side[2], copies.unlike(k));
            for (int i = 0; i < 2; ++i) {
                const double x = both + letters(c.side[i], copies.unlike(k));
                if (part) (*part)[2 * k + i] = x;
                l = logSum(l, x);
            }
        }
        if (part) for (double& x : *part) x = std::exp(x - logSum(0, l));
        return l > 600 ? 1 : std::exp(l) / (1 + std::exp(l));
    }
    void crowds(vector<Claim>& all) const {
        vector<int> n(static_cast<size_t>(ends()), 0);
        for (const Claim& c : all) if (c.real > 0.5) { ++n[c.a]; ++n[c.b]; }
        for (Claim& c : all) c.crowded = n[c.a] - (c.real > 0.5) > 0 || n[c.b] - (c.real > 0.5) > 0;
    }
    void learnCopies(const vector<Claim>& all) {
        for (int turn = 0; turn < 30; ++turn) {
            double n[2] = {0, 0}, copy[2] = {0, 0}, columns = 0, other = 0;
            std::array<double, kKinds> kind{};
            for (const Claim& c : all) {
                if (c.real <= 0.5) continue;
                std::array<double, 2 * kKinds> part;
                const double p = copied(c, &part, 1);
                ++n[c.crowded];
                copy[c.crowded] += p;
                for (int k = 0; k < kKinds; ++k) kind[k] += part[2 * k] + part[2 * k + 1];
                for (const Unlike& u : c.side) {
                    columns += (1 - p) * u.columns();
                    for (const double r : u.odd) { const double e = std::exp(std::min(r, 600.0)); other += (1 - p) * copies.own * e / (1 - copies.own + copies.own * e); }
                }
            }
            for (int k = 0; k < 2; ++k) copies.share[k] = certainty::shrink(copy[k], n[k], 0.02, 10);
            copies.own = std::min(copies.unlike(0) / 4, certainty::shrink(other, columns, law.learned.error, 100));
            for (int k = 1; k < kKinds; ++k) copies.kind[k] = (kind[k] + 1) / (copy[0] + copy[1] + kKinds - 1);
        }
    }
    // Odds that a single read stands in a copy of the place instead, by kind.
    void single(const Mol& m, int mate, const Spot& x, double* l) const {
        const uint8_t* raw = s.reads.raw(m.id, mate);
        for (int k = 0; k < kKinds; ++k) l[k] = 0;
        if (!raw || x.contig >= contigs()) return;
        const string& text = s.contigs[x.contig].seq;
        const Letters r{raw, m.length[mate], x.rev};
        Unlike u;
        for (int i = std::max(0, -x.pos); i < r.n && x.pos + i < static_cast<int>(text.size()); ++i) {
            const int b = r.base(i), w = code(text[x.pos + i]), q = r.quality(i);
            if (b > 3 || w > 3) continue;
            add(u, b == w ? law.bad[q] - law.ok[q] : logSum(law.ok[q], law.bad[q] + std::log(2.0)) - std::log(3.0) - law.bad[q]);
        }
        for (int k = 0; k < kKinds; ++k) l[k] = letters(u, copies.unlike(k));
    }
    // Density of a molecule of which one mate stands in a copy of the place where it was laid, a copy that is not in the assembly.
    double hidden(const Mol& m, int i, int j) const {
        double x[2][kKinds], sum = 0;
        single(m, 0, m.at[0][i], x[0]);
        single(m, 1, m.at[1][j], x[1]);
        for (int k = 0; k < kKinds; ++k) sum += copies.kind[k] / 2 * (std::exp(std::min(600.0, x[0][k])) + std::exp(std::min(600.0, x[1][k])));
        return copies.share[0] / law.learned.ends * law.typical * sum;
    }

    struct Around { double depth = 0, var = 0; };                      // what stands beside a contig, and how sure its depth is (ln)
    // ln odds that contig c stands for several places, next to contigs of this depth
    double several(int c, const Around& neighbours) const {
        if (repeat[c] <= kNever) return kNever;
        const double l = repeat[c] + twice(c, neighbours);
        return shortLinked[c] ? std::max(0.0, l) : l;
    }
    // the same for a whole chain, next to end `partner`: as sure as its surest contig
    double severalAll(int chain, int partner) const {
        double odds = 1e300;
        for (const Item& k : chains[chain].items) odds = std::min(odds, several(k.contig, beside(firstItem(partner))));
        return odds;
    }
    int firstItem(int e, int k = 0) const {                           // the k-th contig of a chain, seen from its end e
        const auto& i = chains[e >> 1].items;
        return i[(e & 1) ? i.size() - 1 - static_cast<size_t>(k) : static_cast<size_t>(k)].contig;
    }
    // The probability that end e of claim c belongs to a stretch that stands for several places, so that what lies behind this copy is not
    // what lies before that one. Only a molecule that reaches over the stretch rules it out; that none does although some should makes it likelier.
    double otherCopy(const Claim& c, int e) const {
        const Chain& h = chains[e >> 1];
        const int other = e == c.a ? c.b : c.a, n = length(e), lb = length(other), d = c.mode;
        const double rho = std::min(density(c.a), density(c.b)), full = expected(n, lb, d, rho);
        // `odds` that the last y letters are such a stretch
        auto over = [&](double odds, int y) {
            const double near = expected(std::min(n, y), lb, d, rho);
            int in = 0;
            vector<double> beyond;
            for (const Tie& t : c.ties) {
                const double r = t.odds * law.length(t.xa + t.xb + d, t.spread);
                if (r <= 1) continue;
                if ((e == c.a ? t.ya : t.yb) > y + kTell) beyond.push_back(r);
                else ++in;
            }
            double all = kNever, seen = kNever;
            for (int k = 0; k < 10; ++k) {
                const double t = (k + 0.5) / 10, l = in * std::log(t) - t * near;
                double m = l - t * std::max(0.0, full - near);
                for (const double r : beyond) m += std::log1p(t * r);
                all = logSum(all, l);
                seen = logSum(seen, m);
            }
            return odds - (seen - all);
        };
        const double least = -2 * std::log(kPrice);                   // below this nothing can come of it
        double odds = 1e300, worst = kNever, inner = kNever;
        for (size_t j = 0; j + 1 < h.items.size(); ++j) {
            const Item& i = h.items[(e & 1) ? h.items.size() - 1 - j : j];
            odds = std::min(odds, several(i.contig, beside(firstItem(other), firstItem(e, static_cast<int>(j) + 1))));
            if (odds < least) break;
            worst = std::max(worst, over(odds, std::max(1, (e & 1) ? n - i.at : i.at + static_cast<int>(s.contigs[i.contig].seq.size()))));
        }
        const vector<double>& tail = tails[static_cast<size_t>(contigEnd(e))];
        for (size_t m = 0; m < tail.size(); ++m) if (tail[m] > least) inner = logSum(inner, over(tail[m], static_cast<int>(m + 1) * endstate::kWindow));
        worst = std::max(worst, inner);
        return worst > 500 ? 1 : std::exp(worst) / (1 + std::exp(worst));
    }

    // Can y stand behind x, both seen from the same end?
    bool behind(const Claim& x, const Claim& y, int xChain) const {
        const int n = static_cast<int>(chains[xChain].text.size()) - s.overlap;
        double p = 0, last = 0;
        for (size_t i = 0; i < x.below.size(); ++i) {
            const double px = x.below[i] - last;
            last = x.below[i];
            if (px <= 0) continue;
            const long k = x.lo + static_cast<long>(i) + n - 1 - y.lo;    // y stands nearer than x lets it
            p += px * (1 - (k < 0 ? 0 : k >= static_cast<long>(y.below.size()) ? 1 : y.below[static_cast<size_t>(k)]));
        }
        return p > barRisk();
    }

    // ---- contigs that stand for more than one place ----
    // What depth says: how the average over m windows at a contig end scatters around the depth of the whole contig (ln; mean and variance).
    struct Depths { vector<double> mean, var, inside; double usual = 0; } depths;   // inside: the variance away from the ends
    vector<double> depthOf;                      // by contig
    vector<char> shortLinked;                    // the graph goes on at both ends, and molecules reach over it: nothing but such molecules counts
    vector<double> repeat;                       // ln odds that the contig stands for several places, but for its depth
    vector<vector<double>> tails;                // by contig end: ln odds that its last 1, 2, .. windows do
    static double average(const vector<float>& d, size_t from, size_t to) {
        double sum = 0;
        for (size_t i = from; i < to; ++i) sum += d[i];
        return to > from ? sum / static_cast<double>(to - from) : 0;
    }
    size_t span(int c) const { return std::min(depths.mean.size(), std::max<size_t>(1, s.contigs[c].depth[0].size())) - 1; }
    Around beside(int c) const { return {depthOf[c], depths.var[span(c)]}; }
    Around beside(int c, int d) const { return {(depthOf[c] + depthOf[d]) / 2, (depths.var[span(c)] + depths.var[span(d)]) / 4}; }
    // ln odds of twice (or more) the depth against the same depth, by the ln of their ratio
    static double doubled(double x, double var) {
        const double left = std::max(0.0, std::log(2.0) - x);
        return (std::max(0.0, x) * std::max(0.0, x) - left * left) / (2 * var);
    }
    double twice(int c, const Around& n) const {
        return doubled(std::log(std::max(depthOf[c], 0.1) / std::max(n.depth, 0.1)) - depths.mean[span(c)], depths.var[span(c)] + n.var);
    }
    void repeats() {
        depthOf.assign(s.contigs.size(), 0);
        vector<std::pair<double, double>> all;
        double letters = 0;
        for (int c = 0; c < contigs(); ++c) {
            depthOf[c] = average(s.contigs[c].depth[0], 0, s.contigs[c].depth[0].size());
            all.push_back({depthOf[c], static_cast<double>(s.contigs[c].seq.size())});
            letters += all.back().second;
        }
        ::steady::sort(all.begin(), all.end());
        double run = 0;
        for (const auto& x : all) { run += x.second; if (run >= letters / 2) { depths.usual = x.first; break; } }
        const size_t most = static_cast<size_t>(8 * law.learned.reach / endstate::kWindow + 1);
        for (size_t m = 1; m <= most; ++m) {
            // Every stretch of m windows inside long contigs shows the scatter; those at their ends, where the depth is often another one,
            // correct it as far as there are enough of them.
            double blocks = 0, inside = 0, n = 0, sum = 0, square = 0;
            for (int c = 0; c < contigs(); ++c) {
                const auto& d = s.contigs[c].depth;
                const size_t windows = d[0].size();
                if (windows < 4 * m || windows < most) continue;
                const double whole = average(d[0], 0, windows) * static_cast<double>(windows);
                auto against = [&](const vector<float>& v, size_t from) {
                    const double here = average(v, from, from + m);
                    return std::log(std::max(0.1, here) / std::max(0.1, (whole - here * static_cast<double>(m)) / static_cast<double>(windows - m)));
                };
                for (size_t from = 0; from + m <= windows; from += m) { const double x = against(d[0], from); ++blocks; inside += x * x; }
                for (int side = 0; side < 2; ++side) { const double x = against(d[side], 0); ++n; sum += x; square += x * x; }
            }
            const double var = (inside + 1) / (blocks + 1), mean = sum / (n + 1);
            depths.mean.push_back(mean);
            depths.inside.push_back(var);
            depths.var.push_back((square - 2 * mean * sum + n * mean * mean + mean * mean + var) / (n + 1));
        }
        vector<int> kind(s.contigs.size(), -1);
        for (int c = 0; c < contigs(); ++c) {
            if (s.contigs[c].closed) continue;
            int open = 0;
            for (int side = 0; side < 2; ++side) { const State::Exit x = s.exit(2 * c + side); open += x.seg < 0 || s.out[x.seg].empty(); }
            kind[c] = open + (static_cast<int>(s.contigs[c].seq.size()) < law.learned.reach ? 0 : 3);
        }
        std::array<double, 6> share;
        share.fill(0.05);
        for (int turn = 0; turn < 50; ++turn) {
            std::array<double, 6> n{}, sum{};
            for (int c = 0; c < contigs(); ++c) if (kind[c] >= 0) { ++n[kind[c]]; const double l = std::log(share[kind[c]] / (1 - share[kind[c]])) + twice(c, Around{depths.usual, 0}); sum[kind[c]] += l > 500 ? 1 : std::exp(l) / (1 + std::exp(l)); }
            for (int k = 0; k < 6; ++k) share[k] = certainty::shrink(sum[k], n[k], 0.05, 1);
        }
        for (int k = 0; k < 6; ++k) law.learned.several[k / 3][k % 3] = share[k];
        law.learned.depth = depths.usual;
        law.learned.scatter[0] = std::sqrt(depths.var.front());
        law.learned.scatter[1] = std::sqrt(depths.var.back());
        for (int c = 0; c < contigs(); ++c) shortLinked.push_back(kind[c] == 0);
        // The same for the last m windows at an end, against the rest of the contig: the contig runs into a repeat. Ends are often thin; one
        // that is not is no repeat for that, so that the scatter inside contigs is the measure.
        tails.assign(2 * s.contigs.size(), {});
        for (int e = 0; e < static_cast<int>(tails.size()); ++e) {
            const auto& d = s.contigs[e >> 1].depth[e & 1];
            if (s.contigs[e >> 1].closed) continue;
            for (size_t m = 1; m <= depths.mean.size() && 2 * m <= d.size(); ++m) {
                const double x = std::log(std::max(0.1, average(d, 0, m)) / std::max(0.1, average(d, m, d.size())));
                tails[static_cast<size_t>(e)].push_back(doubled(x, depths.inside[m - 1] + depths.inside[std::min(depths.inside.size(), d.size() - m) - 1]));
            }
        }
        // Their share: the ends of which the depth says so 100 : 1. Only an end for which a repeat is likelier than none is asked about it:
        // the bare share of such ends is more than the risk of a join may be, and would leave every thin place open.
        double ends = 0, sure = 0;
        for (const auto& t : tails) {
            if (t.empty()) continue;
            ++ends;
            sure += *std::max_element(t.begin(), t.end()) - std::log(static_cast<double>(t.size())) > std::log(kPrice);
        }
        const double tail = certainty::shrink(sure, ends, 0.05, 1);
        for (auto& t : tails) {
            double all = kNever;
            for (double& x : t) all = logSum(all, x += std::log(tail / (1 - tail)) - std::log(static_cast<double>(t.size())));
            if (all < 0) t.clear();
        }
        law.learned.tails = tail;
        repeat.assign(s.contigs.size(), kNever);
        for (int c = 0; c < contigs(); ++c) if (kind[c] >= 0) repeat[c] = std::log(share[kind[c]] / (1 - share[kind[c]]));
    }

    void start() {
        repeats();
        for (int c = 0; c < contigs(); ++c) {
            Chain h;
            h.items.push_back({c, false, 0, 0});
            h.text = s.contigs[c].seq;
            chains.push_back(std::move(h));
        }
        tips.assign(static_cast<size_t>(ends()), {});
        fresh.assign(static_cast<size_t>(ends()), 1);
    }
    // The written letters between two ends that are one claim, and what they cost of the ends.
    void lay(const Claim& c, Pairing& j) const {
        const Tip &A = tips[c.a], &B = tips[c.b];
        j.a = c.a;
        j.b = c.b;
        j.p = c.p;
        j.molecules = c.good;
        j.pGap = c.pMode * (1 - std::min(1.0, A.risk + B.risk));
        j.exact = j.pGap >= 1 - barRisk();
        j.spread = j.exact ? 0 : c.spread;
        if (c.bare && j.exact && c.mode < 0) {                         // the written letters of both, once
            j.distance = c.mode;
            int unlike = 0;
            const string x = outward(c.a, -c.mode), y = rc(outward(c.b, -c.mode));
            for (size_t i = 0; i < x.size(); ++i) {
                j.text += x[i] == y[i] ? x[i] : 'N';
                unlike += x[i] != y[i];
            }
            if (!unlike) j.text.clear();
            j.trimA = unlike ? -c.mode : 0;
            j.trimB = -c.mode;
            return;
        }
        if (!j.exact || c.bare) {
            j.exact = false;
            double run = 0;
            for (size_t i = 0; i < c.below.size() && run < 0.5; ++i) { run = c.below[i]; j.distance = c.lo + static_cast<int>(i); }
            const string left = c.bare ? "" : proven(A), right = c.bare ? "" : rc(proven(B));
            const int open = std::max(kOpenRun, j.distance - static_cast<int>(left.size() + right.size()));
            j.text = left + string(static_cast<size_t>(open), 'N') + right;
            return;
        }
        // all reads of both tips on the places of the first one
        j.distance = c.mode;
        const int d = c.mode, side = std::min(s.lib.readMax, std::min(length(c.a), length(c.b)));
        const int lo = std::max(-length(c.a), std::min(0, d) - side), hi = std::min(d + length(c.b), std::max(0, d) + side);
        Tip frame;
        frame.in = -lo;
        vector<vector<Observation>> seen(static_cast<size_t>(hi - lo));
        std::set<std::pair<uint32_t, uint8_t>> done;
        for (const Laid& r : A.reads) if (done.insert({r.mol, r.mate}).second) observe(frame, seen, r);
        for (Laid r : B.reads) {
            r.at = d - r.at - mols[r.mol].length[r.mate];
            r.turned = !r.turned;
            if (done.insert({r.mol, r.mate}).second) observe(frame, seen, r);
        }
        const string left = outward(c.a, -lo), right = rc(outward(c.b, hi - d));   // left ends at place 0, right begins at d
        string all;
        int first = 0, last = d;                                      // the text replaces [first, 0) of a and [d, last) of b
        if (d < 0) { first = d; last = 0; }
        for (int x = lo; x < hi; ++x) {
            const size_t i = static_cast<size_t>(x - lo);
            const int u = x < 0 ? code(left[i]) : 4, v = x >= d ? code(right[static_cast<size_t>(x - d)]) : 4;
            Column k = judge(seen[i], u < 4 ? u : v);
            if (u < 4 && v < 4 && u != v) k = judge(seen[i], 4);
            const int best = static_cast<int>(std::max_element(k.p.begin(), k.p.end()) - k.p.begin());
            const bool sure = k.p[static_cast<size_t>(best)] >= 1 - kRisk;
            const bool clash = u < 4 && v < 4 && u != v;
            const int had = clash ? 4 : u < 4 ? u : v;
            if (had == 4 || (sure && best != had)) {
                all += sure ? "ACGT"[best] : 'N';
                if (x < 0) first = std::min(first, x);
                if (x >= d) last = std::max(last, x + 1);
            } else all += "ACGT"[had];
        }
        j.text = all.substr(static_cast<size_t>(first - lo), static_cast<size_t>(last - first));
        j.trimA = -std::min(0, first);
        j.trimB = std::max(d, last) - d;
    }
    string outward(int e, int n) const {                              // the last n letters of a chain end, read outwards
        const string& t = chains[e >> 1].text;
        return (e & 1) ? t.substr(t.size() - static_cast<size_t>(n)) : rc(t.substr(0, static_cast<size_t>(n)));
    }
    string proven(const Tip& t) const {
        string x;
        size_t good = 0;
        for (int i = 0; i < t.out; ++i) {
            const int b = t.best(i);
            const bool sure = t.at(i).p[static_cast<size_t>(b)] >= 1 - kRisk;
            x += sure ? "ACGT"[b] : 'N';
            if (sure) good = x.size();
        }
        x.resize(good);
        return x;
    }

    int contigEnd(int e) const {
        const auto& i = chains[e >> 1].items;
        const Item& x = (e & 1) ? i.back() : i.front();
        return 2 * x.contig + (((e & 1) != 0) != x.turned);
    }
    int outermost(int e) const { return s.length(contigEnd(e)); }

    // ---- the verdict on one claim ----
    // The probability that the two are neighbours. at[e]: claims at end e.
    double decide(const vector<Claim>& all, const vector<vector<uint32_t>>& at, Claim& c) const {
        c.repeat = 1 - (1 - otherCopy(c, c.a)) * (1 - otherCopy(c, c.b));
        // Which copy of the one goes with which copy of the other, if both stand for several places?
        c.both = 1 / (1 + std::exp(-std::min(severalAll(c.a >> 1, c.b), severalAll(c.b >> 1, c.a))));
        const double sure = (1 - c.copy) * (1 - c.repeat) * (1 - c.both);
        c.p = c.real * sure;
        c.beyond = c.good;
        // Other claims at the two ends that cannot be true together with this one.
        vector<const Claim*> rivals[2];
        for (int k = 0; k < 2; ++k) {
            const int e = k ? c.b : c.a, partner = k ? c.a : c.b;
            for (const uint32_t y : at[e]) {
                const Claim& r = all[y];
                const int other = r.a == e ? r.b : r.a;
                if (&r == &c || ((other >> 1) != (partner >> 1) && (behind(c, r, partner >> 1) || behind(r, c, other >> 1)))) continue;
                rivals[k].push_back(&r);
                c.p *= 1 - r.real;
            }
        }
        c.rivals = static_cast<int>(rivals[0].size() + rivals[1].size());
        if (c.p > 1 - barRisk() || c.real * sure <= 1 - barRisk()) return c.p;
        // They can be copies of a stretch that ends before the innermost of their molecules, and only what reaches further in speaks for
        // this claim. How likely is it that none of theirs did although the stretch goes on?
        int keep[2] = {0, 0};
        double ends = 1;
        for (int k = 0; k < 2; ++k) {
            const int e = k ? c.b : c.a;
            for (const Claim* r : rivals[k]) for (const Tie& t : r->ties) keep[k] = std::max(keep[k], r->a == e ? t.ya : t.yb);
            double missed = 1;
            for (const Claim* r : rivals[k]) {
                const int d = static_cast<int>(std::lround(r->mean)), n = length(r->a == e ? r->b : r->a);
                const double full = expected(length(e), n, d, 1), near = expected(keep[k], n, d, 1);
                missed *= full > 0 ? std::pow(std::min(1.0, near / full), std::max(1, r->good)) : 1;
            }
            if (!rivals[k].empty()) { ends *= 1 - missed; keep[k] += kTell; }
        }
        Claim rest = c;
        ask(rest, keep[0], keep[1]);
        c.beyond = 0;
        for (const Tie& t : rest.ties) c.beyond += t.ya > keep[0] && t.yb > keep[1];
        if (c.beyond > 0) c.p = std::max(c.p, rest.real * sure * ends);
        return c.p;
    }
    static string reason(const Claim& c) {
        if (c.real <= 1 - barRisk()) return "too few molecules";
        if (c.copy >= barRisk()) return "letters of a copy";
        if (c.repeat >= barRisk()) return "a repeat on the way";
        if (c.both >= barRisk()) return "both can stand for several places";
        return c.rivals ? "other neighbours" : "not sure enough";
    }
    void note(const Claim& c, int number, const string& why) {
        Place x;
        x.a = contigEnd(c.a);
        x.b = contigEnd(c.b);
        if (x.a > x.b) std::swap(x.a, x.b);
        x.round = number;
        x.molecules = static_cast<int>(c.ties.size());
        x.good = c.good;
        x.expected = c.expected;
        x.odds = c.total;
        x.byMolecules = c.total - c.lettersOnly;
        x.distance = c.pMode >= 1 - barRisk() ? c.mode : c.mean;
        x.spread = c.spread;
        x.pDistance = c.pMode;
        x.written = c.bare;
        x.rivals = c.rivals;
        x.beyond = c.beyond;
        x.copy = c.copy;
        x.repeat = c.repeat;
        x.both = c.both;
        x.p = c.p;
        x.why = why;
        asked[{x.a, x.b}] = x;
    }

    size_t round(int number);
    void merge(const vector<Pairing>& made);
    Plan run();
};

// Joins chains; the chains of the next round are ordered by their first contig.
void Solver::merge(const vector<Pairing>& made) {
    vector<int> to(static_cast<size_t>(ends()), -1), by(static_cast<size_t>(ends()), -1);
    for (size_t i = 0; i < made.size(); ++i) { to[made[i].a] = made[i].b; to[made[i].b] = made[i].a; by[made[i].a] = by[made[i].b] = static_cast<int>(i); }
    vector<Chain> now;
    vector<Tip> tip;
    vector<char> again;
    vector<char> used(chains.size(), 0);
    for (size_t c = 0; c < chains.size(); ++c) {
        if (used[c]) continue;
        int e = static_cast<int>(2 * c);                              // walk to the left end of the row
        while (to[e] >= 0) e = to[e] ^ 1;
        Chain row;
        bool alone = to[e ^ 1] < 0;
        for (int in = e;;) {
            const Chain& x = chains[in >> 1];
            used[in >> 1] = 1;
            const bool turned = in & 1;
            const int n = static_cast<int>(x.text.size());
            const int base = static_cast<int>(row.text.size()), cut = row.items.empty() ? 0 : by[in] >= 0 ? (made[by[in]].a == in ? made[by[in]].trimA : made[by[in]].trimB) : 0;
            const string t = turned ? rc(x.text) : x.text;
            row.text += t.substr(static_cast<size_t>(cut));
            double spread = row.items.empty() ? 0 : made[by[in]].spread;
            vector<Item> items = x.items;
            if (turned) {
                std::reverse(items.begin(), items.end());
                for (size_t i = 0; i < items.size(); ++i) {
                    items[i].at = n - items[i].at - static_cast<int>(s.contigs[items[i].contig].seq.size());
                    items[i].turned = !items[i].turned;
                }
                for (size_t i = items.size(); i-- > 1;) items[i].spread = items[i - 1].spread;
            }
            items[0].spread = spread;
            for (Item& i : items) { i.at += base - cut; row.items.push_back(i); }
            const int out = in ^ 1;
            if (to[out] < 0) break;
            const Pairing& j = made[by[out]];
            const bool forward = j.a == out;
            row.text.resize(row.text.size() - static_cast<size_t>(forward ? j.trimA : j.trimB));
            row.text += forward ? j.text : rc(j.text);
            in = to[out];
        }
        if (alone) { tip.push_back(std::move(tips[2 * c])); tip.push_back(std::move(tips[2 * c + 1])); }
        else { tip.emplace_back(); tip.emplace_back(); }
        again.push_back(!alone);
        again.push_back(!alone);
        now.push_back(std::move(row));
    }
    chains = std::move(now);
    tips = std::move(tip);
    fresh = std::move(again);
    seats();
}

size_t Solver::round(int number) {
    vector<int> todo;
    for (int e = 0; e < ends(); ++e) if (fresh[e] && !finished(e >> 1)) todo.push_back(e);
    parallel(todo.size(), threads, [&](size_t i) { draw(todo[i]); fresh[todo[i]] = 0; });
    vector<Claim> all = claims();
    crowds(all);
    if (number == 1) for (int turn = 0; turn < 2; ++turn) { learnCopies(all); all = claims(); crowds(all); }
    for (Claim& c : all) c.copy = copied(c);
    vector<vector<uint32_t>> at(static_cast<size_t>(ends()));
    for (uint32_t i = 0; i < all.size(); ++i) if (all[i].real > barRisk()) { at[all[i].a].push_back(i); at[all[i].b].push_back(i); }
    // The next contig behind every end: the nearest claim that is sure. Two ends that name each other are joined.
    vector<double> p(all.size(), 0);
    parallel(all.size(), threads, [&](size_t i) { if (all[i].real > barRisk()) p[i] = decide(all, at, all[i]); });
    vector<int> next(static_cast<size_t>(ends()), -1);
    for (int e = 0; e < ends(); ++e)
        for (const uint32_t i : at[e])
            if (p[i] > 1 - barRisk() && (next[e] < 0 || std::tie(all[i].mean, i) < std::tie(all[next[e]].mean, next[e]))) next[e] = static_cast<int>(i);
    vector<uint32_t> take;
    vector<string> why(all.size());
    for (uint32_t i = 0; i < all.size(); ++i) {
        if (p[i] <= 1 - barRisk()) why[i] = reason(all[i]);
        else if (next[all[i].a] != static_cast<int>(i) || next[all[i].b] != static_cast<int>(i)) why[i] = "another contig stands nearer";
        else take.push_back(i);
    }
    ::steady::sort(take.begin(), take.end(), [&](uint32_t x, uint32_t y) { return all[x].total != all[y].total ? all[x].total > all[y].total : x < y; });
    vector<int> up(chains.size());
    for (size_t i = 0; i < up.size(); ++i) up[i] = static_cast<int>(i);
    auto root = [&](int x) { while (up[x] != x) x = up[x] = up[up[x]]; return x; };
    vector<Pairing> made;
    vector<char> busy(chains.size(), 0);
    for (const uint32_t i : take) {
        const Claim& c = all[i];
        const int x = root(c.a >> 1), y = root(c.b >> 1);
        // a chain that may stand for several places gets one neighbour at a time: the other one has to be tied to that neighbour too
        const bool wait = (busy[c.a >> 1] && severalAll(c.a >> 1, c.b) > -std::log(bar())) || (busy[c.b >> 1] && severalAll(c.b >> 1, c.a) > -std::log(bar()));
        Pairing j;
        lay(c, j);
        j.round = number;
        if (x == y) why[i] = "would close a circle";
        else if (wait) why[i] = "waits for the other side";
        else if (j.trimA >= outermost(c.a) || j.trimB >= outermost(c.b)) why[i] = "nothing would be left of a contig";
        if (!why[i].empty()) continue;
        busy[c.a >> 1] = busy[c.b >> 1] = 1;
        up[x] = y;
        made.push_back(std::move(j));
    }
    for (size_t i = 0; i < all.size(); ++i) if (all[i].good > 0) note(all[i], number, why[i]);
    for (Pairing j : made) {
        j.a = contigEnd(j.a);
        j.b = contigEnd(j.b);
        plan.joins.push_back(std::move(j));
    }
    // The last round: what is not named, and would confirm another solver. Not where a sure neighbour stands nearer.
    if (made.empty())
        for (uint32_t i = 0; i < all.size(); ++i) {
            const Claim& c = all[i];
            if (p[i] <= 0.5 || p[i] > 1 - barRisk() || next[c.a] >= 0 || next[c.b] >= 0) continue;
            Pairing j;
            lay(c, j);
            if (!j.exact || j.trimA >= outermost(c.a) || j.trimB >= outermost(c.b)) continue;
            j.p = p[i];
            j.a = contigEnd(j.a);
            j.b = contigEnd(j.b);
            plan.leaning.push_back(std::move(j));
        }
    if (!made.empty()) merge(made);
    return made.size();
}

Plan Solver::run() {
    law.learn(s);
    judged.reset(new certainty::Judge(law.column));
    if (law.learned.molecules < kPrice) {
        plan.learned = law.learned;
        plan.idle = "too few pairs inside the longest contigs to learn from";
        return plan;
    }
    readMolecules();
    start();
    seats();
    strays();
    for (int number = 1; round(number) > 0; ++number) {}
    for (int k = 0; k < 2; ++k) law.learned.copies[k] = copies.share[k];
    law.learned.contigError = copies.own;
    plan.learned = law.learned;
    for (const auto& x : asked) plan.places.push_back(x.second);
    return plan;
}

}  // namespace

Decided solve(const State& s, int threads) {
    const Plan plan = Solver(s, threads).run();
    const Learned& l = plan.learned;
    Decided r;
    r.idle = plan.idle;
    r.log.push_back(say("learned molecules=%.0f median=%d reach=%d error=%.4g stray=%.3g (%.0f of %.0f) places=%.0f telling=%d ends=%.0f copies=%.3g,%.3g contig_error=%.3g depth=%.1f scatter=%.2f,%.2f"
                        " several_short=%.3g,%.3g,%.3g several_long=%.3g,%.3g,%.3g several_ends=%.3g", l.molecules, l.median, l.reach, l.error, l.stray, l.strays, l.strayOf, l.places, l.telling, l.ends, l.copies[0], l.copies[1],
                        l.contigError, l.depth, l.scatter[0], l.scatter[1], l.several[0][0], l.several[0][1], l.several[0][2], l.several[1][0], l.several[1][1], l.several[1][2], l.tails));
    std::set<std::pair<int, int>> exact;
    const auto written = [](const Pairing& j) {
        Join m;
        m.a = j.a;
        m.b = j.b;
        m.gap = j.distance;
        m.exact = j.exact;
        m.spread = j.spread;
        m.p = j.p;
        if (j.exact) { m.trimA = j.trimA; m.trimB = j.trimB; m.text = j.text; m.pGap = j.pGap; }
        return m;
    };
    for (const Pairing& j : plan.joins) {
        if (j.exact) exact.insert(std::minmax(j.a, j.b));
        (j.exact ? r.joins : r.links).push_back(written(j));
    }
    for (const Pairing& j : plan.leaning) r.leaning.push_back(written(j));
    for (const Place& x : plan.places)
        r.log.push_back(say("place a=%s b=%s round=%d molecules=%d good=%d expected=%.1f odds=%.1f without_letters=%.1f distance=%.0f spread=%.1f p_distance=%.4f hanging_reads=%s rivals=%d beyond=%d copy=%.2g repeat=%.2g both=%.2g p=%.6f",
                            s.endName(x.a).c_str(), s.endName(x.b).c_str(), x.round, x.molecules, x.good, x.expected, x.odds, x.byMolecules, x.distance, x.spread, x.pDistance, x.written ? "foreign" : "own", x.rivals, x.beyond, x.copy,
                            x.repeat, x.both, x.p) + " -> " + (!x.why.empty() ? "open: " + x.why : exact.count({x.a, x.b}) ? "joined" : "linked"));
    return r;
}

}  // namespace local
}  // namespace secondlayer
}  // namespace ts
