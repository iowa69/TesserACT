// See gene_model.h.
#include "gene_model.h"

#include <algorithm>
#include <cmath>
#include <utility>

#include "shares.h"
#include "steady_sort.h"

namespace ts {
namespace genes {

namespace {
// N between genes. Right: F places of the codon, E stop codon, B start codon. Left, as it is met from left to right: S the stop codon first, R, A the start codon.
enum : uint8_t { N, F1, F2, F3, E1, E2, E3, B1, B2, B3, R1, R2, R3, S1, S2, S3, A1, A2, A3 };
struct Edge { uint8_t from, to; };
constexpr Edge kEdges[] = {
    {N, N}, {N, B1}, {N, S1}, {B1, B2}, {B2, B3}, {B3, F1},
    {F1, F2}, {F1, F1}, {F1, F3}, {F2, F3}, {F2, F2}, {F2, F1}, {F3, F1}, {F3, E1}, {F3, F3}, {F3, F2}, {E1, E2}, {E2, E3},
    {E3, N}, {E3, F1}, {E3, F2}, {E3, F3}, {E3, B1}, {E3, B2}, {E3, S1}, {E3, R1}, {E3, R2}, {E3, R3},      // F1: the gene goes on; F2, B2: ATGA, TAATG
    {S1, S2}, {S2, S3}, {S3, R1}, {R1, R2}, {R1, R1}, {R1, R3}, {R2, R3}, {R2, R2}, {R2, R1}, {R3, R1}, {R3, A1}, {R3, S1}, {R3, R3}, {R3, R2},
    {R2, S1}, {R1, S1}, {A1, A2}, {A2, A3}, {A3, N}, {A3, B1}, {A3, S1}, {A2, S1}, {F3, S1}, {F2, S1}, {F1, S1}};
constexpr size_t kEdgeCount = sizeof(kEdges) / sizeof(kEdges[0]);
constexpr size_t kClasses = 7;                                    // N, F1 F2 F3, R1 R2 R3: the states whose letters are learned word by word
constexpr size_t kWords = size_t{1} << (2 * kOrder);
constexpr std::array<uint8_t, kClasses> kClassState{{N, F1, F2, F3, R1, R2, R3}};

// All steps of the chain at once, forwards and backwards; written out by the compiler.
template <size_t... I>
inline void goAll(const double* from, const double* edge, double* to, std::index_sequence<I...>) { ((to[kEdges[I].to] += from[kEdges[I].from] * edge[I]), ...); }
template <size_t... I>
inline void comeAll(const double* from, const double* edge, double* to, std::index_sequence<I...>) { ((to[kEdges[I].from] += from[kEdges[I].to] * edge[I]), ...); }
// A long product as a logarithm.
class Product {
public:
    void times(double x) { if ((now_ *= x) < 1e-250) { log_ += std::log(now_); now_ = 1; } }
    double log() const { return log_ + std::log(now_); }
private:
    double now_ = 1, log_ = 0;
};

// Where the learning starts, and what each step weighs beside what is counted.
double firstGuess(const Edge& e) {
    switch (e.from) {
        case N: return e.to == N ? 0.98 : 0.01;
        case E3: return e.to == N ? 0.8 : e.to == F1 ? 0.005 : 0.02;
        case F3: return e.to == F1 ? 0.996 : e.to == E1 ? 0.003 : 1e-5;
        case R3: return e.to == R1 ? 0.996 : e.to == A1 ? 0.003 : e.to == S1 ? 2e-5 : 1e-5;
        case A3: return e.to == N ? 0.9 : 0.05;
        case A2: return e.to == A3 ? 0.95 : 0.05;
        case F1: return e.to == F2 ? 1 : 1e-5;
        case F2: return e.to == F3 ? 1 : 1e-5;
        case R1: return e.to == R2 ? 1 : e.to == S1 ? 1e-4 : 1e-5;
        case R2: return e.to == R3 ? 1 : e.to == S1 ? 1e-4 : 1e-5;
        default: return 1;
    }
}
// Letters of the start and stop codons: E2 A G | E3 behind A: A G | S1 T C | S2 behind T: T C | B1 A G T | A3 T C A.
constexpr std::array<double, 14> kSpecial{{0.7, 0.3, 0.7, 0.3, 0.8, 0.2, 0.6, 0.4, 0.8, 0.1, 0.1, 0.8, 0.1, 0.1}};
constexpr std::array<std::array<size_t, 2>, 6> kSpecialGroups{{{0, 2}, {2, 4}, {4, 6}, {6, 8}, {8, 11}, {11, 14}}};

// The letters before `at` as a number, the nearest one lowest; how many of the five are known.
int before(const Text& t, size_t at, size_t& word) {
    word = 0;
    int known = 0;
    while (known < kOrder && at > static_cast<size_t>(known) && t[at - 1 - static_cast<size_t>(known)] < 4) {
        word |= static_cast<size_t>(t[at - 1 - static_cast<size_t>(known)]) << (2 * known);
        ++known;
    }
    return known;
}
// A stop codon of the other strand, read from left to right: TTA CTA TCA.
int leftStop(uint8_t a, uint8_t b, uint8_t c) { return a > 3 || b > 3 || c > 3 ? -1 : stopCodon(3 - c, 3 - b, 3 - a); }

// A first guess of the genes: open frames that are too long for chance. How long that is follows from the letters of the text: with their shares a codon is a
// stop as often as `stop`, and of all frames of the text one in a thousand texts may be as long.
void firstGenes(const Text& t, std::vector<double>& count) {
    const size_t n = t.size();
    std::array<double, 4> f{{1, 1, 1, 1}};
    for (const uint8_t x : t) if (x < 4) ++f[x];
    const double all = f[0] + f[1] + f[2] + f[3], stop = f[3] * f[0] * (f[0] + 2 * f[2]) / (all * all * all);
    const size_t need = static_cast<size_t>(std::max(30.0, std::log(1e-3 / (static_cast<double>(n) / 3 + 1)) / std::log(1 - stop)));
    struct Frame { size_t from, to; bool left; };
    std::vector<Frame> open;
    for (size_t frame = 0; frame < 3; ++frame) for (const bool left : {false, true}) {
        size_t from = frame, i = frame;
        for (; i + 2 < n; i += 3) {
            if ((left ? leftStop(t[i], t[i + 1], t[i + 2]) : stopCodon(t[i], t[i + 1], t[i + 2])) < 0) continue;
            if ((i - from) / 3 >= need) open.push_back({from, i, left});
            from = i + 3;
        }
        if (i > from && (i - from) / 3 >= need) open.push_back({from, i, left});
    }
    ::steady::sort(open.begin(), open.end(), [](const Frame& a, const Frame& b) {
        return a.to - a.from != b.to - b.from ? a.to - a.from > b.to - b.from : a.from != b.from ? a.from < b.from : a.left < b.left;
    });
    std::vector<uint8_t> is(n, 0);           // class of state
    for (const Frame& o : open) {            // the longer one first; one that lies on others for more than a fifth is their shadow
        size_t busy = 0;
        for (size_t i = o.from; i < o.to; ++i) busy += is[i] != 0;
        if (busy * 5 > o.to - o.from) continue;
        for (size_t i = o.from; i < o.to; ++i) if (!is[i]) is[i] = static_cast<uint8_t>((o.left ? 4 : 1) + (i - o.from) % 3);
    }
    for (size_t i = 0; i < n; ++i) {
        size_t word;
        if (t[i] < 4 && before(t, i, word) == kOrder) ++count[(is[i] * kWords + word) * 4 + t[i]];
    }
}

// The kinds a text may belong to are first guessed by its words of four letters, both strands together: the means of the texts that lie nearest, from the text
// that is farthest from all means so far.
using Words = std::array<float, 256>;
Words wordsOf(const Text& t) {
    std::array<double, 256> n;
    n.fill(0.5);
    size_t word = 0, known = 0;
    for (const uint8_t x : t) {
        if (x > 3) { known = 0; continue; }
        word = (word << 2 | x) & 255;
        if (++known < 4) continue;
        ++n[word];
        ++n[(3 - (word & 3)) << 6 | (3 - (word >> 2 & 3)) << 4 | (3 - (word >> 4 & 3)) << 2 | (3 - (word >> 6))];
    }
    double all = 0;
    for (const double x : n) all += x;
    Words w;
    for (size_t i = 0; i < 256; ++i) w[i] = static_cast<float>(std::sqrt(n[i] / all));
    return w;
}
std::vector<size_t> firstKinds(const std::vector<std::string>& all, const std::vector<Piece>& pieces, size_t kinds, int threads) {
    const size_t n = pieces.size();
    std::vector<size_t> own(n, 0);
    if (kinds < 2 || n < 2) return own;
    std::vector<Words> words(n);
    shares::parallel(n, threads, [&](size_t i) { words[i] = wordsOf(coded(all[pieces[i].text], pieces[i].from, pieces[i].length)); });
    const auto apart = [](const Words& a, const Words& b) {
        double s = 0;
        for (size_t i = 0; i < 256; ++i) { const double d = static_cast<double>(a[i]) - b[i]; s += d * d; }
        return s;
    };
    std::vector<Words> mean;
    size_t longest = 0;
    for (size_t i = 1; i < n; ++i) if (pieces[i].length > pieces[longest].length) longest = i;
    mean.push_back(words[longest]);
    std::vector<double> nearest(n, 1e9);
    while (mean.size() < kinds && mean.size() < n) {
        size_t far = 0;
        double most = -1;
        for (size_t i = 0; i < n; ++i) {
            nearest[i] = std::min(nearest[i], apart(words[i], mean.back()));
            const double weight = nearest[i] * static_cast<double>(pieces[i].length);
            if (weight > most) { most = weight; far = i; }
        }
        mean.push_back(words[far]);
    }
    for (int round = 0; round < 30; ++round) {
        std::vector<size_t> now(n);
        shares::parallel(n, threads, [&](size_t i) {
            double best = 1e9;
            for (size_t k = 0; k < mean.size(); ++k) { const double d = apart(words[i], mean[k]); if (d < best) { best = d; now[i] = k; } }
        });
        const bool same = now == own && round;
        own.swap(now);
        if (same) break;
        std::vector<std::array<double, 256>> sum(mean.size());
        std::vector<double> weight(mean.size(), 0);
        for (auto& s : sum) s.fill(0);
        for (size_t i = 0; i < n; ++i) {
            const double w = static_cast<double>(pieces[i].length);
            weight[own[i]] += w;
            for (size_t j = 0; j < 256; ++j) sum[own[i]][j] += w * words[i][j];
        }
        for (size_t k = 0; k < mean.size(); ++k) if (weight[k] > 0) for (size_t j = 0; j < 256; ++j) mean[k][j] = static_cast<float>(sum[k][j] / weight[k]);
    }
    return own;
}
}  // namespace

Text coded(const std::string& s, size_t from, size_t length) {
    from = std::min(from, s.size());
    Text t(std::min(length, s.size() - from));
    for (size_t i = 0; i < t.size(); ++i) switch (s[from + i]) {
        case 'A': case 'a': t[i] = 0; break;
        case 'C': case 'c': t[i] = 1; break;
        case 'G': case 'g': t[i] = 2; break;
        case 'T': case 't': t[i] = 3; break;
        default: t[i] = 4;
    }
    return t;
}
Text turned(const Text& t) {
    Text r(t.rbegin(), t.rend());
    for (uint8_t& x : r) if (x < 4) x = static_cast<uint8_t>(3 - x);
    return r;
}
int stopCodon(uint8_t a, uint8_t b, uint8_t c) { return a != 3 ? -1 : b == 0 && c == 0 ? 0 : b == 0 && c == 2 ? 1 : b == 2 && c == 0 ? 2 : -1; }

struct Model::Learned {
    std::vector<double> edge = std::vector<double>(kEdgeCount, 0.0), count;
    std::array<double, 14> special{};
    std::array<double, 3> ends{}, goes{};    // genes at each of the three codons
    State state{};
    double log = 0;
    void add(const Learned& o) {
        for (size_t i = 0; i < edge.size(); ++i) edge[i] += o.edge[i];
        if (count.size() < o.count.size()) count.resize(o.count.size(), 0.0);
        for (size_t i = 0; i < o.count.size(); ++i) count[i] += o.count[i];
        for (size_t i = 0; i < special.size(); ++i) special[i] += o.special[i];
        for (size_t i = 0; i < 3; ++i) { ends[i] += o.ends[i]; goes[i] += o.goes[i]; }
        for (size_t i = 0; i < kStates; ++i) state[i] += o.state[i];
        log += o.log;
    }
};

void Model::settle(Kind& k) const {
    std::array<std::vector<double>, kOrder + 1> n;
    n[kOrder] = k.count;
    for (int o = kOrder - 1; o >= 0; --o) {
        const size_t words = size_t{1} << (2 * o);
        n[static_cast<size_t>(o)].assign(kClasses * words * 4, 0.0);
        for (size_t c = 0; c < kClasses; ++c) for (size_t w = 0; w < 4 * words; ++w) for (size_t x = 0; x < 4; ++x)
            n[static_cast<size_t>(o)][(c * words + w % words) * 4 + x] += n[static_cast<size_t>(o) + 1][(c * 4 * words + w) * 4 + x];
    }
    for (int o = 0; o <= kOrder; ++o) {
        const size_t words = size_t{1} << (2 * o);
        std::vector<float>& to = k.chance[static_cast<size_t>(o)];
        to.assign(kClasses * words * 4, 0.0f);
        for (size_t c = 0; c < kClasses; ++c) for (size_t w = 0; w < words; ++w) {
            const double* from = &n[static_cast<size_t>(o)][(c * words + w) * 4];
            const double all = from[0] + from[1] + from[2] + from[3];
            std::array<double, 4> p;
            double sum = 0;
            for (size_t x = 0; x < 4; ++x) {
                const double shorter = o ? static_cast<double>(k.chance[static_cast<size_t>(o) - 1][(c * (words / 4) + w % (words / 4)) * 4 + x]) : 0.25;
                p[x] = (from[x] + smoothing_ * shorter) / (all + smoothing_);
                if (o >= 2 && (c == 3 || c == 6)) {          // the third letter of a codon never makes a stop inside a gene
                    const uint8_t a = static_cast<uint8_t>(w >> 2 & 3), b = static_cast<uint8_t>(w & 3), y = static_cast<uint8_t>(x);
                    const int stop = c == 3 ? stopCodon(a, b, y) : leftStop(a, b, y);
                    if (stop >= 0 && k.stops[static_cast<size_t>(stop)]) p[x] = 0;
                }
                sum += p[x];
            }
            for (size_t x = 0; x < 4; ++x) to[(c * words + w) * 4 + x] = static_cast<float>(p[x] / sum);
        }
    }
}

void Model::emit(const Kind& k, const Text& t, size_t at, State& e) const {
    const uint8_t c = t[at], p = at ? t[at - 1] : 4, pp = at > 1 ? t[at - 2] : 4;
    if (c > 3) { e.fill(1.0); return; }
    e.fill(0.0);
    size_t word;
    const int known = before(t, at, word);
    const std::vector<float>& chance = k.chance[static_cast<size_t>(known)];
    for (size_t i = 0; i < kClasses; ++i) e[kClassState[i]] = chance[((i << (2 * known)) + word) * 4 + c];
    const auto& s = special_;
    const auto stops = [&](int codon) { return codon < 0 || k.stops[static_cast<size_t>(codon)]; };
    e[E1] = c == 3;
    e[E2] = c == 0 ? s[0] : c == 2 ? s[1] : 0;
    e[E3] = p == 0 ? (c == 0 ? s[2] : c == 2 ? s[3] : 0) : p == 2 ? c == 0 : p > 3 ? (c == 0 ? 0.7 : c == 2 ? 0.3 : 0) : 0;
    if (p < 4 && !stops(stopCodon(3, p, c))) e[E3] = 0;
    e[S1] = c == 3 ? s[4] : c == 1 ? s[5] : 0;
    e[S2] = p == 3 ? (c == 3 ? s[6] : c == 1 ? s[7] : 0) : p == 1 ? c == 3 : p > 3 ? (c == 3 ? 0.7 : c == 1 ? 0.3 : 0) : 0;
    e[S3] = c == 0;
    if (c == 0 && p < 4 && pp < 4 && !stops(leftStop(pp, p, c))) e[S3] = 0;
    e[B1] = c == 0 ? s[8] : c == 2 ? s[9] : c == 3 ? s[10] : 0;
    e[B2] = c == 3;
    e[B3] = c == 2;
    e[A1] = c == 1;
    e[A2] = c == 0;
    e[A3] = c == 3 ? s[11] : c == 1 ? s[12] : c == 0 ? s[13] : 0;
}

double Model::forward(const State& from, const State& e, State& to) const {
    double t[kStates] = {};
    goAll(from.data(), edge_.data(), t, std::make_index_sequence<kEdgeCount>{});
    double sum = 0;
    for (size_t s = 0; s < kStates; ++s) sum += t[s] *= e[s];
    if (!(sum > 0)) { to.fill(1.0 / kStates); return 1e-300; }
    const double by = 1 / sum;
    for (size_t s = 0; s < kStates; ++s) to[s] = t[s] * by;
    return sum;
}
double Model::back(const State& from, const State& e, State& to) const {
    double t[kStates] = {}, f[kStates];
    for (size_t s = 0; s < kStates; ++s) f[s] = e[s] * from[s];
    comeAll(f, edge_.data(), t, std::make_index_sequence<kEdgeCount>{});
    double sum = 0;
    for (const double x : t) sum += x;
    if (!(sum > 0)) { to.fill(1.0 / kStates); return 1e-300; }
    const double by = 1 / sum;
    for (size_t s = 0; s < kStates; ++s) to[s] = t[s] * by;
    return sum;
}
double Model::run(const Kind& k, const Text& t, std::vector<State>* all, State& last) const {
    if (all) all->resize(t.size());
    Product whole;
    State e, now;
    for (size_t i = 0; i < t.size(); ++i) {
        emit(k, t, i, e);
        if (i) { whole.times(forward(last, e, now)); last = now; }
        else {
            double sum = 0;
            for (size_t s = 0; s < kStates; ++s) sum += last[s] = start_[s] * e[s];
            for (double& x : last) x /= sum;
            whole.times(sum);
        }
        if (all) (*all)[i] = last;
    }
    if (t.empty()) last = start_;
    return whole.log();
}

void Model::hear(const Kind& k, const Text& t, Learned& into) const {
    std::vector<State> all;
    State behind, e, next, last{};
    into.log += run(k, t, &all, last);
    behind.fill(1.0);
    for (size_t i = t.size(); i-- > 0;) {
        State here;
        double sum = 0;
        for (size_t s = 0; s < kStates; ++s) sum += here[s] = all[i][s] * behind[s];
        if (!(sum > 0)) sum = 1;
        for (size_t s = 0; s < kStates; ++s) into.state[s] += here[s] /= sum;
        const uint8_t c = t[i], p = i ? t[i - 1] : 4;
        if (c < 4) {
            size_t word;
            if (before(t, i, word) == kOrder) for (size_t j = 0; j < kClasses; ++j) into.count[(j * kWords + word) * 4 + c] += here[kClassState[j]];
            auto& s = into.special;
            if (c == 0) { s[0] += here[E2]; s[8] += here[B1]; s[13] += here[A3]; if (p == 0) s[2] += here[E3]; }
            if (c == 2) { s[1] += here[E2]; s[9] += here[B1]; if (p == 0) s[3] += here[E3]; }
            if (c == 3) { s[4] += here[S1]; s[10] += here[B1]; s[11] += here[A3]; if (p == 3) s[6] += here[S2]; }
            if (c == 1) { s[5] += here[S1]; s[12] += here[A3]; if (p == 3) s[7] += here[S2]; }
        }
        if (!i) break;
        emit(k, t, i, e);
        std::array<double, kEdgeCount> step;
        double steps = 0;
        for (size_t j = 0; j < kEdgeCount; ++j) steps += step[j] = all[i - 1][kEdges[j].from] * edge_[j] * e[kEdges[j].to] * behind[kEdges[j].to];
        if (steps > 0) {
            const int codon = i > 2 ? stopCodon(t[i - 3], t[i - 2], t[i - 1]) : -1;
            for (size_t j = 0; j < kEdgeCount; ++j) {
                step[j] /= steps;
                into.edge[j] += step[j];
                if (codon >= 0 && kEdges[j].from == E3) (kEdges[j].to == F1 ? into.goes : into.ends)[static_cast<size_t>(codon)] += step[j];
            }
        }
        back(behind, e, next);
        behind = next;
    }
}

void Model::setEdges(const std::vector<double>* counted) {
    edge_.assign(kEdgeCount, 0.0);
    std::array<double, kStates> sum{};
    for (size_t i = 0; i < kEdgeCount; ++i) sum[kEdges[i].from] += edge_[i] = firstGuess(kEdges[i]) + (counted ? (*counted)[i] : 0.0);
    for (size_t i = 0; i < kEdgeCount; ++i) edge_[i] /= sum[kEdges[i].from];
}
void Model::setSpecial(const std::array<double, 14>* counted) {
    for (const auto& g : kSpecialGroups) {
        double sum = 0;
        for (size_t i = g[0]; i < g[1]; ++i) sum += special_[i] = kSpecial[i] + (counted ? (*counted)[i] : 0.0);
        for (size_t i = g[0]; i < g[1]; ++i) special_[i] /= sum;
    }
}

Model Model::learn(const std::vector<std::string>& texts, const std::vector<Piece>& pieces, const Settings& settings, int threads) {
    Model m;
    m.smoothing_ = settings.smoothing;
    size_t letters = 0;
    for (const Piece& p : pieces) letters += p.length;
    if (!letters) return m;
    m.setEdges(nullptr);
    m.setSpecial(nullptr);
    for (size_t s = 0; s < kStates; ++s) m.start_[s] = s == N ? 0.1 : (s >= F1 && s <= F3) || (s >= R1 && s <= R3) ? 0.149 : 0.0005;
    const auto text = [&](size_t i) { return coded(texts[pieces[i].text], pieces[i].from, pieces[i].length); };
    std::vector<size_t> own = firstKinds(texts, pieces, static_cast<size_t>(std::max(1, settings.kinds)), threads);
    size_t kinds = 0;
    // The pieces of a kind in portions of about half a million letters: these are what the threads share, and their sums are added in one order.
    struct Portion { size_t kind; std::vector<size_t> pieces; Learned learned; };
    const auto portions = [&] {
        std::vector<size_t> used(pieces.size() + 1, SIZE_MAX);         // kinds that no piece wants are dropped
        kinds = 0;
        for (size_t& k : own) { if (used[k] == SIZE_MAX) used[k] = kinds++; k = used[k]; }
        std::vector<Portion> v;
        std::vector<size_t> at(kinds, SIZE_MAX), size;
        for (size_t i = 0; i < pieces.size(); ++i) {
            if (at[own[i]] == SIZE_MAX || size[at[own[i]]] > 500000) { at[own[i]] = v.size(); v.push_back({own[i], {}, {}}); size.push_back(0); }
            v[at[own[i]]].pieces.push_back(i);
            size[at[own[i]]] += pieces[i].length;
        }
        return v;
    };
    const auto shareOf = [&] {
        std::vector<double> s(kinds, 0.0);
        for (size_t i = 0; i < pieces.size(); ++i) s[own[i]] += static_cast<double>(pieces[i].length) / static_cast<double>(letters);
        return s;
    };
    const auto gather = [&](std::vector<Portion>& work, const auto& of) {
        shares::parallel(work.size(), threads, [&](size_t p) {
            work[p].learned.count.assign(kClasses * kWords * 4, 0.0);
            for (const size_t i : work[p].pieces) {
                const Text t = text(i);
                of(work[p], t);
                of(work[p], turned(t));
            }
        });
        std::vector<Learned> by(kinds);
        for (const Portion& p : work) by[p.kind].add(p.learned);
        return by;
    };
    {
        std::vector<Portion> work = portions();
        const std::vector<Learned> by = gather(work, [](Portion& p, const Text& t) { firstGenes(t, p.learned.count); });
        const std::vector<double> share = shareOf();
        m.kinds_.resize(kinds);
        for (size_t k = 0; k < kinds; ++k) { m.kinds_[k].share = share[k]; m.kinds_[k].count = by[k].count; m.settle(m.kinds_[k]); }
    }
    int rounds = settings.rounds;
    bool asked = false;                      // whether the three codons are stops
    for (int round = 0; round < rounds; ++round) {
        if (round && m.kinds_.size() > 1) {  // each piece to the kind that explains it best
            std::vector<size_t> now(pieces.size());
            shares::parallel(pieces.size(), threads, [&](size_t i) {
                constexpr size_t kEnough = 10000;                   // letters, from the middle: they tell the kind as well as all
                const Piece& p = pieces[i];
                const Text t = p.length <= kEnough ? text(i) : coded(texts[p.text], p.from + (p.length - kEnough) / 2, kEnough);
                double best = 0;
                for (size_t k = 0; k < m.kinds_.size(); ++k) {
                    State last{};
                    const double log = m.run(m.kinds_[k], t, nullptr, last) + std::log(m.kinds_[k].share);
                    if (!k || log > best) { best = log; now[i] = k; }
                }
            });
            own.swap(now);
        }
        const std::vector<size_t> was = own;
        std::vector<Portion> work = portions();
        if (kinds != m.kinds_.size() || was != own) {        // the kinds have new numbers
            std::vector<Kind> kept(kinds);
            for (size_t i = 0; i < pieces.size(); ++i) if (kept[own[i]].count.empty()) kept[own[i]] = m.kinds_[was[i]];
            m.kinds_.swap(kept);
        }
        const std::vector<Learned> by = gather(work, [&](Portion& p, const Text& t) { m.hear(m.kinds_[p.kind], t, p.learned); });
        Learned all;
        for (const Learned& l : by) all.add(l);
        if (round + 1 == rounds && !asked) {
            asked = true;
            for (size_t k = 0; k < kinds; ++k) for (size_t c = 0; c < 3; ++c)
                if (by[k].goes[c] > by[k].ends[c] && by[k].goes[c] > 10) { m.kinds_[k].stops[c] = false; rounds = round + 4; }      // three more rounds to learn it as a codon
        }
        const std::vector<double> share = shareOf();
        for (size_t k = 0; k < kinds; ++k) { m.kinds_[k].share = share[k]; m.kinds_[k].count = by[k].count; m.settle(m.kinds_[k]); }
        m.setEdges(&all.edge);
        m.setSpecial(&all.special);
        double sum = static_cast<double>(kStates);
        for (const double x : all.state) sum += x;
        for (size_t s = 0; s < kStates; ++s) m.start_[s] = (all.state[s] + 1) / sum;
    }
    return m;
}

size_t Model::recoded() const {
    size_t n = 0;
    for (const Kind& k : kinds_) n += !(k.stops[0] && k.stops[1] && k.stops[2]);
    return n;
}
double Model::goesOn() const {
    for (size_t i = 0; i < edge_.size(); ++i) if (kEdges[i].from == E3 && kEdges[i].to == F1) return edge_[i];
    return 0;
}

std::vector<Answer> Model::weigh(const Text& ahead, const std::vector<Text>& variants, const Text& behind) const {
    std::vector<Answer> out(variants.size());
    if (kinds_.empty() || ahead.empty()) return out;
    const size_t near = std::min<size_t>(kOrder, behind.size()), left = std::min<size_t>(kOrder, ahead.size());
    std::vector<std::vector<double>> log(variants.size(), std::vector<double>(kinds_.size())), stop = log, gene = log;
    for (size_t k = 0; k < kinds_.size(); ++k) {
        const Kind& kind = kinds_[k];
        State first{}, e, next;
        const double before = run(kind, ahead, nullptr, first) + std::log(kind.share);
        State last;                          // of what stands behind the letters that a variant can still touch
        last.fill(1.0);
        Product after;
        for (size_t i = behind.size(); i-- > near;) { emit(kind, behind, i, e); after.times(back(last, e, next)); last = next; }
        for (size_t v = 0; v < variants.size(); ++v) {
            Text t(ahead.end() - static_cast<long>(left), ahead.end());
            t.insert(t.end(), variants[v].begin(), variants[v].end());
            t.insert(t.end(), behind.begin(), behind.begin() + static_cast<long>(near));
            State now = first, at = first;
            double sum = before + after.log();
            for (size_t i = left; i < t.size(); ++i) { emit(kind, t, i, e); sum += std::log(forward(now, e, next)); now = next; if (i == left) at = now; }
            double meet = 0;
            for (size_t s = 0; s < kStates; ++s) meet += now[s] * last[s];
            log[v][k] = sum + std::log(meet);
            State from = last;
            for (size_t i = t.size(); i-- > left + 1;) { emit(kind, t, i, e); back(from, e, next); from = next; }
            double all = 0, inStop = 0, between = 0;
            for (size_t s = 0; s < kStates; ++s) {
                const double p = at[s] * from[s];
                all += p;
                if ((s >= E1 && s <= E3) || (s >= S1 && s <= S3)) inStop += p;
                if (s == N) between += p;
            }
            stop[v][k] = inStop / all;
            gene[v][k] = 1 - between / all;
        }
    }
    for (size_t v = 0; v < variants.size(); ++v) {
        const double most = *std::max_element(log[v].begin(), log[v].end());
        double sum = 0;
        for (size_t k = 0; k < kinds_.size(); ++k) {
            const double w = std::exp(log[v][k] - most);
            sum += w;
            out[v].stop += w * stop[v][k];
            out[v].gene += w * gene[v][k];
        }
        out[v].stop /= sum;
        out[v].gene /= sum;
        out[v].log = most + std::log(sum);
    }
    return out;
}

}  // namespace genes
}  // namespace ts
