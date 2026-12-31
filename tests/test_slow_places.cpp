// Two steps after the last k that took minutes on a mixture, against the way they were done before: the distance that pairs of
// mates state (tip_overlap.h) and the search for a path beside a broken arm (gap_posterior.h). Same answers to the last bit,
// and the time of either way on an input that shows the difference.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "steady_draws.h"
#include "copy_test.h"
#include "decision_matrix.h"
#include "gap_posterior.h"
#include "graph.h"
#include "test_env.h"
#include "tip_overlap.h"

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL: %s\n", what.c_str()); }
}
std::mt19937 rng(193);
size_t below(size_t n) { return static_cast<size_t>(draws::below(rng, n)); }
bool sameBits(double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; }
struct Clock {
    std::chrono::steady_clock::time_point at = std::chrono::steady_clock::now();
    double seconds() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - at).count(); }
};

// ---- the old way, word for word ------------------------------------------------------------------
namespace before {
using namespace ts;
using tipov::kMinControls;
using tipov::kA;
double distanceOdds(const std::vector<int64_t>& sums, int gap, const std::vector<uint32_t>& lengths, int lowest, int& best) {
    best = gap;
    double total = 0;
    size_t longest = 0;
    for (size_t f = 0; f < lengths.size(); ++f) { total += lengths[f]; if (lengths[f]) longest = f; }
    if (sums.empty() || total < kMinControls) return 0;
    // Bins of 16 bases as in longerOdds(); one pair in a hundred may be no fragment of this place.
    constexpr int kBin = 16;
    const int reach = static_cast<int>(longest) * 2 + kBin;
    std::vector<double> h(static_cast<size_t>(reach / kBin) + 1, 0.5);
    double mass = 0.5 * static_cast<double>(h.size());
    for (size_t f = 0; f <= longest; ++f) { h[f / kBin] += lengths[f]; mass += lengths[f]; }
    for (double& x : h) x = 0.99 * x / mass + 0.01 / static_cast<double>(h.size());
    const int64_t least = *std::min_element(sums.begin(), sums.end());
    // `room`: the smallest sum a pair can have here. The reads may be thin next to the tips, so both the
    // smallest possible and the smallest seen are tried, and the kinder one to `gap` counts.
    double kindest = std::numeric_limits<double>::infinity();
    for (const int64_t room : {std::min<int64_t>(least, 2 * kA), least}) {
        auto places = [&](int g) {
            double z = 0;
            for (size_t b = 0; b < h.size(); ++b) z += h[b] * std::max(0.0, (static_cast<double>(b) + 0.5) * kBin - g - static_cast<double>(room));
            return z;
        };
        // A distance hardly any pair could span is no better account of the pairs seen: at most a hundredfold.
        const double floor = 0.01 * places(lowest);
        auto fit = [&](int g) {
            const double z = std::max(floor, places(g));
            double l = 0;
            for (const int64_t s : sums) {
                const int64_t f = s + g;
                l += std::log(f > 0 && f / kBin < static_cast<int64_t>(h.size()) ? h[static_cast<size_t>(f / kBin)] : 0.01 / static_cast<double>(h.size()));
            }
            return z > 0 ? l - static_cast<double>(sums.size()) * std::log(z) : -std::numeric_limits<double>::infinity();
        };
        const double own = fit(gap);
        double top = own;
        int at = gap;
        for (int g = lowest; g < reach; g += kBin / 2) { const double l = fit(g); if (l > top) { top = l; at = g; } }
        if (top - own < kindest) { kindest = top - own; best = at; }
    }
    return kindest;
}

double betacf(double a, double b, double x) {
    const double tiny = 1e-300;
    double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0, d = 1.0 - qab * x / qap;
    if (std::fabs(d) < tiny) d = tiny;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 10000; ++m) {
        const int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < 1e-15) break;
    }
    return h;
}

double betai(double a, double b, double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const double bt = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) +
                               b * std::log1p(-x));
    if (x < (a + 1.0) / (a + b + 2.0)) return bt * betacf(a, b, x) / a;
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b;
}

double clopperPearsonUpper(long long n, long long bad, double confidence) {
    if (n <= 0 || bad >= n) return 1.0;
    if (bad < 0) bad = 0;
    // P(X <= bad | n, p) = I_{1-p}(n - bad, bad + 1); find p where it equals 1 - confidence.
    const double target = 1.0 - confidence;
    double lo = 0.0, hi = 1.0;
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        const double cdf = betai(static_cast<double>(n - bad), static_cast<double>(bad + 1), 1.0 - mid);
        if (cdf > target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

bool mayBeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases, const copytest::Spread& s) {
    constexpr double kConfidence = 100.0 / 101.0, kZ = 2.3301;
    if (!s.usable() || !(bases > 0) || !(neighbourBases > 0) || !(neighbourFragments > 0)) return true;
    const double p = clopperPearsonUpper(static_cast<long long>(fragments + neighbourFragments), static_cast<long long>(fragments), kConfidence);
    if (p >= 1) return true;
    const double toRatio = neighbourBases / bases;
    const double seen = std::log((fragments + 0.5) / (neighbourFragments + 0.5) * toRatio);
    const double counting = std::max(0.0, std::log(p / (1 - p) * toRatio) - seen);
    return seen + std::sqrt(counting * counting + kZ * kZ * s.at(bases, neighbourBases)) >= 0.5 * std::log(2.0);
}

struct Inserts { std::vector<double> pdf; };
std::string armOf(const UnitigGraph& graph, const std::vector<double>& fragments, const std::vector<double>& placeBases, const Inserts& inserts,
                  const copytest::Spread& spread, uint64_t endA, uint64_t endB, size_t& tests) {
    const auto nodeOf = [](uint64_t end) { return static_cast<uint32_t>(end >> 1); };
    auto thinArm = [&](uint64_t a, uint64_t b) -> const char* {
        const uint32_t u = nodeOf(a), v = nodeOf(b);
        // The gap costs the arms fragments: at most all that are longer than the unitig, at least none, as the other
        // side goes on into the path. An arm is called thin on the one count and as deep as the path on the other.
        double arms = 0, room = 0, all = 0;
        for (const uint32_t w : {u, v}) {
            const double size = static_cast<double>(graph.nodes[w].seq.size());
            arms += fragments[w];
            all += placeBases[w];
            room += placeBases[w] * copytest::roomForFragments(size, inserts.pdf) / size;
        }
        const auto mayBeDeeper = [&](uint32_t w) { return w != u && w != v && ++tests && before::mayBeSeveralCopies(fragments[w], placeBases[w], arms, all, spread); };
        std::set<uint64_t> goal;                        // sides through which the path has to enter
        for (const ts::Link& l : graph.nodes[v].ends[(b ^ 1) & 1]) goal.insert((uint64_t{l.to} << 1) | l.toEnd);
        std::map<uint64_t, uint64_t> from;              // side the walk leaves by -> the one before
        std::vector<uint64_t> open;
        for (const ts::Link& l : graph.nodes[u].ends[(a ^ 1) & 1]) {
            const uint64_t side = (uint64_t{l.to} << 1) | l.toEnd;
            if (mayBeDeeper(l.to) && from.emplace(side, side).second) open.push_back(side);
        }
        for (size_t i = 0; i < open.size(); ++i) {
            const uint64_t side = open[i];
            for (const ts::Link& l : graph.nodes[nodeOf(side)].ends[side & 1]) {
                const uint64_t entry = (uint64_t{l.to} << 1) | l.toEnd;
                if (!mayBeDeeper(l.to)) continue;
                if (goal.count(entry)) {
                    std::set<uint32_t> path{l.to};
                    for (uint64_t at = side;; at = from[at]) { path.insert(nodeOf(at)); if (from[at] == at) break; }
                    double n = 0, places = 0;
                    for (const uint32_t w : path) { n += fragments[w]; places += placeBases[w]; }
                    if (copytest::looksLikeSeveralCopies(n, places, arms, room, spread)) return "thin_arm";
                    return copytest::mayBeSeveralCopies(n, places, arms, all, spread) ? "arm_unknown" : "";
                }
                if (from.emplace(entry ^ 1, side).second) open.push_back(entry ^ 1);
            }
        }
        return "";
    };
    return thinArm(endA, endB);
}
}  // namespace before

// ---- the distance that pairs state ----------------------------------------------------------------
void distances() {
    std::printf("PairDistances against distanceOdds() as it was\n");
    size_t asked = 0, moved = 0, differ = 0;
    for (int library = 0; library < 60; ++library) {
        std::vector<uint32_t> lengths(below(3) ? 65536 : 1 + below(400), 0);
        const size_t middle = 100 + below(500), wide = 1 + below(120), far = below(3) ? middle + wide + below(3000) : lengths.size();
        for (size_t f = middle > wide ? middle - wide : 0; f <= middle + wide && f < lengths.size(); ++f) lengths[f] = static_cast<uint32_t>(below(library % 7 == 0 ? 2 : 4000));
        for (int i = 0; i < 20 && far < lengths.size(); ++i) ++lengths[below(far + 1)];     // a few pairs of any length
        const int lowest = -static_cast<int>(20 + below(110));
        ts::tipov::PairDistances kept(lengths, lowest);
        for (int place = 0; place < 40; ++place) {
            std::vector<int64_t> sums(below(9));
            const int kind = static_cast<int>(below(10));
            for (int64_t& s : sums) s = kind == 0 ? static_cast<int64_t>(below(200000)) : kind == 1 ? static_cast<int64_t>(below(300)) - 150 : 2 + static_cast<int64_t>(below(2 * middle));
            const int gap = lowest + static_cast<int>(below(200));
            int was = 0, is = 0, once = 0;
            const double x = before::distanceOdds(sums, gap, lengths, lowest, was), y = kept.odds(sums, gap, is), z = ts::tipov::distanceOdds(sums, gap, lengths, lowest, once);
            differ += !sameBits(x, y) || !sameBits(x, z) || was != is || was != once;
            ++asked;
            moved += was != gap;
        }
    }
    expect(differ == 0, std::to_string(differ) + " of " + std::to_string(asked) + " places got another answer");
    expect(moved > asked / 4 && moved < asked, "the input asks both kinds of question: " + std::to_string(moved) + " of " + std::to_string(asked) + " pairs state another distance");

    // One library with a pair of 60 kb on a long unitig: every place costs the old way the square of that length.
    std::vector<uint32_t> lengths(65536, 0);
    for (size_t f = 200; f < 430; ++f) lengths[f] = 40000;
    lengths[60000] = 1;
    std::vector<std::vector<int64_t>> places(12);
    for (auto& p : places) { p.resize(1 + below(3)); for (int64_t& s : p) s = 60 + static_cast<int64_t>(below(500)); }
    std::vector<std::pair<double, int>> x(places.size()), y(places.size());
    Clock a;
    for (size_t i = 0; i < places.size(); ++i) x[i].first = before::distanceOdds(places[i], 5, lengths, -98, x[i].second);
    const double slow = a.seconds();
    Clock b;
    ts::tipov::PairDistances kept(lengths, -98);
    for (size_t i = 0; i < places.size(); ++i) y[i].first = kept.odds(places[i], 5, y[i].second);
    const double first = b.seconds();
    Clock c;
    for (int round = 0; round < 50; ++round) for (size_t i = 0; i < places.size(); ++i) y[i].first = kept.odds(places[i], 5, y[i].second);
    const double later = c.seconds() / 50;
    bool same = true;
    for (size_t i = 0; i < places.size(); ++i) same = same && sameBits(x[i].first, y[i].first) && x[i].second == y[i].second;
    expect(same, "longest fragment 60 kb: another answer");
    const double n = static_cast<double>(places.size());
    std::printf("  longest fragment 60 kb, %zu places: %.1f ms a place before, %.2f ms now with the table, %.3f ms once it is filled\n", places.size(), 1e3 * slow / n, 1e3 * first / n, 1e3 * later / n);
}

// ---- the counting limit ---------------------------------------------------------------------------
void limits() {
    std::printf("clopperPearsonUpper() that stops where nothing can change\n");
    size_t differ = 0, asked = 0;
    double slow = 0, fast = 0;
    for (int i = 0; i < 4000; ++i) {
        const long long n = 1 + static_cast<long long>(below(i % 10 == 0 ? 2000000 : i % 2 ? 60 : 5000));
        const long long bad = i % 3 == 0 ? static_cast<long long>(below(3)) : static_cast<long long>(below(static_cast<size_t>(n) + 1));
        const double confidence = i % 5 == 0 ? 0.95 : 100.0 / 101.0;
        Clock a;
        const double x = before::clopperPearsonUpper(n, bad, confidence);
        slow += a.seconds();
        Clock b;
        const double y = ts::dm::clopperPearsonUpper(n, bad, confidence);
        fast += b.seconds();
        differ += !sameBits(x, y);
        ++asked;
    }
    expect(differ == 0, std::to_string(differ) + " of " + std::to_string(asked) + " limits differ");
    std::printf("  %.1f us a limit before, %.1f us now\n", 1e6 * slow / static_cast<double>(asked), 1e6 * fast / static_cast<double>(asked));
}

// ---- the path beside a broken arm -----------------------------------------------------------------
struct Mixture {
    ts::UnitigGraph graph;
    std::vector<double> fragments, places;
    uint32_t add(size_t length, double count) {
        ts::Unitig u;
        u.seq.assign(length, 'A');
        graph.nodes.push_back(u);
        fragments.push_back(count);
        places.push_back(static_cast<double>(length > 30 ? length - 30 : 0));
        return static_cast<uint32_t>(graph.nodes.size() - 1);
    }
    void link(uint32_t u, uint8_t ue, uint32_t v, uint8_t ve) {
        graph.nodes[u].ends[ue].push_back({v, ve});
        if (u != v || ue != ve) graph.nodes[v].ends[ve].push_back({u, ue});
    }
};
void arms() {
    std::printf("ThinArms against the search as it was\n");
    before::Inserts inserts;
    for (int f = 0; f < 562; ++f) inserts.pdf.push_back(std::exp(-0.5 * std::pow((f - 315) / 60.0, 2)));
    double sum = 0;
    for (double p : inserts.pdf) sum += p;
    for (double& p : inserts.pdf) p /= sum;
    std::map<std::string, size_t> seen;
    size_t differ = 0, asked = 0, none = 0;
    for (int round = 0; round < 1500; ++round) {
        ts::copytest::Spread spread;
        if (round % 11) spread.variance = {0.003, 0.002, 0.001};
        Mixture m;
        const size_t n = 4 + below(round % 5 == 0 ? 200 : 14);
        const double depth = 1 + static_cast<double>(below(30));
        for (size_t u = 0; u < n; ++u) {
            const size_t length = 99 + below(below(4) ? 400 : 4000);
            const double times = below(3) ? 1 + static_cast<double>(below(4)) : 0.3;
            m.add(length, std::floor(times * depth * static_cast<double>(length) / 300));
        }
        const size_t links = n / 2 + below(n + 2);
        for (size_t i = 0; i < links; ++i) m.link(static_cast<uint32_t>(below(n)), static_cast<uint8_t>(below(2)), static_cast<uint32_t>(below(n)), static_cast<uint8_t>(below(2)));
        if (below(4) == 0) {                               // a unitig that was merged away keeps its old links on its own side
            ts::Unitig gone;
            gone.deleted = true;
            gone.ends[0].push_back({static_cast<uint32_t>(below(n)), 0});
            m.graph.nodes.push_back(gone);
            m.fragments.push_back(0);
            m.places.push_back(0);
        }
        // A broken arm beside a whole path, as in a minority strain.
        const uint32_t left = m.add(600, depth * 2), right = m.add(600, depth * 2), a = m.add(150 + below(900), 1 + static_cast<double>(below(12))), b = m.add(150 + below(900), 1 + static_cast<double>(below(12)));
        uint32_t last = left;
        for (size_t i = 0, steps = 1 + below(4); i < steps; ++i) { const uint32_t p = m.add(120 + below(700), depth * (1 + static_cast<double>(below(8)))); m.link(last, 1, p, 0); last = p; }
        m.link(last, 1, right, 0);
        m.link(left, 1, a, 0);
        m.link(b, 1, right, 0);
        ts::gappost::ThinArms now(m.graph, m.fragments, m.places, inserts.pdf, spread);
        const auto ask = [&](uint64_t x, uint64_t y) {
            if (x >> 1 == y >> 1) return;
            size_t tests = 0;
            const std::string was = before::armOf(m.graph, m.fragments, m.places, inserts, spread, x, y, tests), is = now.verdict(x, y);
            differ += was != is;
            ++asked;
            none += was.empty() && tests > 0;
            ++seen[was];
        };
        ask(uint64_t{a} << 1 | 1, uint64_t{b} << 1);
        ask(uint64_t{b} << 1, uint64_t{a} << 1 | 1);
        for (int i = 0; i < 12; ++i) ask(below(2 * n), below(2 * n));
    }
    expect(differ == 0, std::to_string(differ) + " of " + std::to_string(asked) + " joins got another verdict");
    expect(seen["thin_arm"] > 100 && seen["arm_unknown"] > 100 && none > 100, "the input shows every verdict: " + std::to_string(seen["thin_arm"]) + " thin arms, " + std::to_string(seen["arm_unknown"]) + " unknown, " + std::to_string(none) + " searches in vain");

    // A tangle of 20,000 unitigs. One arm hangs on it, and the other end of the gap has no link: no path can arrive.
    // The next one hangs on it with both, but where the way into the second is too thin to be the path.
    Mixture m;
    ts::copytest::Spread spread;
    spread.variance = {0.003, 0.002, 0.001};
    const uint32_t n = 20000;
    for (uint32_t u = 0; u < n; ++u) m.add(99 + below(500), 5 + static_cast<double>(below(60)));
    for (uint32_t u = 0; u < n; ++u) { m.link(u, 1, (u + 1) % n, 0); m.link(u, 1, static_cast<uint32_t>(below(n)), 0); }
    const uint32_t a = m.add(400, 4), b = m.add(400, 4), c = m.add(400, 4), thin = m.add(3000, 0);
    m.link(0, 0, a, 0);
    m.link(thin, 0, c, 1);
    m.link(thin, 1, 77, 0);
    ts::gappost::ThinArms now(m.graph, m.fragments, m.places, inserts.pdf, spread);
    for (const uint32_t other : {b, c}) {
        size_t tests = 0;
        Clock t;
        const std::string was = before::armOf(m.graph, m.fragments, m.places, inserts, spread, uint64_t{a} << 1 | 1, uint64_t{other} << 1, tests);
        const double slow = t.seconds();
        Clock s;
        const std::string is = now.verdict(uint64_t{a} << 1 | 1, uint64_t{other} << 1);
        const double fast = s.seconds();
        expect(was == is && tests > n, "the tangle: '" + was + "' was '" + is + "', " + std::to_string(tests) + " tests");
        std::printf("  a tangle of %u unitigs, %s: %zu tests in %.0f ms before, %.2f ms now\n", n, other == b ? "no link behind the gap" : "a link that leads nowhere", tests, 1e3 * slow, 1e3 * fast);
    }
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    distances();
    limits();
    arms();
    std::printf("slow places: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
