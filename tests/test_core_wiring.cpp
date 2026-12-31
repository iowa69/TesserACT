// Core wiring (src/core_wiring.h): the pure decision, its calibration, and the graph rule on
// simulated two-copy repeats, from 0.3x to 100x.
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <set>

#include "rule_count.h"
#include "steady_draws.h"
#include "core_wiring.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace ts;
using corewire::Calibration;
using corewire::Control;
using corewire::Decision;
using corewire::Evidence;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
std::mt19937 rng(11);
double poisson(double m) { return m > 0 ? draws::poisson_distribution<int>(m)(rng) : 0; }
double gammaRate(double shape) { return draws::gamma_distribution<double>(shape, 1.0 / shape)(rng); }

Calibration calibrated(double rate = 1.0, double rho = 20.0, int windows = 200) {
    Calibration c;
    c.windows = windows;
    c.rate.estimate = rate; c.rate.n = windows;
    c.rho.estimate = rho; c.rho.n = windows;
    c.eta.estimate = 0.005; c.eta.n = 4000;
    return c;
}
Evidence square(int n, const std::vector<double>& counts, double expected) {
    Evidence e;
    e.entries = e.exits = n;
    e.counts = counts;
    e.expected.assign(counts.size(), expected);
    e.strayEntry.assign(static_cast<size_t>(n), 0);
    e.strayExit = e.strayEntry;
    e.expectedStrayEntry.assign(static_cast<size_t>(n), expected / 2);
    e.expectedStrayExit = e.expectedStrayEntry;
    return e;
}
using Pairs = std::vector<std::pair<int, int>>;

void pureDecisions() {
    const Calibration c = calibrated();
    expect(corewire::decide(square(2, {20, 0, 0, 20}, 20), c).pairs == Pairs({{0, 0}, {1, 1}}), "clean parallel pairing commits");
    expect(corewire::decide(square(2, {0, 20, 20, 0}, 20), c).pairs == Pairs({{0, 1}, {1, 0}}), "clean crossed pairing commits");
    expect(corewire::decide(square(3, {20, 0, 0, 0, 0, 20, 0, 20, 0}, 20), c).pairs == Pairs({{0, 0}, {1, 2}, {2, 1}}), "three copies commit together");
    expect(corewire::decide(square(2, {20, 0, 0, 20}, 20), Calibration()).pairs.empty(), "no calibration: nothing is decided");
    expect(corewire::decide(square(2, {20, 0, 0, 20}, 20), calibrated(1, 20, 29)).pairs.empty(), "29 windows: nothing is decided");
    expect(corewire::decide(square(2, {20, 20, 20, 20}, 20), c).pairs.empty(), "every pairing seen: refuse");
    expect(corewire::decide(square(2, {20, 8, 0, 20}, 20), c).pairs.empty(), "a third adjacency: refuse");
    expect(corewire::decide(square(2, {20, 0, 0, 0}, 20), c).pairs.empty(), "second pair unseen where 20 are expected: no join by elimination");
    expect(corewire::decide(square(2, {0, 0, 0, 0}, 0.2), c).pairs.empty(), "no templates: refuse");
    expect(corewire::decide(square(2, {2, 0, 0, 2}, 2), c).pairs.empty(), "two templates each: refuse");
    expect(corewire::decide(square(2, {400, 2, 1, 390}, 400), c).pairs.size() == 2, "deep, noise of half a percent: commit");
    expect(corewire::decide(square(2, {400, 0, 0, 390}, 400), c).pairs.size() == 2, "deep and clean: commit");
    expect(corewire::decide(square(2, {4000, 9, 7, 4100}, 4000), c).pairs.size() == 2, "a thousandfold plasmid: commit");
    expect(corewire::decide(square(2, {1000, 0, 0, 990}, 20), c).pairs.empty(), "fifty times the templates the depth allows (beyond any copy number asked): refuse");
    expect(corewire::decide(square(2, {8, 0, 0, 9}, 60), c).pairs.empty(), "a seventh of the templates the depth promises: refuse");
    Evidence far = square(2, {0, 0, 0, 0}, 0);
    expect(corewire::decide(far, c).pairs.empty(), "out of reach: refuse");
    // two pairs plus one more entry and exit that nothing links: the leftover must not merge by elimination
    expect(corewire::decide(square(3, {20, 0, 0, 0, 20, 0, 0, 0, 0}, 20), c).pairs.empty(), "an unproven leftover pair blocks the split");
    // a copy whose flanks the graph has lost: reads leave the core into an unknown base
    Evidence lost = square(2, {20, 0, 0, 1}, 20);
    lost.strayEntry = {0, 12};
    lost.strayExit = {0, 11};
    expect(corewire::decide(lost, c).pairs.empty(), "entry 1 leaves to an unknown exit: refuse");
    Evidence third = square(2, {20, 0, 0, 20}, 20);
    third.strayEntry = {11, 0};
    third.strayExit = {0, 0};
    expect(corewire::decide(third, c).pairs.empty(), "entry 0 also leaves to an unknown exit: it is not exclusive, refuse");
    expect(corewire::decide(square(2, {7, 0, 0, 7}, 7), c).pairs.empty(), "seven clean templates each: below the 100:1 bar, refuse");
}

void calibrationRules() {
    expect(corewire::calibrate({}).windows == 0, "no windows: not calibrated");
    expect(corewire::calibrate({}).rate.value() == 1.0 && corewire::calibrate({}).eta.value() == 0.02, "no windows: the priors");
    std::vector<Control> v;
    for (int i = 0; i < 4000; ++i) { const double e = 2 + i % 40; v.push_back({poisson(0.8 * e * gammaRate(5)), e, 0}); }
    const Calibration c = corewire::calibrate(v);
    expect(std::fabs(c.rate.value() - 0.8) < 0.02, "rate recovered");
    expect(std::fabs(c.rho.value() - 5) < 0.6, "dispersion recovered with the Poisson part removed");
    expect(c.eta.value() == 0.02, "clean windows do not push the noise below its prior");
    for (Control& x : v) x.stray = poisson(0.1 * x.observed);
    expect(corewire::calibrate(v).eta.value() > 0.09, "a chimeric library raises the noise");
}

// One window whose piece is not what its depth says (a long unitig with a second copy of its own in it, or a place that
// another genome shares) must not decide how sure the library's templates are at every core.
void oddWindows() {
    const std::mt19937 drawn = rng;           // the draws of the tests below stay what they were
    std::vector<Control> v;
    for (int i = 0; i < 1000; ++i) { const double e = 5 + i % 30; v.push_back({poisson(0.9 * e * gammaRate(20)), e, 0}); }
    const auto core = square(2, {10, 0, 0, 9}, 10);
    const Calibration clean = corewire::calibrate(v, true);
    expect(clean.rho.value() > 14 && clean.odd < 0.01, "a library without odd windows: its own spread");
    expect(corewire::decide(core, clean).pairs.size() == 2, "10 and 9 templates of 10, nothing against them: commit");
    for (const Control& odd : {Control{350, 33, 0}, Control{4, 142, 0}, Control{421, 33, 0}}) {
        std::vector<Control> w = v;
        w.push_back(odd);
        const Calibration c = corewire::calibrate(w, true);
        expect(std::fabs(c.rho.value() - clean.rho.value()) < 1, "one window in a thousand moves the spread: " + std::to_string(clean.rho.value()) + " to " + std::to_string(c.rho.value()));
        expect(std::fabs(c.rate.value() - clean.rate.value()) < 0.01, "one window in a thousand moves the rate");
        expect(corewire::decide(core, c).pairs == corewire::decide(core, clean).pairs, "one window in a thousand changes the verdict on a core");
    }
    // a library that is wide everywhere stays wide, with odd windows and without
    std::vector<Control> wide;
    for (int i = 0; i < 4000; ++i) { const double e = 2 + i % 40; wide.push_back({poisson(0.8 * e * gammaRate(4)), e, 0}); }
    expect(std::fabs(corewire::calibrate(wide, true).rho.value() - 4) < 0.5, "a wide library is not taken for a narrow one with odd windows");
    for (int i = 0; i < 40; ++i) wide.push_back({poisson(200), 20, 0});
    const Calibration c = corewire::calibrate(wide, true);
    expect(std::fabs(c.rho.value() - 4) < 0.7 && std::fabs(c.rate.value() - 0.8) < 0.03, "a hundredth of odd windows in a wide library");
    expect(corewire::calibrate({}, true).windows == 0 && corewire::calibrate({{5, 5, 0}}, true).windows == 1, "no window, one window");
    rng = drawn;
}

// Wrong commits on simulated cores: any table of up to 3 copies per arm pair, gamma local rate, noise.
void simulatedErrorRate() {
    for (const double depth : {0.3, 1.0, 10.0, 30.0, 100.0}) {
        const double m = depth * 0.7;   // templates per copy
        int right = 0, wrong = 0, possible = 0;
        const Calibration c = calibrated(1, 8);
        for (int it = 0; it < 1000; ++it) {
            const int n = it % 20 == 0 ? 3 : 2;
            std::vector<int> t(static_cast<size_t>(n * n), 0);
            const bool simple = it % 2 == 0;
            std::vector<int> p(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) p[static_cast<size_t>(i)] = i;
            draws::shuffle(p.begin(), p.end(), rng);
            for (int i = 0; i < n; ++i) t[static_cast<size_t>(i * n + p[static_cast<size_t>(i)])] = 1;
            if (!simple) for (int x = 0; x < 2; ++x) ++t[rng() % t.size()];
            Evidence e = square(n, std::vector<double>(t.size(), 0), m);
            const double g = gammaRate(8);
            for (size_t q = 0; q < t.size(); ++q) e.counts[q] = poisson(m * g * (t[q] ? t[q] : 0.005));
            const Decision d = corewire::decide(e, c);
            possible += simple;
            bool bad = false;
            for (const auto& x : d.pairs) for (int q = 0; q < n; ++q) {
                if (q != x.second && t[static_cast<size_t>(x.first * n + q)]) bad = true;
                if (q != x.first && t[static_cast<size_t>(q * n + x.second)]) bad = true;
            }
            if (d.pairs.empty()) continue;
            if (bad) ++wrong; else ++right;
        }
        std::printf("simulated cores, %5.1fx: split right %d, wrong %d (simple cores %d)\n", depth, right, wrong, possible);
        expect(wrong <= 0.01 * (right + wrong) + (right ? 1 : 0), "at most one split in a hundred is wrong at " + std::to_string(depth));
        if (depth < 2) expect(right + wrong == 0, "nothing is split at " + std::to_string(depth) + "x");
        if (depth >= 30) expect(right > 0.8 * possible, "most simple cores are split at " + std::to_string(depth) + "x");
    }
}

// Two copies of a 2 x half-long repeat with one variant base in its middle: A|C1|s|C2|B.
struct Genome {
    static constexpr int k = 77;
    std::string copy1, copy2, longer;
    UnitigGraph g;
    Genome(double d1, double d2, size_t half = 160) {
        const std::string A1 = dna(5000, 1) + "A", A2 = dna(5000, 2) + "C", B1 = "G" + dna(5000, 3), B2 = "T" + dna(5000, 4);
        const std::string c1 = dna(half, 5), c2 = dna(half, 6);
        longer = dna(60000, 7);
        copy1 = A1 + c1 + "A" + c2 + B1;
        copy2 = A2 + c1 + "G" + c2 + B2;
        const size_t a = A1.size(), ov = k - 1;
        auto add = [&](const std::string& s, double cov) { Unitig u; u.seq = s; u.coverage = cov; g.nodes.push_back(u); };
        g.setK(k);
        add(copy1.substr(0, a + ov), d1);                     // 0 A1
        add(copy2.substr(0, a + ov), d2);                     // 1 A2
        add(c1, d1 + d2);                                     // 2 first half
        add(copy1.substr(a + half - ov, 2 * ov + 1), d1);     // 3 variant arms
        add(copy2.substr(a + half - ov, 2 * ov + 1), d2);     // 4
        add(c2, d1 + d2);                                     // 5 second half
        add(copy1.substr(a + 2 * half + 1 - ov), d1);         // 6 B1
        add(copy2.substr(a + 2 * half + 1 - ov), d2);         // 7 B2
        add(longer, d1);                                      // 8 calibrates
        for (const auto& e : std::vector<std::pair<unsigned, unsigned>>{{0, 2}, {1, 2}, {2, 3}, {2, 4}, {3, 5}, {4, 5}, {5, 6}, {5, 7}})
            wpr::edge(g, e.first, e.second);
    }
    static std::string dna(size_t n, unsigned seed) {
        std::mt19937 r(seed);
        std::string s;
        for (size_t i = 0; i < n; ++i) s += "ACGT"[r() % 4];
        return s;
    }
    static void sample(std::vector<wpr::Pair>& out, const std::string& s, double kmerDepth) {
        const size_t read = 150;
        const double pairs = kmerDepth * static_cast<double>(s.size()) / (2.0 * (read - k + 1));
        draws::normal_distribution<double> ins(420, 70);
        for (int i = 0, n = static_cast<int>(poisson(pairs)); i < n; ++i) {
            const size_t f = static_cast<size_t>(std::max(160.0, ins(rng)));
            wpr::fragment(out, s, rng() % (s.size() - f), f, read);
        }
    }
    bool holds(const std::string& whole) const {
        for (const Unitig& u : g.nodes) if (!u.deleted && (u.seq == whole || reverseComplement(u.seq) == whole)) return true;
        return false;
    }
};

struct Outcome { corewire::Stats st; bool one, two, unchanged, valid; };
Outcome play(double d1, double d2, bool act, size_t half = 160) {
    Genome G(d1, d2, half);
    std::vector<wpr::Pair> p;
    Genome::sample(p, G.copy1, d1);
    Genome::sample(p, G.copy2, d2);
    Genome::sample(p, G.longer, d1);
    const auto reads = v3r::store(p, "core-wiring");
    const size_t before = G.g.nodes.size();
    Outcome o{};
    o.st = corewire::run(G.g, reads, 2, act, false);
    o.one = G.holds(G.copy1);
    o.two = G.holds(G.copy2);
    o.unchanged = G.g.nodes.size() == before && G.g.liveCount() == before;
    o.valid = G.g.validate().empty();
    std::printf("two-copy repeat 2 x %zu bp at %.1fx and %.1fx: windows=%d rate=%.2f rho=%.1f split=%zu copies=%zu whole=%d%d\n",
                half, d1, d2, o.st.windows, o.st.rate, o.st.rho, o.st.split, o.st.copies, o.one, o.two);
    return o;
}

void graphRule() {
    for (const auto& d : std::vector<std::pair<double, double>>{{30, 30}, {100, 100}, {60, 15}, {30, 100}}) {
        const Outcome o = play(d.first, d.second, true);
        expect(o.valid && o.one && o.two, "both copies come out whole, each with its own variant base");
    }
    for (const auto& d : std::vector<std::pair<double, double>>{{0.3, 0.3}, {1, 1}, {30, 0.3}, {30, 1}}) {
        const Outcome o = play(d.first, d.second, true);
        expect(o.valid && o.unchanged, "too thin to tell: the graph is untouched");
    }
    const Outcome far = play(40, 40, true, 1200);
    expect(far.unchanged, "halves longer than any insert: untouched");
    const Outcome audit = play(30, 30, false);
    expect(audit.unchanged && audit.st.split > 0, "audit counts the splits and changes nothing");
}

void splitting() {
    Genome G(30, 30);
    corewire::splitCore(G.g, 2, {{0, 1}});   // A1 with the G arm (deliberately the wrong one): the rest stays
    expect(G.g.validate().empty(), "links stay two-sided after a partial split");
    expect(!G.g.nodes[2].deleted && G.g.nodes[2].ends[0].size() == 1 && G.g.nodes[2].ends[1].size() == 1, "the shared core keeps the other pair");
    double cov = G.g.nodes[2].coverage + G.g.nodes.back().coverage;
    expect(std::fabs(cov - 60) < 1e-9, "the core's depth is shared out, not duplicated");
}

// One genome with two copies in a row, X C p C Z (one K. pneumoniae isolate, 204 letters from copy to copy): fragments hold X and Z, which look
// tied to each other. Cut that way the genome loses a copy and p becomes a ring.
void copiesInARow() {
    for (const size_t unit : {size_t{104}, size_t{3000}}) {
        const std::string X = Genome::dna(5000, 1) + "A", Z = "G" + Genome::dna(5000, 3), c = Genome::dna(100, 5);
        std::string p = "T" + Genome::dna(unit, 9) + "C", q = p;
        q[unit / 2] = q[unit / 2] == 'A' ? 'C' : 'A';                            // a second version of p: its two ends are two unitigs
        const size_t ov = Genome::k - 1, mid = unit / 2;
        const std::string whole = X + c + p + c + Z, other = X + c + q + c + Z;
        UnitigGraph g;
        g.setK(Genome::k);
        auto add = [&](const std::string& s, double cov) { Unitig u; u.seq = s; u.coverage = cov; g.nodes.push_back(u); };
        const size_t a = X.size() + c.size();                                    // where p begins
        const std::string far = Genome::dna(30000, 7) + p + Genome::dna(30000, 8);  // p elsewhere too: its words prove nothing
        add(whole.substr(0, X.size() + ov), 30);                                 // 0 X
        add(c, 60);                                                              // 1 the core
        add(whole.substr(a - ov, mid + ov), 30);                                 // 2 p up to the version
        add(whole.substr(a + mid - ov, 2 * ov + 1), 15);                         // 3, 4 the versions
        add(other.substr(a + mid - ov, 2 * ov + 1), 15);
        add(whole.substr(a + mid + 1, p.size() - mid - 1 + ov), 30);             // 5 p after it
        add(whole.substr(a + p.size() + c.size() - ov), 30);                     // 6 Z
        add(far, 30);                                                            // 7 calibrates
        for (const auto& e : std::vector<std::pair<unsigned, unsigned>>{{0, 1}, {5, 1}, {1, 2}, {1, 6}, {2, 3}, {2, 4}, {3, 5}, {4, 5}}) wpr::edge(g, e.first, e.second);
        expect(g.validate().empty(), "copies in a row: a valid graph");
        expect(corewire::comesBack(g, 1, 700) == (unit < 700), "a way out leads back into the core within a fragment, or not");
        std::vector<wpr::Pair> r;
        Genome::sample(r, whole, 15);
        Genome::sample(r, other, 15);
        Genome::sample(r, far, 30);
        const auto reads = v3r::store(r, "core-row");
        const size_t before = g.liveCount();
        const corewire::Stats st = corewire::run(g, reads, 2, true, false, true);
        std::printf("copies in a row, unit %zu: split=%zu asked=%zu not asked=%zu\n", unit, st.split, st.chains, st.inRow);
        const std::string lost = X.substr(X.size() - 100) + c + Z.substr(0, 100);
        bool cut = false;
        for (const Unitig& u : g.nodes) cut = cut || (!u.deleted && (u.seq.find(lost) != std::string::npos || reverseComplement(u.seq).find(lost) != std::string::npos));
        expect(!cut, "no copy is cut out of a row");
        expect(unit > 700 || g.liveCount() == before, "a row within one fragment is left whole");
        expect(st.inRow == (unit < 700 ? 1u : 0u), "and counted");
    }
    // 999 fragments of 400 letters and one false pair of 30,000: the false one must not make a row of everything
    const std::vector<std::pair<int, double>> lengths{{400, 0.999}, {30000, 0.001}};
    expect(corewire::rowReach(lengths, 0.1, 0, 8) == 0, "no templates: nothing a row could explain");
    const size_t few = corewire::rowReach(lengths, 0.1, 1, 8), some = corewire::rowReach(lengths, 0.1, 12, 8), many = corewire::rowReach(lengths, 0.1, 25, 8);
    std::printf("a row explains 1 template up to %zu letters, 12 up to %zu, 25 up to %zu\n", few, some, many);
    expect(few > 1000 && some > 150 && some < 400 && many < some, "the more templates, the nearer the two copies must lie");
    expect(corewire::rowReach(lengths, 0.1, 500, 8) == 0, "more than one place can give: no row explains them");
    Genome G(30, 30);
    expect(!corewire::comesBack(G.g, 2, 100000) && !corewire::comesBack(G.g, 5, 100000), "two copies at two places do not come back");
}

// A third real path, entry 0 -> exit 1, thinner than the two pairs. 300 cores a row.
void thinPaths() {
    Calibration c = calibrated(1, 8, 1500);
    const corewire::Contrary clean{20000, 60};   // three strays in a thousand, over the other cores
    expect(corewire::strayRate({0, 0}, c) == c.eta.value(), "no other core: the solver's noise, as before");
    expect(corewire::strayRate({100, 0}, c) == c.eta.value(), "a hundred clean templates prove no lower rate");
    expect(corewire::strayRate({20000, 0}, c) > 1e-4 && corewire::strayRate({20000, 0}, c) < 2e-4, "no stray seen is not a zero rate");
    expect(corewire::strayRate({1000, 500}, c) == c.eta.value(), "never above the solver's noise");
    const Pairs own{{0, 0}, {1, 1}};
    const corewire::Contrary x = corewire::contradictions(square(3, {9, 2, 0, 1, 8, 0, 0, 0, 7}, 9), own);
    expect(x.carried == 17 && x.contrary == 3, "only cells in the row or column of a pair count");
    expect(!corewire::hidesThinPath(square(2, {150, 1, 0, 160}, 150), own, 0.004), "one stray in 310 is noise");
    expect(corewire::hidesThinPath(square(2, {150, 9, 0, 160}, 150), own, 0.004), "nine are a path");
    expect(corewire::hidesThinPath(square(2, {150, 0, 9, 160}, 150), own, 0.004), "in either cell");
    expect(!corewire::hidesThinPath(square(3, {150, 0, 0, 0, 160, 0, 0, 0, 0}, 150), own, 0.004), "an empty rest is not a path");
    expect(!corewire::hidesThinPath(square(2, {30, 0, 0, 30}, 30), own, 1e-9), "no template against the pairs: nothing to hide");
    // One template in twenty goes a third way, at any depth; at a rate of 2 % that is no noise, 2 % are.
    int blind = 0, seen = 0, noise = 0;
    for (const bool deep : {false, true}) {
        if (deep) setenv("TESSERACT_DEEP_THIN_PATH", "1", 1);
        for (const double m : {3e3, 1e4, 3e4, 1e5, 1e6}) {
            (deep ? seen : blind) += corewire::hidesThinPath(square(2, {m, 0.05 * m, 0, m}, m), own, 0.02);
            if (deep) noise += corewire::hidesThinPath(square(2, {m, 0.04 * m, 0.04 * m, m}, m), own, 0.02);
        }
    }
    unsetenv("TESSERACT_DEEP_THIN_PATH");
    expect(blind == 2 && seen == 5 && noise == 0, "a thin path is seen in a core of a million templates too");
    expect(fired::count(fired::DeepThinPath) == 3, "and the log names the three that were overlooked");
    std::printf("third path   templates per copy   share   split before   split now\n");
    for (const double m : {0.3, 1.0, 10.0, 40.0, 100.0, 300.0}) for (const double f : {0.0, 0.03, 0.1, 0.3}) {
        int before = 0, now = 0;
        for (int it = 0; it < 300; ++it) {
            const double g = gammaRate(8);
            const double real = poisson(m * g * f), third = real + poisson(0.003 * 2 * m * g);
            const Evidence e = square(2, {poisson(m * g), third, poisson(0.003 * 2 * m * g), poisson(m * g)}, m);
            const Decision d = corewire::decide(e, c);
            if (d.pairs.empty()) continue;
            ++before;
            now += !corewire::hidesThinPath(e, d.pairs, corewire::strayRate(clean, c));
        }
        std::printf("%31.1f %7.2f %14d %11d\n", m, f, before, now);
        if (f == 0) expect(now >= 0.9 * before, "without a third path few splits are lost");
        if (m == 300 && f >= 0.03) expect(now <= 0.15 * 300, "at 300 templates a path of 3 % is seen in most cores");
        if (m >= 40 && f >= 0.1) expect(now <= 0.2 * 300, "a path of 10 % is seen from 40 templates");
    }
}

// The same on the graph: a molecule that enters with copy 1 and leaves with copy 2.
void thinPathOnGraph() {
    for (const double third : {0.0, 12.0}) {
        Genome G(200, 200, 100);
        std::vector<wpr::Pair> p;
        Genome::sample(p, G.copy1, 200);
        Genome::sample(p, G.copy2, 200);
        Genome::sample(p, G.longer, 60);
        const size_t mid = 5001 + 100;
        if (third > 0) Genome::sample(p, G.copy1.substr(0, mid + 1) + G.copy2.substr(mid + 1), third);
        const auto reads = v3r::store(p, "core-thin");
        const corewire::Stats st = corewire::run(G.g, reads, 2, true, false);
        const bool whole = G.holds(G.copy1) && G.holds(G.copy2);
        std::printf("third molecule at %.0fx beside 200x: split=%zu thin=%zu whole=%d\n", third, st.split, st.thin, whole);
        expect(third > 0 ? !whole && st.thin > 0 : whole && st.thin == 0,
               third > 0 ? "a thin third path keeps its core whole, and is reported" : "without it both copies come out");
        expect(G.g.validate().empty(), "valid graph");
    }
}

void fragmentLength() {
    std::vector<uint64_t> facing(1000, 0), parallel(1000, 0);
    for (size_t x = 30; x < 80; ++x) facing[x] = 5000;
    expect(corewire::longestFragmentBin(facing, parallel) == 79, "the end of a clean distribution");
    for (size_t x = 0; x < 1000; ++x) { facing[x] += 1; parallel[x] = 2; }
    const size_t mixed = corewire::longestFragmentBin(facing, parallel);
    expect(mixed >= 79 && mixed < 90, "false pairs at any distance do not stretch it");
    for (size_t x = 80; x < 400; ++x) facing[x] += 50;
    const size_t tail = corewire::longestFragmentBin(facing, parallel);
    expect(tail >= 385 && tail < 410, "a real tail beyond 1500 bases is kept");
    {   // a library of 200 to 360 letters, and 13 kb that one of two genomes lacks
        std::vector<uint64_t> f(1700, 0);
        for (size_t x = 25; x < 46; ++x) f[x] = 6000 - 700 * static_cast<uint64_t>(std::abs(static_cast<int>(x) - 34) / 2);
        const size_t alone = corewire::lastFragmentBin(f);
        for (size_t x : {150, 151, 210, 211, 212, 360, 1636, 1637, 1638, 1640, 1645}) f[x] += 3;
        const size_t with = corewire::lastFragmentBin(f);
        std::printf("the last fragment: %zu without far pairs, %zu with them\n", alone, with);
        expect(alone >= 45 && alone <= 47 && with >= 44 && with <= 47, "pairs over a piece that one genome lacks are no fragments of 13 kb");
        std::vector<uint64_t> slow(400, 0);
        for (size_t x = 30; x < 400; ++x) slow[x] = static_cast<uint64_t>(100000 * std::exp(-0.02 * static_cast<double>(x - 30)));
        expect(corewire::lastFragmentBin(slow) > 330, "a library with a long tail keeps it");
        expect(corewire::lastFragmentBin({}) == 0, "no pairs: no length");
    }
    expect(corewire::longestFragmentBin({}, {}) == 0 && corewire::longestFragmentBin({1, 0, 0}, {}) == 0, "no pairs, or one: no length");
}

// Fragments of 2500 +- 200 bases: the model must hold them, and the answer must not depend on the threads.
void longFragmentsAndThreads() {
    Genome G(60, 60);
    G.longer = Genome::dna(300000, 7);
    G.g.nodes[8].seq = G.longer;
    std::vector<wpr::Pair> p;
    draws::normal_distribution<double> ins(2500, 200);
    for (const std::string* s : {&G.copy1, &G.copy2, &G.longer})
        for (int i = 0, n = static_cast<int>(60.0 * static_cast<double>(s->size()) / 148); i < n; ++i) {
            const size_t f = static_cast<size_t>(std::max(160.0, ins(rng)));
            wpr::fragment(p, *s, rng() % (s->size() - f), f, 150);
        }
    const auto reads = v3r::store(p, "core-long");
    std::vector<std::string> first;
    double rate = 0;
    for (const int threads : {1, 2, 7, 24}) {
        UnitigGraph g = G.g;
        const corewire::Stats st = corewire::run(g, reads, threads, true, false);
        std::vector<std::string> now;
        for (const Unitig& u : g.nodes) if (!u.deleted) now.push_back(u.seq);
        if (threads == 1) {
            first = now;
            rate = st.rate;
            std::printf("fragments of 2500 bp: max_insert=%d windows=%d rate=%.3f split=%zu\n", st.maxInsert, st.windows, st.rate, st.split);
            expect(st.maxInsert > 2800 && st.maxInsert < 3600, "long fragments are in the model");
            expect(st.split == 2 && g.validate().empty(), "and the cores are split with them");
        }
        expect(now == first && st.rate == rate, "same result, to the last bit, with " + std::to_string(threads) + " threads");
    }
}

// The two halves are k - 1 letters long: no word of k is shared, and the pieces meet in nothing but the overlap (TESSERACT_STRAIN_CHAIN, 1).
void sharedStretchWithoutAPiece() {
    for (const auto& d : std::vector<std::pair<double, double>>{{30, 30}, {40, 15}, {0.3, 0.3}}) for (const char* flag : {"0", "1"}) {
        Genome G(d.first, d.second, Genome::k - 1);
        for (const uint32_t u : {2u, 5u}) {
            const std::vector<Link> in = G.g.nodes[u].ends[0], out = G.g.nodes[u].ends[1];
            G.g.deleteNode(u);
            for (const Link& a : in) for (const Link& b : out) {
                G.g.nodes[a.to].ends[a.toEnd].push_back(b);
                G.g.nodes[b.to].ends[b.toEnd].push_back(a);
            }
        }
        G.g.removeDeleted();
        const size_t before = G.g.liveCount();
        std::vector<wpr::Pair> p;
        Genome::sample(p, G.copy1, d.first);
        Genome::sample(p, G.copy2, d.second);
        Genome::sample(p, G.longer, d.first);
        const auto reads = v3r::store(p, "core-wiring");
        setenv("TESSERACT_STRAIN_CHAIN", flag, 1);
        const corewire::Stats st = corewire::run(G.g, reads, 2, true, false, true);
        unsetenv("TESSERACT_STRAIN_CHAIN");
        const bool deep = d.first > 1, on = flag[0] == '1';
        expect(G.g.validate().empty(), "stretches of k - 1 letters: the graph is valid afterwards");
        expect(st.bare == (on ? 2u : 0u), "stretches of k - 1 letters: both are found, and only with the switch");
        if (on && deep) expect(G.holds(G.copy1) && G.holds(G.copy2) && st.bareLeft == 0, "stretches of k - 1 letters: both copies come out whole");
        else if (!deep) expect(G.g.liveCount() == before && st.split == 0, "stretches of k - 1 letters: untouched without reads");
        // Without the switch the arm between two such stretches has two ways in and two out and passes for a shared piece: each genome gets
        // a copy of either letter, one of them false.
        else expect(G.g.liveCount() > before - 3, "stretches of k - 1 letters: not solved without the switch");
    }
}

// Two related molecules, 12x and 36x: 200 letters that both have, 300 of its own to each, and so on for sixteen places. Between the last two a piece of
// 2,000 letters. Either both have it, or each has its own version and the thin one's has broken off in the graph: a piece of its own without a link,
// and the way between the shared stretches is the deep one's alone. The depths of the arms are the same in both cases.
void ownVersionBrokenOff() {
    constexpr int places = 16;
    constexpr size_t ov = Genome::k - 1, half = 200, arm = 300, inner = 2000;
    for (const bool shared : {true, false}) for (const char* flag : {"0", "1"}) {
        const auto version = [](std::string s, unsigned seed) {              // one letter in twenty another one, the first and the last of them all
            std::mt19937 r(seed);
            for (size_t i = 0; i < s.size(); i += i + 20 < s.size() ? 20 : std::max<size_t>(1, s.size() - 1 - i)) s[i] = "CGTA"[std::string("ACGT").find(s[i])];
            return s;
        };
        std::string text[2];                                               // the thin one and the deep one
        std::vector<std::array<size_t, 2>> cores;                          // from, to: the same in both
        UnitigGraph g;
        g.setK(Genome::k);
        auto add = [&](const std::string& s, double cov) { Unitig u; u.seq = s; u.coverage = cov; g.nodes.push_back(u); };
        const std::string first = Genome::dna(3000, 100), last = Genome::dna(3000, 101), mid = Genome::dna(inner, 102);
        text[1] = first; text[0] = version(first, 1);
        for (int i = 0; i < places; ++i) {
            const size_t from = text[1].size();
            std::string c = Genome::dna(half, 200 + static_cast<unsigned>(i)), d = c;
            if (i + 1 == places) {
                const std::string end = Genome::dna(half, 199);
                d = c + (shared ? mid : version(mid, 2)) + end;
                c += mid + end;
            }
            text[1] += c; text[0] += d;
            cores.push_back({from, text[1].size()});
            const std::string x = i + 1 == places ? last : Genome::dna(arm, 300 + static_cast<unsigned>(i));
            text[1] += x; text[0] += version(x, 3);
        }
        std::vector<unsigned> before;                                        // the two arms in front of the next core
        const double depth[2] = {12, 36};
        for (size_t i = 0; i <= cores.size(); ++i) {
            const size_t from = i ? cores[i - 1][1] - ov : 0, to = i < cores.size() ? cores[i][0] + ov : text[1].size();
            const unsigned a = static_cast<unsigned>(g.nodes.size());
            for (int m = 0; m < 2; ++m) { add(text[m].substr(from, to - from), depth[m]); if (i) wpr::edge(g, a - 1, a + static_cast<unsigned>(m)); }
            if (i == cores.size()) break;
            const bool alone = i + 1 == cores.size() && !shared;
            add(text[1].substr(cores[i][0], cores[i][1] - cores[i][0]), alone ? 36 : 48);
            wpr::edge(g, a, a + 2);
            wpr::edge(g, a + 1, a + 2);
        }
        if (!shared) add(text[0].substr(cores.back()[0] + half, inner - 30), 12);   // a few letters before the next shared stretch it ends
        add(Genome::dna(60000, 7), 30);                                      // calibrates
        expect(g.validate().empty(), "own version broken off: a valid graph");
        std::vector<wpr::Pair> p;
        for (int m = 0; m < 2; ++m) Genome::sample(p, text[m], depth[m]);
        Genome::sample(p, g.nodes.back().seq, 30);
        const auto reads = v3r::store(p, "core-through");
        setenv("TESSERACT_STRAIN_THROUGH", flag, 1);
        const corewire::Stats st = corewire::run(g, reads, 2, true, false, true);
        unsetenv("TESSERACT_STRAIN_THROUGH");
        // both ends of the piece, with the thin one's letters outside and the deep one's inside
        const size_t a = cores.back()[0], b = cores.back()[1];
        const auto stands = [&](const std::string& s) { bool y = false; for (const Unitig& u : g.nodes) y = y || (!u.deleted && (u.seq.find(s) != std::string::npos || reverseComplement(u.seq).find(s) != std::string::npos)); return y; };
        const bool left = stands(text[0].substr(a - 100, 100) + text[1].substr(a, half + 100)), right = stands(text[1].substr(b - half - 100, half + 100) + text[0].substr(b, 100));
        const bool deep = stands(text[1].substr(a - 100, b - a + 200));
        std::printf("a piece of 2,400 letters, %s, through=%s: split=%zu by the chain=%zu thin one led through=%d%d deep one whole=%d\n", shared ? "both have it" : "the thin one's own version broke off", flag, st.split,
                    st.phased, left, right, deep);
        expect(g.validate().empty(), "own version broken off: valid afterwards");
        if (shared) expect(left && right && deep, std::string("both genomes hold the piece: both are led through it, with STRAIN_THROUGH=") + flag);
        else if (flag[0] == '0') expect(left && right, "the depths alone lead the thin one into the deep one's letters");
        else expect(!left && !right, "no read of the thin one goes in there: it does not get the deep one's letters");
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    pureDecisions();
    calibrationRules();
    oddWindows();
    simulatedErrorRate();
    splitting();
    graphRule();
    copiesInARow();
    thinPaths();
    thinPathOnGraph();
    fragmentLength();
    longFragmentsAndThreads();
    sharedStretchWithoutAPiece();
    ownVersionBrokenOff();
    std::printf("test_core_wiring: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
