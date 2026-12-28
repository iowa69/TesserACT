// The gap posterior: its formulas against integration and enumeration, its decisions from 0.3x to
// 100x, its refusals, and whole graphs with known truth.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>
#include <unistd.h>

#include "steady_draws.h"
#include "gap_posterior.h"
#include "graph.h"
#include "seqio.h"
#include "test_env.h"

using namespace ts;
using namespace ts::gappost;
namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::fprintf(stderr, "FAIL: %s\n", what.c_str()); }
}
std::mt19937 rng(20471);
double unit() { return draws::uniform_real_distribution<double>(0, 1)(rng); }
std::string bases(size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() % 4];
    return s;
}
InsertModel normalInserts(double mean, double sd) {
    std::vector<uint64_t> h(5001, 0);
    draws::normal_distribution<double> d(mean, sd);
    for (int i = 0; i < 200000; ++i) { const double x = d(rng); if (x >= 80 && x <= 5000) ++h[static_cast<size_t>(x)]; }
    return fitInserts(h);
}
// Total weight of all matchings, with and without the pair (0, 1).
double matchings(const std::vector<std::vector<double>>& w, unsigned used, bool joined, bool& want) {
    size_t i = 0;
    while (i < w.size() && (used >> i & 1)) ++i;
    if (i == w.size()) return joined == want ? 1 : 0;
    double z = matchings(w, used | 1u << i, joined, want);
    for (size_t j = i + 1; j < w.size(); ++j)
        if (!(used >> j & 1)) z += w[i][j] * matchings(w, used | 1u << i | 1u << j, joined || (i == 0 && j == 1), want);
    return z;
}

struct Case { double depth; std::vector<gappost::Link> links; std::string tail, head; double nullMean = 1e-3; double floor = 1e-3; double structural = 1e-6; };
double posterior(const Case& c, const InsertModel& ins, int* overlap = nullptr) {
    PairInput in;
    in.links = c.links;
    in.lambdaPerBase = c.depth / 400;       // fragments of 400 bases
    in.nullMean = c.nullMean;
    in.structural = c.structural;
    in.prior = 1.0 / 130;
    in.k = 127;
    in.tail = c.tail;
    in.head = c.head;
    in.floorNull.assign(126, c.floor);
    const PairWeight w = weighPair(in, ins);
    if (overlap) *overlap = w.overlap;
    return w.best / (w.total + 1);
}

struct Pair { std::string a, b; };
SequenceStore store(const std::vector<Pair>& pairs) {
    const auto dir = std::filesystem::temp_directory_path() / ("gap-posterior-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    {
        std::ofstream f(dir / "1.fa"), s(dir / "2.fa");
        for (size_t i = 0; i < pairs.size(); ++i) {
            f << ">" << i << "\n" << pairs[i].a << "\n";
            s << ">" << i << "\n" << pairs[i].b << "\n";
        }
    }
    SequenceStore out;
    Library lib;
    lib.r1 = (dir / "1.fa").string();
    lib.r2 = (dir / "2.fa").string();
    std::string error;
    if (!out.load({lib}, 1, error)) { std::fprintf(stderr, "load: %s\n", error.c_str()); std::exit(2); }
    std::filesystem::remove_all(dir);
    return out;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();

    // ---- formulas
    check(std::fabs(poissonUpper95(0) - 2.99573) < 1e-4, "no event still has an upper limit of 3.0");
    check(std::fabs(poissonUpper95(1) - 4.74386) < 1e-4, "upper limit after one event");
    for (double l : {0.05, 0.3, 1.0, 10.0, 100.0, 1000.0}) {
        double all = 0;
        for (uint64_t n = 0; n < 6000; ++n) all += thinnedPoisson(n, l);
        check(std::fabs(all - 1) < 1e-6, "thinned counts sum to one at " + std::to_string(l));
        for (uint64_t n : {0, 1, 2, 7}) {
            double sum = 0;
            const int steps = 200000;
            for (int i = 0; i < steps; ++i) {
                const double m = l * (i + 0.5) / steps;
                sum += std::exp(static_cast<double>(n) * std::log(m) - m - std::lgamma(n + 1.0)) / steps;
            }
            check(std::fabs(sum - thinnedPoisson(n, l)) < 1e-5 * std::max(sum, 1e-3), "thinned Poisson equals the integral");
        }
    }
    for (int trial = 0; trial < 300; ++trial) {
        std::vector<std::vector<double>> w(6, std::vector<double>(6, 0));
        for (int i = 0; i < 6; ++i) for (int j = i + 1; j < 6; ++j) w[i][j] = w[j][i] = unit() < 0.5 ? 0 : std::exp(8 * unit() - 4);
        w[0][1] = w[1][0] = std::exp(10 * unit() - 3);
        double ra = 0, rb = 0;
        for (int j = 2; j < 6; ++j) { ra += w[0][j]; rb += w[1][j]; }
        bool yes = true, no = false;
        const double with = matchings(w, 0, false, yes), without = matchings(w, 0, false, no);
        const double exact = with / (with + without), bound = matchingLowerBound(w[0][1], ra, rb);
        check(bound <= exact * (1 + 1e-12), "bound never exceeds the enumerated probability");
        // The same two ends at a second distance: that weight joins the matchings without the first.
        const double other = std::exp(6 * unit() - 3);
        check(matchingLowerBound(w[0][1], ra, rb, other) <= with / (with + without + with / w[0][1] * other) * (1 + 1e-12),
              "bound holds with a second distance");
        if (ra == 0 || rb == 0) check(exact - bound < 0.75, "bound is not vacuous");
    }

    // ---- one pair of ends, 0.3x to 100x
    const InsertModel ins = normalInserts(400, 100);
    const double bar = kJoinOdds / (kJoinOdds + 1);
    const std::string left = bases(108), shared = bases(18), right = bases(108);
    const std::string tail = left + shared, head = shared + right;
    const gappost::Link cross{true, -18}, pairFit{false, 418}, pairOff{false, 1400};
    for (double depth : {0.3, 1.0, 10.0, 30.0, 100.0}) {
        int ov = -1;
        const double one = posterior({depth, {cross}, tail, head}, ins, &ov);
        const double none = posterior({depth, {}, tail, head}, ins);
        const double loose = posterior({depth, {pairFit}, tail, head}, ins);
        std::printf("  depth %6.1f: one crossing read %.5f (overlap %d), one pair %.5f, no fragment %.5f\n", depth, one, ov, loose, none);
        // At 100x about 84 fragments should cross: a single one is then weak, three are not.
        const double three = posterior({depth, {cross, cross, cross}, tail, head}, ins);
        std::printf("                three crossing reads %.5f\n", three);
        check(ov == 18, "the overlap found is the true one");
        check(depth < 50 ? one >= bar : one < bar, "one crossing read joins up to 30x");
        check(three >= bar || depth < 1, "three crossing reads join");
        check(none < bar, "sequence without a fragment never joins");
        check(posterior({depth, {pairOff}, tail, head}, ins) < bar, "a pair whose insert does not fit never joins");
        check(posterior({depth, {{true, 25}}, tail, head}, ins) < bar, "a read that states a real gap refuses the overlap");
        check(posterior({depth, {cross}, bases(126), bases(126)}, ins) < bar, "a read without a matching overlap never joins");
        check(posterior({depth, {cross}, tail, head, 1.0, 1.0, 1.0}, ins) < bar, "no calibration: rates of one refuse");
    }
    check(posterior({0, {cross}, tail, head}, ins) < bar, "no depth, no expectation, no join");
    check(posterior({30, {cross}, tail, head, 1e-3, 1e-3, 1.0}, ins) < bar, "unknown rate of false places refuses");
    // Pairs alone can be enough when the overlap is rare; then the insert has to fit.
    check(posterior({30, {pairFit, pairFit, pairFit}, tail, head, 1e-3, 1e-7}, ins) >= bar, "fitting pairs and a rare overlap join");
    check(posterior({30, {pairOff, pairOff, pairOff}, tail, head, 1e-3, 1e-7}, ins) < bar, "pairs too long for the overlap refuse it");
    std::string at;
    for (int i = 0; i < 63; ++i) at += "AT";
    check(posterior({30, {pairFit, pairFit}, at, at, 1e-3, 1e-2}, ins) < bar, "a repeat that overlaps at many lengths stays open on pairs");
    std::string wrong = head;
    wrong[5] = wrong[5] == 'A' ? 'C' : 'A';
    check(posterior({30, {cross}, tail, wrong}, ins) < bar, "ends that disagree in one base are left to others");

    // ---- whole graphs: a random genome broken at known places, false pairs mixed in
    size_t right1 = 0, wrong1 = 0, openings = 0, badBase = 0;
    for (double depth : {0.3, 1.0, 10.0, 30.0, 100.0}) {
        size_t good = 0, places = 0;
        for (int rep = 0; rep < (depth < 50 ? 6 : 2); ++rep) {
            const std::string genome = bases(400000);
            const int k = 77;
            UnitigGraph g;
            g.setK(k);
            std::vector<size_t> cuts;
            size_t from = 0;
            for (size_t c = 40000; c < genome.size(); c += 40000) {
                const size_t ov = rng() % 40;
                Unitig u;
                u.seq = genome.substr(from, c + ov - from);
                u.coverage = depth;
                g.nodes.push_back(u);
                cuts.push_back(c);
                from = c;
            }
            Unitig u;
            u.seq = genome.substr(from);
            u.coverage = depth;
            g.nodes.push_back(u);
            for (size_t i = 0; i < g.nodes.size(); i += 2) g.nodes[i].seq = reverseComplement(g.nodes[i].seq);
            draws::normal_distribution<double> insert(400, 80);
            std::vector<Pair> pairs;
            const size_t fragments = static_cast<size_t>(depth * static_cast<double>(genome.size()) / 400);
            // The rest of the library: another replicon at 30x, so that rates can be measured at 0.3x too.
            const std::string other = bases(400000);
            u.seq = other;
            g.nodes.push_back(u);
            auto draw = [&](const std::string& s, size_t count, bool thin) {
                for (size_t i = 0; i < count; ++i) {
                    const size_t len = static_cast<size_t>(std::max(160.0, insert(rng)));
                    const size_t at0 = rng() % (s.size() - len);
                    if (thin) {
                        bool hit = false;
                        for (size_t c : cuts) hit |= at0 < c + 40 && at0 + len > c;
                        if (hit && unit() < 0.9) continue;       // the dropout
                    }
                    std::string a = s.substr(at0, 150), b = reverseComplement(s.substr(at0 + len - 150, 150));
                    if (unit() < 0.002) b = genome.substr(rng() % (genome.size() - 150), 150);   // chimera
                    if (rng() & 1) std::swap(a, b);
                    pairs.push_back({a, b});
                }
            };
            draw(genome, fragments, true);
            draw(other, 30000, false);
            const SequenceStore reads = store(pairs);
            closeGapsByPosterior(g, reads, 3, 1);
            check(g.validate().empty(), "graph stays valid");
            places += cuts.size();
            for (const Unitig& x : g.nodes) {
                if (x.deleted) continue;
                const std::string r = reverseComplement(x.seq);
                size_t p = genome.find(x.seq);
                if (p == std::string::npos) p = genome.find(r);
                if (p == std::string::npos && x.seq != other && r != other) { ++wrong1; ++badBase; continue; }
                if (p == std::string::npos) continue;
                for (size_t c : cuts) if (p < c - 1000 && p + x.seq.size() > c + 1000) ++good;
            }
        }
        std::printf("  graphs at %5.1fx: %zu of %zu places joined right\n", depth, good, places);
        right1 += good;
        openings += places;
        if (depth >= 10) check(good > 0, "dropouts are closed at " + std::to_string(depth));
    }
    std::printf("  graphs: %zu of %zu right, %zu wrong\n", right1, openings, wrong1);
    check(wrong1 == 0 && badBase == 0, "no wrong join and no wrong base");

    // ---- the same two ends, with and without another way around the gap in the graph
    for (const int loop : {0, 1, 2}) {              // none, a tandem copy, the weak arm of a bubble
        const int k = 77;
        const size_t K1 = 76;
        const std::string far1 = bases(60000), core = bases(200), far2 = bases(60000), extra = bases(120);
        UnitigGraph g;
        g.setK(k);
        auto node = [&](const std::string& s) { Unitig u; u.seq = s; u.coverage = 30; g.nodes.push_back(u); };
        auto join = [&](unsigned a, unsigned ae, unsigned b, unsigned be) {
            g.nodes[a].ends[ae].push_back({b, static_cast<uint8_t>(be)});
            g.nodes[b].ends[be].push_back({a, static_cast<uint8_t>(ae)});
        };
        // far1 - core - far2 is the genome; a minority of molecules read core extra core.
        const std::string before = loop == 2 ? far1 : core, after = loop == 2 ? far2 : core;
        const std::string minority = before.substr(before.size() - 200) + extra + after.substr(0, 200);
        const std::string a = before.substr(before.size() - K1) + extra.substr(0, 70), b = extra.substr(50) + after.substr(0, K1);
        if (loop == 2) { node(far1); node(far1.substr(far1.size() - K1) + far2.substr(0, K1)); node(far2); }
        else { node(far1 + core.substr(0, K1)); node(core); node(core.substr(200 - K1) + far2); }
        node(a); node(b);
        if (loop) { join(0, 1, 1, 0); join(1, 1, 2, 0); }
        if (loop == 1) { join(1, 1, 3, 0); join(4, 1, 1, 0); }
        else if (loop == 2) { join(0, 1, 3, 0); join(4, 1, 2, 0); }
        else { g.nodes[1].deleted = true; g.nodes[0].seq = far1; g.nodes[2].seq = far2; }
        // The rest of the genome, so that the rates of false links and overlaps can be measured. Two of
        // these unitigs are a decoy: unrelated ends that share 12 bases and one chimeric pair.
        std::vector<std::string> world{far1, far2};
        for (int i = 0; i < 60; ++i) { world.push_back(bases(20000)); node(world.back()); }
        const std::string dl = bases(9000), dr = bases(9000), dw = bases(12);
        node(dl + dw); node(dw + dr);
        std::vector<Pair> pairs{{dl.substr(8790, 150), reverseComplement(dr.substr(100, 150))}};
        for (int i = 0; i < 60000; ++i) {
            const std::string& s = world[rng() % world.size()];
            const size_t len = 350 + rng() % 100, at0 = rng() % (s.size() - len);
            pairs.push_back({s.substr(at0, 150), reverseComplement(s.substr(at0 + len - 150, 150))});
        }
        for (size_t at0 : {130, 141, 152}) pairs.push_back({minority.substr(at0, 200), reverseComplement(minority.substr(330, 150))});
        const SequenceStore reads = store(pairs);
        const Stats st = closeGapsByPosterior(g, reads, 2, 1);
        check(st.joined == (loop ? 0u : 1u), loop ? "ends connected around the gap stay open, and so does the decoy"
                                                   : "the same ends without a way around join, the decoy stays open");
        check(st.around == (loop ? 1u : 0u), "the refusal is counted");
    }

    // ---- a repeat of two copies collapsed into one unitig: A R B and C R D. Fragments never cross a lost junction;
    // one molecule is left at A|R and one at R|D. Each join is true, their chain A-R-D is false.
    const auto cover = [&](std::vector<Pair>& out, const std::string& s, double depth) {
        for (size_t i = 0, m = static_cast<size_t>(depth * static_cast<double>(s.size()) / 300); i < m; ++i) {
            const size_t len = 320 + rng() % 160;
            if (len >= s.size()) continue;
            const size_t from = rng() % (s.size() - len);
            Pair x{s.substr(from, 150), reverseComplement(s.substr(from + len - 150, 150))};
            if (rng() & 1) std::swap(x.a, x.b);
            out.push_back(x);
        }
    };
    const auto together = [](const UnitigGraph& g, const std::string& a, const std::string& b) {
        for (const Unitig& u : g.nodes) {
            if (u.deleted) continue;
            const std::string r = reverseComplement(u.seq);
            if ((u.seq.find(a) != std::string::npos && u.seq.find(b) != std::string::npos) || (r.find(a) != std::string::npos && r.find(b) != std::string::npos)) return true;
        }
        return false;
    };
    // ---- the arm of a minority sequence with a dropout in its middle, both stubs still on the major path; and the same
    // graph where the stubs are as deep as that path (two molecules in equal parts): there the join is right.
    for (const double arm : {3.0, 30.0}) for (const size_t size : {120, 700, 1200, 3000}) {
        size_t joined = 0, around = 0;
        for (int rep = 0; rep < 3; ++rep) {
            const size_t K1 = 76;
            const std::string f1 = bases(60000), f2 = bases(60000), e = bases(size), rest = bases(3000000), whole = f1 + e + f2;
            UnitigGraph g;
            g.setK(77);
            for (const std::string& s : {f1, f1.substr(f1.size() - K1) + f2.substr(0, K1), f2, f1.substr(f1.size() - K1) + e.substr(0, size / 2 + 10),
                                         e.substr(size / 2) + f2.substr(0, K1), rest}) { Unitig u; u.seq = s; u.coverage = 30; g.nodes.push_back(u); }
            auto join = [&](unsigned a, unsigned b) { g.nodes[a].ends[1].push_back({b, 0}); g.nodes[b].ends[0].push_back({a, 1}); };
            join(0, 1); join(1, 2); join(0, 3); join(4, 2);
            std::vector<Pair> pairs, own;
            cover(pairs, f1 + f2, 30);
            cover(pairs, rest, 30);
            // nothing crosses the middle of the arm but two fragments
            const size_t mid = f1.size() + size / 2;
            cover(own, whole.substr(f1.size() - 480, 480 + size / 2), arm);
            cover(own, whole.substr(mid, size - size / 2 + 480), arm);
            for (const Pair& x : own) pairs.push_back(x);
            for (const size_t at : {mid - 70, mid - 90}) pairs.push_back({whole.substr(at, 150), reverseComplement(whole.substr(at + 220, 150))});
            const Stats st = closeGapsByPosterior(g, store(pairs), 2, 1);
            joined += st.joined;
            around += st.around;
        }
        std::printf("  arm of %4zu bp at %2.0fx beside 30x: %zu of 3 joined, %zu refused\n", size, arm, joined, around);
        if (arm < 30) check(joined == 0, "a thin arm beside a whole path stays open, " + std::to_string(size));
        else if (size == 3000) check(joined > 0, "an arm as deep as the path beside it is closed");
    }

    // kind 0: R lost all four junctions; 1: R kept its junction to D and is one unitig with it; 2: R is one copy.
    for (const int kind : {0, 1, 2}) for (const double depth : {10.0, 30.0, 100.0}) for (const size_t size : {300, 1000, 3000, 8000}) {
        int chimera = 0, joins = 0;
        const int worlds = 4;
        for (int rep = 0; rep < worlds; ++rep) {
            const size_t ov = rep % 2 ? 12 : 6;
            const std::string A = bases(30000), B = bases(30000), C = bases(30000), D = bases(30000), R = bases(size), far = bases(1000000);
            UnitigGraph g;
            g.setK(77);
            auto node = [&](const std::string& s, double c) { Unitig u; u.seq = s; u.coverage = c; g.nodes.push_back(u); };
            node(A + R.substr(0, ov), depth);
            node(B, depth);
            node(C, depth);
            if (kind == 1) node(R + D, depth);
            else { node(D, depth); node(R + D.substr(0, ov), 2 * depth); }
            node(far, 30);
            std::vector<Pair> pairs;
            for (const std::string* s : {&A, &B, &C}) cover(pairs, *s, depth);
            cover(pairs, R, depth);
            if (kind == 1) cover(pairs, R + D, depth);                   // the junction that was kept
            else cover(pairs, D, depth);
            if (kind == 0) cover(pairs, R, depth);
            cover(pairs, far, 30);
            const std::string whole = A + R + D;
            for (int m = 0; m <= static_cast<int>(depth) / 30; ++m) for (const size_t from : {A.size() - 75 - 7 * static_cast<size_t>(m), A.size() + R.size() - 75 - 7 * static_cast<size_t>(m)})
                pairs.push_back({whole.substr(from, 150), reverseComplement(whole.substr(from + 210, 150))});
            const Stats st = closeGapsByPosterior(g, store(pairs), 2, 1);
            joins += static_cast<int>(st.joined);
            chimera += together(g, A.substr(29000, 500), D.substr(500, 500));
        }
        std::printf("  %s of %4zu bp at %3.0fx: A-R-D in %d of %d worlds, %d joins\n",
                    kind == 0 ? "two-copy repeat" : kind == 1 ? "two-copy repeat merged with D" : "single-copy stretch", size, depth, chimera, worlds, joins);
        if (kind == 0) check(chimera == 0, "never through a collapsed repeat of " + std::to_string(size));
        // Of a repeat shorter than a fragment the lost copy leaves no fragment behind: 300 bp cannot be told from one copy.
        if (kind == 1 && size >= 1000) check(chimera == 0, "a repeat at the end of a longer unitig is seen from 1 kb");
        if (kind == 2 && size >= 8000 && depth > 5 && depth < 50) check(chimera >= worlds - 1, "a single-copy stretch is passed through");
    }

    {   // the one-pass count against a plain search, on sequence of two letters, where words repeat
        std::vector<std::string> graph, words;
        for (int i = 0; i < 20; ++i) { std::string t(700, 'A'); for (char& c : t) c = "AT"[rng() % 2]; graph.push_back(i % 5 ? t : t + "N" + t.substr(0, 60)); }
        for (int i = 0; i < 300; ++i) { const auto& from = graph[rng() % 20]; const size_t length = 9 + rng() % 12; words.push_back(from.substr(rng() % 600, length)); }
        words.push_back("ATATATATAT");                 // its own reverse complement: both strands count
        const std::vector<size_t> fast = countCopies(graph, words);
        bool same = fast.size() == words.size();
        for (size_t i = 0; same && i < words.size(); ++i) {
            size_t slow = 0;
            for (const std::string& w : {words[i], reverseComplement(words[i])})
                for (const std::string& t : graph) for (size_t p = 0; p + w.size() <= t.size(); ++p) slow += t.compare(p, w.size(), w) == 0;
            same = slow == fast[i];
        }
        check(same, "copies of a word, both strands: as a plain search finds them");
    }

    // ---- many ends: the copies of an overlap are counted in one pass
    {
        const std::string genome = bases(1000000);
        UnitigGraph g;
        g.setK(77);
        for (size_t i = 0; i + 500 <= genome.size(); i += 500) { Unitig u; u.seq = genome.substr(i, 520); u.coverage = 3; g.nodes.push_back(u); }
        std::vector<Pair> pairs;
        cover(pairs, genome, 4);
        const Stats st = closeGapsByPosterior(g, store(pairs), 4, 1);
        std::printf("  %zu ends: %zu joined in %.1f s\n", st.ends, st.joined, st.seconds);
        size_t wrong = 0;
        for (const Unitig& u : g.nodes) if (!u.deleted && genome.find(u.seq) == std::string::npos && genome.find(reverseComplement(u.seq)) == std::string::npos) ++wrong;
        check(wrong == 0, "no wrong sequence among 4000 ends");
        check(st.seconds < 10, "4000 ends take seconds");
    }

    std::printf("gap posterior: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
