// TESSERACT_THIN_CORES (src/thin_cores.{h,cpp}): a contig that runs through a stretch two places share.
// Truth is simulated: two places  uA S vA  and  uB S vB  in one genome, reads with errors and chimeric pairs.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "steady_draws.h"
#include "test_env.h"
#include "thin_cores.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str());
    if (!ok) ++failures;
}
std::string dir;
std::mt19937 rng(11);
std::string randomSeq(size_t n) { std::string s(n, 'A'); for (char& c : s) c = codeBase(static_cast<int>(rng() & 3)); return s; }
std::string rc(const std::string& s) { std::string r(s.rbegin(), s.rend()); for (char& c : r) if (c != 'N') c = codeBase(3 - baseCode(c)); return r; }

// Pairs of 150 b, fragments 400 +- 60; 1 base in 200 wrong; one pair in 500 joins two far places.
void sequence(const std::string& g, double depth, std::vector<std::string>& out, int fragment = 400) {
    draws::normal_distribution<double> length(fragment, fragment * 0.15);
    const size_t n = static_cast<size_t>(static_cast<double>(g.size()) * depth / 300.0);
    for (size_t i = 0; i < n; ++i) {
        const size_t f = static_cast<size_t>(std::max(151.0, length(rng)));
        const size_t p = rng() % (g.size() - f), q = rng() % 500 == 0 ? rng() % (g.size() - f) : p;
        std::string a = g.substr(p, 150), b = rc(g.substr(q + f - 150, 150));
        for (std::string* s : {&a, &b}) for (char& c : *s) if (rng() % 200 == 0) c = codeBase(static_cast<int>(rng() & 3));
        if (rng() & 1) a.swap(b);
        out.push_back(a); out.push_back(b);
    }
}
void load(SequenceStore& st, const std::vector<std::string>& reads, bool paired = true) {
    const std::string p1 = dir + "/p1.fa", p2 = dir + "/p2.fa";
    { std::ofstream a(p1), b(p2); for (size_t i = 0; i + 1 < reads.size(); i += 2) { a << ">r\n" << reads[i] << "\n"; (paired ? b : a) << ">r\n" << reads[i + 1] << "\n"; } }
    Library lib; lib.r1 = p1; if (paired) lib.r2 = p2;
    std::string err;
    if (!st.load({lib}, 1, err)) { std::printf("load: %s\n", err.c_str()); std::exit(1); }
}
double lnNb(int n, double a, double m) {   // negative binomial with mean m and shape a
    return std::lgamma(a + n) - std::lgamma(a) - std::lgamma(n + 1.0) + a * std::log(a / (a + m)) + n * std::log(m / (a + m));
}
}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    testenv::clearTesseractEnv();
    dir = (std::filesystem::temp_directory_path() / ("test_thin_cores_" + std::to_string(::getpid()))).string();
    std::filesystem::create_directories(dir);
    std::atexit([] { std::error_code ec; std::filesystem::remove_all(dir, ec); });

    std::printf("the odds\n");
    {
        // Against the two negative binomials written out.
        for (int n : {0, 1, 5, 20}) {
            const double reads = 40, bases = 1000, per = 200, stray = 3e-3, a = reads + 0.5;
            // With a share of the depth between 0 and 1 instead of all of it, once in 101 (summed over 20000 steps).
            const double mean = a / bases * per;
            double part = 0;
            for (int i = 0; i < 20000; ++i) { const double m = mean * (i + 0.5) / 20000; part += std::exp(n * std::log(m) - m - std::lgamma(n + 1.0)) / 20000; }
            const double right = n ? std::exp(lnNb(n, a, mean)) * 100 / 101 + part / 101 : std::exp(lnNb(n, a, mean));
            const double exact = std::log(right) - lnNb(n, a, mean * stray);
            check(std::fabs(thinp::wiringLogOdds(n, 0, reads, bases, per, stray) - exact) < 1e-6, "n = " + std::to_string(n) + ": the exact ratio");
        }
        const double need = std::log(100.0);
        check(thinp::wiringLogOdds(0, 0, 40, 1000, 0, 3e-3) == 0, "no molecule can reach over it: even odds");
        check(thinp::wiringLogOdds(0, 0, 0, 0, 200, 3e-3) == 0, "nothing known beside it: even odds");
        check(thinp::wiringLogOdds(1, 0, 4, 1000, 200, 3e-3) > need, "one molecule where one is expected: enough");
        check(thinp::wiringLogOdds(1, 0, 100, 1000, 200, 3e-3) < need, "one molecule where twenty are expected: not enough");
        check(thinp::wiringLogOdds(2, 0, 1000, 1000, 200, 3e-3) < 0, "two where two hundred are expected: the other wiring");
        check(thinp::wiringLogOdds(3, 0, 300, 1000, 200, 3e-3) < need, "three where sixty are expected: not enough");
        check(thinp::wiringLogOdds(8, 0, 300, 1000, 200, 3e-3) > need, "eight where sixty are expected: strays do not make eight");
        check(thinp::wiringLogOdds(2, 0, 20, 1000, 200, 3e-3) > need && thinp::wiringLogOdds(2, 5, 20, 1000, 200, 3e-3) < need, "molecules to the other arms speak against it");
        check(thinp::wiringLogOdds(30, 500, 100, 1000, 200, 3e-3) > need, "but not against many that stand across: a third place can have that wiring");
        check(thinp::wiringLogOdds(1, 0, 4, 1000, 200, 0.2) < need, "where every fifth pair strays, one molecule is nothing");
    }

    std::printf("one place or two, from the depth\n");
    {
        const double limit = std::log(100.0);
        check(thinp::oneCopyLogOdds(900, 9000, 100, 1000, 0.1, 0.02) > 2, "as deep as its flanks: one place");
        check(thinp::oneCopyLogOdds(1800, 9000, 100, 1000, 0.1, 0.02) < -2, "twice as deep: both");
        check(std::fabs(thinp::oneCopyLogOdds(1270, 9000, 100, 1000, 0.1, 0.02)) < 0.3, "in between: undecided");
        check(std::fabs(thinp::oneCopyLogOdds(3, 30, 4, 40, 0.1, 0.02)) < 1, "a handful of reads says next to nothing");
        check(std::fabs(thinp::oneCopyLogOdds(1000, 10000, 1000, 10000, 0.003, 0.02)) < 0.1, "arms at 0.03x of the depth leave no mark");
        check(thinp::oneCopyLogOdds(0, 0, 100, 1000, 0.1, 0.02) == 0 && thinp::oneCopyLogOdds(5, 50, 0, 0, 0.1, 0.02) == 0, "no data: no opinion");
        check(std::fabs(thinp::keepLogOdds(0, 0) - std::log(3.0)) < 1e-12, "before any evidence: 3 to 1 for the contig");
        check(thinp::keepLogOdds(0, 0) < limit && thinp::keepLogOdds(0, 5) > limit && thinp::keepLogOdds(-40, 5) < limit, "either kind of evidence can settle it, and the molecules can overrule the depth");
        // 60 ways in on 5 Mb: 37 kb between two arms is what chance gives, 100 bases is not.
        const std::vector<double> lengths{30, 45, 60, 110, 118, 1983, 2100, 37345};
        check(thinp::unrelatedLogOdds(37345, lengths, 60, 5e6) > limit && thinp::unrelatedLogOdds(110, lengths, 60, 5e6) < -3, "far apart: unrelated; three pairs close together: one stretch");
        check(thinp::unrelatedLogOdds(1983, lengths, 60, 5e6) < 1 && thinp::unrelatedLogOdds(1983, lengths, 60, 5e6) > -limit, "2 kb apart: open, the reads decide");
        check(thinp::keepLogOdds(0, 0, thinp::unrelatedLogOdds(37345, lengths, 60, 5e6)) > limit, "two unrelated dead ends do not cut a contig");
    }

    std::printf("arms\n");
    {
        const std::string s = randomSeq(300), uA = randomSeq(2000), vA = randomSeq(2000), uB = randomSeq(1500), vB = randomSeq(1500);
        const std::vector<std::string> recs{uA + s + vA, uB + s.substr(0, 60), rc(s.substr(260) + vB)};
        const auto arms = thinp::findArms(recs);
        check(arms.size() == 2 && !arms[0].leaves && arms[0].edge == 2000 && arms[0].from == 1 && arms[0].shared == 60 && arms[1].leaves && arms[1].edge == 2300 && arms[1].from == 2 && arms[1].shared == 40,
              "one way in and one way out, on either strand");
        const auto cores = thinp::coresOf(arms, recs);
        check(cores.size() == 1 && cores[0].from == 2000 && cores[0].to == 2300, "they bound the shared stretch");
        check(thinp::coresOf(thinp::findArms({recs[0], recs[1]}), {recs[0], recs[1]}).empty(), "a way in alone is no core");
        {
            // One contig leaves the stretch and comes back to it: one place, whatever the reads say.
            const std::vector<std::string> round{recs[0], rc(s.substr(240) + randomSeq(400) + s.substr(0, 60))};
            const auto l = thinp::coresOf(thinp::findArms(round), round);
            check(l.size() == 1 && l[0].loop && !cores[0].loop, "one contig on both sides is a loop, two contigs are not");
            std::vector<std::string> more = round;
            more.push_back(recs[1]);
            const auto m = thinp::coresOf(thinp::findArms(more), more);
            check(m.size() == 1 && !m[0].loop, "a third arm: another place may be involved, no loop");
        }
        check(thinp::findArms({uA + s, uB + s}).empty(), "two contigs that end in the same bases: nobody runs through");
        {
            // A stretch of three copies inside one of two: the inner one is asked first, then the outer one.
            const std::string in = s.substr(100, 80);
            const std::vector<std::string> nest{recs[0], recs[1], recs[2], randomSeq(500) + (s[99] == 'A' ? 'C' : 'A') + in.substr(0, 40), in.substr(35) + (s[180] == 'A' ? 'C' : 'A') + randomSeq(500)};
            const auto two = thinp::coresOf(thinp::findArms(nest), nest);
            check(two.size() == 2 && two[0].from == 2100 && two[0].to == 2180 && two[1].from == 2000 && two[1].to == 2300, "a stretch inside another: both, the inner one first");
        }
        const std::string a(40, 'A');
        check(thinp::findArms({uA + a + vA, uB + a}).empty(), "a run of one base in common is no evidence");
        std::string gap = recs[0]; gap.replace(2100, 20, 20, 'N');
        check(thinp::coresOf(thinp::findArms({gap, recs[1], recs[2]}), {gap, recs[1], recs[2]}).empty(), "a gap inside: not one contig");
    }

    // The contig is right (uA S vA) or crossed (uA S vB); the arms that broke off are the others.
    std::printf("simulated wirings, a replicon at 0.3x to 100x beside a chromosome at 20x\n");
    const std::string chrom = randomSeq(40000);
    for (int fragment : {400, 700}) for (size_t shared : {60, 150, 250, 3000}) for (double level : {0.3, 1.0, 10.0, 100.0}) {
        int kept[2] = {0, 0};
        const int rounds = level > 50 ? 2 : 4;
        for (int round = 0; round < rounds; ++round) {
            const std::string s = randomSeq(shared), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000);
            const std::string rep = uA + s + vA + randomSeq(500) + uB + s + vB;
            std::vector<std::string> reads;
            sequence(chrom, 20, reads, fragment); sequence(rep, std::min(500.0, 20 * level), reads, fragment);
            SequenceStore st; load(st, reads);
            for (int crossed = 0; crossed < 2; ++crossed) {
                const size_t in = std::min<size_t>(shared - 10, 50);
                std::vector<std::string> recs{chrom, uA + s + (crossed ? vB : vA), uB + s.substr(0, in), s.substr(shared - in) + (crossed ? vA : vB)};
                if (round & 1) recs[1] = rc(recs[1]);
                thinp::CoreStats cs;
                const auto cores = thinp::judgeCores(recs, st, 2, cs);
                for (const auto& c : cores) kept[crossed] += c.keep;
                if (cores.size() != 1) check(false, "one core expected, found " + std::to_string(cores.size()));
                if (crossed && !cores.empty() && !cores[0].keep) {
                    const std::string whole = recs[1];
                    std::vector<size_t> origin;
                    const size_t cuts = thinp::cutCores(recs, cores, origin);
                    const bool sound = cuts == 1 && recs.size() == 5 && origin[4] == 1 && recs[1] + recs[4] == whole &&
                        (rep.find(recs[1]) != std::string::npos || rc(rep).find(recs[1]) != std::string::npos) &&
                        (rep.find(recs[4]) != std::string::npos || rc(rep).find(recs[4]) != std::string::npos);
                    if (!sound) check(false, "both halves of a cut contig stand in the genome");
                }
            }
        }
        char tag[120];
        std::snprintf(tag, sizeof tag, "fragments %d, shared %zu, %.1fx: right kept %d of %d, crossed kept %d", fragment, shared, level, kept[0], rounds, kept[1]);
        // A right contig is never cut. A crossed one is, wherever molecules can reach over the stretch and enough
        // of them exist to do so; 3000 b are out of reach, and what cannot be seen stays as the engine made it.
        const bool reachable = shared + 100 < static_cast<size_t>(fragment) && level >= 1;
        check(kept[0] == rounds && (shared == 3000 ? kept[1] == rounds : !reachable || kept[1] == 0), tag);
    }

    std::printf("one molecule is one\n");
    {
        int cut = 0, ones = 0, all = 0;
        for (size_t shared : {40, 60}) for (int depth : {4, 6, 10}) for (int over = 0; over < 2; ++over) {
            const std::string s = randomSeq(shared), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000);
            const std::vector<std::string> recs{chrom, uA + s + vB, uB + s.substr(0, 35), s.substr(shared - 35) + vA};
            std::vector<std::string> reads;
            sequence(chrom, depth, reads); sequence(uA + s + vA + randomSeq(500) + uB + s + vB, depth, reads);
            // One chimeric pair with the wiring of the contig: its mates beside the stretch, or both over it.
            const std::string& w = recs[1];
            const size_t p = over ? 3000 + shared / 2 - 80 : 3000 - 140, q = over ? p + 8 : 3000 + shared + 140 - 150;
            reads.push_back(w.substr(p, 150)); reads.push_back(rc(w.substr(q, 150)));
            SequenceStore st; load(st, reads);
            thinp::CoreStats cs;
            const auto c = thinp::judgeCores(recs, st, 1, cs);
            ++all;
            if (c.size() == 1) { ones += c[0].across == 1; cut += !c[0].keep; }
        }
        check(ones == all, "a pair whose mates both lie over the stretch is counted once: " + std::to_string(ones) + " of " + std::to_string(all));
        check(cut == all, "one chimera does not save a crossed contig: cut " + std::to_string(cut) + " of " + std::to_string(all));
    }
    {
        // Every molecule sequenced four times: the same evidence as once.
        const std::string s = randomSeq(200), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000);
        std::vector<std::string> once, four;
        sequence(chrom, 6, once); sequence(uA + s + vA + randomSeq(500) + uB + s + vB, 6, once);
        for (size_t i = 0; i + 1 < once.size(); i += 2) for (int k = 0; k < 4; ++k) { four.push_back(once[i + (k & 1)]); four.push_back(once[i + 1 - (k & 1)]); }
        for (int crossed = 0; crossed < 2; ++crossed) {
            const std::vector<std::string> recs{chrom, uA + s + (crossed ? vB : vA), uB + s.substr(0, 50), s.substr(150) + (crossed ? vA : vB)};
            SequenceStore a, b; thinp::CoreStats sa, sb;
            load(a, once); const auto x = thinp::judgeCores(recs, a, 1, sa);
            load(b, four); const auto y = thinp::judgeCores(recs, b, 1, sb);
            check(x.size() == 1 && y.size() == 1 && x[0].across == y[0].across && x[0].rival == y[0].rival && x[0].reads == y[0].reads && std::fabs(x[0].logOdds - y[0].logOdds) < 1e-9 && sa.stray == sb.stray,
                  crossed ? "copies change nothing, crossed contig" : "copies change nothing, right contig");
        }
    }

    std::printf("a molecule of the other wiring\n");
    {
        const std::string s = randomSeq(200), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000), other = randomSeq(300);
        for (int turned = 0; turned < 2; ++turned) {
            std::vector<std::string> recs{chrom, uA + s + vB, uB + s.substr(0, 50), s.substr(150) + vA};
            if (turned) { recs[1] = rc(recs[1]); recs[2] = rc(recs[2]); }
            const std::string crossing = uA + s + vA;
            const auto rivals = [&](const std::string& left, const std::string& right) {
                std::vector<std::string> reads; sequence(chrom, 20, reads);
                reads.push_back(left); reads.push_back(right);
                SequenceStore st; load(st, reads); thinp::CoreStats cs;
                const auto c = thinp::judgeCores(recs, st, 1, cs);
                return c.size() == 1 ? c[0].rival : -1;
            };
            const std::string l = crossing.substr(2850, 150);
            const std::string tag = turned ? ", contigs on the other strand" : "";
            check(rivals(l, rc(crossing.substr(3200, 150))) == 1, "a mate at the joining end of the arm counts, once" + tag);
            check(rivals(l, rc(crossing.substr(5500, 150))) == 0, "a mate far away on the arm does not" + tag);
            check(rivals(l, crossing.substr(3200, 150)) == 0, "a mate that looks the wrong way does not" + tag);
            check(rivals(rc(l), rc(crossing.substr(3200, 150))) == 0, "a read that looks away from the stretch does not" + tag);
        }
    }

    std::printf("contigs with gaps\n");
    {
        const std::string s = randomSeq(300), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000), n(60, 'N');
        const std::string far = randomSeq(2000);
        // Both arms are pieces of one scaffold, with nothing else in common.
        const std::vector<std::string> gaps{chrom, uA + s + vB, uB + s.substr(0, 60) + n + s.substr(240) + vA}, apart{chrom, uA + s + vB, uB + s.substr(0, 60), s.substr(240) + vA};
        std::vector<std::string> reads;
        sequence(chrom, 20, reads, 600); sequence(uA + s + vA + far + uB + s + vB, 20, reads, 600);
        SequenceStore st; load(st, reads); thinp::CoreStats cs;
        const auto g = thinp::judgeCores(gaps, st, 1, cs), a = thinp::judgeCores(apart, st, 1, cs);
        check(g.size() == 1 && a.size() == 1 && !g[0].loop && !g[0].keep && !a[0].keep, "two pieces of one scaffold are two arms, not a loop: cut");
        check(g.size() == 1 && a.size() == 1 && g[0].armDepth > 0 && std::fabs(g[0].armDepth - a[0].armDepth) < 1e-9 && g[0].rival == a[0].rival, "the depth of an arm is measured beside its own end, not at the end of the scaffold");
    }

    std::printf("brackets and pieces\n");
    {
        // An unrelated way in where the way out leaves: the stretch before it is still found.
        const std::string s = randomSeq(300), uA = randomSeq(2000), vA = randomSeq(2000);
        std::string uB = randomSeq(1500), vB = randomSeq(1500), x = randomSeq(500);
        // No base in common beyond the stretch, not even by chance.
        uB.back() = uA.back() == 'A' ? 'C' : 'A'; vB[0] = vA[0] == 'A' ? 'C' : 'A'; x.back() = s.back() == 'A' ? 'C' : 'A';
        const std::vector<std::string> recs{uA + s + vA, uB + s.substr(0, 60), s.substr(240) + vB, x + vA.substr(0, 50)};
        const auto c = thinp::coresOf(thinp::findArms(recs), recs);
        check(c.size() == 1 && c[0].from == 2000 && c[0].to == 2300, "a way in at the edge where the other leaves does not hide the stretch");
        std::vector<thinp::Core> two(2);
        two[0].cutAt = 1000; two[1].cutAt = 1040;
        std::vector<std::string> out{uA + s, vA};
        std::vector<size_t> origin;
        check(thinp::cutCores(out, two, origin, 200) == 2 && out.size() == 3 && out[0] == uA.substr(0, 1000) && out[1] == vA && out[2] == uA.substr(1040) + s && origin[2] == 0, "two cuts close together: no contig of 40 b is written");
        std::vector<std::string> tiny{uA.substr(0, 100)};
        two[0].cutAt = two[1].cutAt = 30;
        check(thinp::cutCores(tiny, two, origin, 200) == 1 && tiny.size() == 1 && tiny[0] == uA.substr(30, 70), "all pieces short: the longest stays, no record becomes empty");
    }

    std::printf("fragments shorter than the reads\n");
    {
        const std::string s = randomSeq(60), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000);
        const std::string rep = uA + s + vA + randomSeq(500) + uB + s + vB;
        std::vector<std::string> reads;
        draws::normal_distribution<double> length(140, 30);
        for (const std::string* g : {&chrom, &rep}) for (size_t i = 0; i < g->size() / 15; ++i) {   // 20x, the adapter left on
            const size_t f = static_cast<size_t>(std::max(60.0, length(rng))), p = rng() % (g->size() - f);
            const std::string m = g->substr(p, f);
            reads.push_back((m + randomSeq(150)).substr(0, 150)); reads.push_back((rc(m) + randomSeq(150)).substr(0, 150));
        }
        SequenceStore st; load(st, reads); thinp::CoreStats cs;
        const std::vector<std::string> recs{chrom, uA + s + vA, uB + s.substr(0, 50), s.substr(10) + vB};
        const auto c = thinp::judgeCores(recs, st, 1, cs);
        check(cs.stray < 0.01, "a base of the adapter that fits by chance makes no stray pair: rate " + std::to_string(cs.stray));
        check(c.size() == 1 && c[0].keep && !c[0].open, "and the right contig is proven");
    }

    std::printf("no molecule for either wiring\n");
    {
        // A plasmid at 10 times the depth shares 1200 b with the chromosome; no fragment is that long.
        const std::string s = randomSeq(1200), uP = randomSeq(6000), vP = randomSeq(6000), uC = randomSeq(6000), vC = randomSeq(6000);
        for (int copies : {1, 10, 30}) {
            std::vector<std::string> reads;
            sequence(chrom, 15, reads); sequence(uC + s + vC, 15, reads); sequence(uP + s + vP, 15 * copies, reads);
            SequenceStore st; load(st, reads); thinp::CoreStats cs;
            const std::vector<std::string> recs{chrom, uP + s + vP, uC + s.substr(0, 127), s.substr(1200 - 127) + vC};
            const auto c = thinp::judgeCores(recs, st, 1, cs);
            check(c.size() == 1 && c[0].keep && c[0].rival == 0, "a plasmid at " + std::to_string(copies) + " times the depth stays whole");
        }
    }

    std::printf("thin data\n");
    {
        const std::string s = randomSeq(100), uA = randomSeq(3000), vA = randomSeq(3000), uB = randomSeq(3000), vB = randomSeq(3000);
        const std::vector<std::string> recs{uA + s + vA, uB + s.substr(0, 50), s.substr(50) + vB};
        SequenceStore none; load(none, {std::string(150, 'A'), std::string(150, 'A')});
        thinp::CoreStats cs;
        const auto cores = thinp::judgeCores(recs, none, 1, cs);
        check(cores.size() == 1 && cores[0].keep && cores[0].open && cs.stray == 1.0, "no read placed: nothing measured, reported as open, not cut");
        std::vector<std::string> same = recs;
        std::vector<size_t> from;
        const SequenceStore empty;
        const auto noReads = thinp::judgeCores(recs, empty, 1, cs);
        check(noReads.size() == 1 && noReads[0].keep && thinp::cutCores(same, noReads, from) == 0 && same == recs, "no reads at all: nothing is cut, no empty contig");
        std::vector<std::string> one{uA + s + vA};
        check(thinp::judgeCores(one, none, 1, cs).empty(), "no lost arm: nothing is asked and nothing changes");
        std::vector<std::string> reads; sequence(uA + s + vA + uB + s + vB, 20, reads);
        SequenceStore single; load(single, reads, false);
        const auto un = thinp::judgeCores(recs, single, 1, cs);
        check(un.size() == 1 && un[0].across > 0 && un[0].rival == 0, "reads without mates still stand over a short stretch");
        SequenceStore pairs; load(pairs, reads);
        const auto t1 = thinp::judgeCores(recs, pairs, 1, cs), t4 = thinp::judgeCores(recs, pairs, 4, cs);
        check(t1.size() == 1 && t4.size() == 1 && t1[0].across == t4[0].across && t1[0].logOdds == t4[0].logOdds, "1 and 4 threads: the same");
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "all passed", failures);
    return failures ? 1 : 0;
}
