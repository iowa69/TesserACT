// TESSERACT_LETTER_TRUST: src/base_certainty.{h,cpp}, how much it is worth that a letter is written, and how often two genomes differ.
//  1. learnTrust(): columns drawn with a writer that knows the letter with a share that grows with the depth and else takes it from the calls:
//     the share is found again from the calls alone, and the stated chances hold. A writer that only counts: one molecule for the letter and two
//     against leave it uncertain. No columns: being written says nothing.
//  2. learnDiffering(): records of which a few have a close relative. withShare() against a judgement made with that share.
//  3. run() and writeBetter() on a thin genome with a strain that the text partly follows: with the switch hardly a wrong capital is left, few
//     right ones are lost, the letters do not depend on the threads or on the room, and a judgement with the held trust is that of the last pass.
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "base_certainty.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
using namespace ts::certainty;

static int checks = 0, failures = 0;
static void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}

static Calibration likeA(double second) {        // a library of four qualities
    Calibration c;
    for (size_t q = 0; q < c.error.size(); ++q) c.error[q] = q < 15 ? 0.15 : q < 30 ? 0.03 : q < 37 ? 0.003 : 3e-4;
    c.second = second;
    c.weakSite = 1e-3;
    c.usable = true;
    return c;
}
struct Drawn { Told told; int truth; double odds; };
// Columns of the depths 1 .. 24. knows(n): how often the writer knows the letter; else he takes that of c calls in proportion to c^favour.
template <class Knows> static std::vector<Drawn> draw(unsigned seed, size_t count, double favour, const Knows& knows) {
    std::mt19937 g(seed);
    draws::uniform_real_distribution<double> u(0, 1);
    const Calibration c = likeA(1e-4);
    const Judge judge(c);
    const int qualities[4] = {11, 25, 32, 37};
    std::vector<Drawn> out;
    while (out.size() < count) {
        const uint32_t n = 1 + static_cast<uint32_t>(std::exp(u(g) * std::log(24.0)));
        Drawn d;
        d.truth = static_cast<int>(g() % 4);
        std::vector<Observation> calls;
        for (uint32_t m = 0; m < n; ++m) {
            Observation o;
            o.fragment = m;
            o.strand = g() & 1;
            const int q = qualities[g() % 4];
            o.quality = static_cast<uint8_t>(q);
            o.base = static_cast<uint8_t>(u(g) < c.error[static_cast<size_t>(q)] ? (static_cast<uint32_t>(d.truth) + 1 + g() % 3) & 3 : static_cast<uint32_t>(d.truth));
            ++d.told.calls[o.base];
            calls.push_back(o);
        }
        size_t w = static_cast<size_t>(d.truth);
        if (u(g) >= knows(n)) {
            double all = 0;
            for (const uint32_t k : d.told.calls) if (k) all += std::pow(k, favour);
            double x = u(g) * all;
            for (w = 0; w < 3; ++w) if (d.told.calls[w]) { x -= std::pow(d.told.calls[w], favour); if (x <= 0) break; }
            while (!d.told.calls[w]) w = (w + 1) & 3;
        }
        const Evidence e = judge(&calls[0], &calls[0] + calls.size());
        d.told.written = static_cast<uint8_t>(w);
        d.told.fragments = static_cast<uint32_t>(e.fragments);
        d.told.own = e.of(w) / (e.of(0) + e.of(1) + e.of(2) + e.of(3));
        d.told.two = bothReal(e);
        d.odds = oddsAgainst(e, static_cast<int>(w));
        if (d.told.calls[w] != n || contested(3 * d.odds)) out.push_back(d);
    }
    return out;
}
static double wrongOf(const Trust& t, const Drawn& d) { const double p = t.priorWrong(d.told); return p * d.odds / (1 - p + p * d.odds); }

static void testTrust() {
    size_t last = 0;
    bool rises = true;
    for (size_t n = 1; n < 5000; ++n) { rises = rises && depthClass(n) >= last; last = depthClass(n); }
    expect(rises && depthClass(1) == 0 && depthClass(2) == 2 && depthClass(3) == 3 && depthClass(4) == 4 && depthClass(5) == 4 && depthClass(6) == 5 && depthClass(7) == 5 && depthClass(8) == 6 && depthClass(1024) == 20,
           "two classes for each doubling");
    for (const double most : {0.0, 0.9}) {
        const auto knows = [&](uint32_t n) { return most * std::min(1.0, std::log2(static_cast<double>(n)) / 3); };        // nothing at one molecule, all it has from eight on
        const std::vector<Drawn> columns = draw(3, 60000, 3, knows);
        std::vector<Told> told;
        for (const Drawn& d : columns) told.push_back(d.told);
        const Trust t = learnTrust(told);
        for (const size_t n : {2, 3, 4, 8, 16}) {
            const double known = t.by[0][depthClass(n)].known, real = knows(static_cast<uint32_t>(n));
            expect(std::abs(known - real) < 0.15, "molecules " + std::to_string(n) + ": the writer knows " + std::to_string(real) + ", learned " + std::to_string(known));
        }
        for (const uint32_t from : {1u, 2u, 3u, 4u, 8u}) {
            double stated = 0;
            size_t wrong = 0, all = 0;
            for (const Drawn& d : columns) if (d.told.fragments >= from && d.told.fragments < (from < 3 ? from + 1 : 2 * from)) { stated += wrongOf(t, d); wrong += d.told.written != d.truth; ++all; }
            std::printf("  most %.1f, from %u molecules: %zu columns, wrong %zu, stated %.0f\n", most, from, all, wrong, stated);
            expect(std::abs(stated - static_cast<double>(wrong)) < 0.2 * static_cast<double>(wrong) + 15, "what is stated is what is wrong, from " + std::to_string(from) + " molecules");
        }
        if (most > 0) continue;
        // Two good molecules against one good one that has the written letter: with nothing known beyond the calls no capital.
        const Calibration c = likeA(1e-4);
        std::vector<Observation> calls(3);
        for (uint32_t m = 0; m < 3; ++m) { calls[m].fragment = m; calls[m].base = m ? 2 : 0; calls[m].quality = 37; calls[m].strand = m & 1; }
        const Evidence e = judge(calls, c);
        Told x;
        x.calls = {{1, 0, 2, 0}};
        x.fragments = 3;
        x.two = bothReal(e);
        expect(decide(e, 0, t.priorWrong(x)).wrong > 0.9 && decide(e, 0, 4e-4).wrong < 0.7, "one for it, two against: wrong, whatever deep columns say");
    }
    Told x;
    x.calls = {{1, 0, 0, 0}};
    x.fragments = 1;
    expect(std::abs(Trust().priorWrong(x) - 0.75) < 1e-12, "nobody learned: being written says nothing");
    const Trust none = learnTrust({});
    expect(none.learned() && none.priorWrong(x) > 0.4 && none.priorWrong(x) < 0.76, "no columns");
}

static void testDiffering() {
    std::mt19937 g(9);
    draws::uniform_real_distribution<double> u(0, 1);
    const Calibration c = likeA(1e-4);
    const Judge judge(c);
    constexpr size_t kRecords = 300, kColumns = 3000, kClasses = 12;
    std::vector<Differing::Column> open;
    std::vector<uint32_t> agreeing(kRecords * kClasses, 0);
    for (size_t r = 0; r < kRecords; ++r) for (size_t p = 0; p < kColumns; ++p) {
        const double share = (r < 5 ? 0.03 : 0.0005);
        const size_t n = 2 + g() % 2;
        const bool two = u(g) < share;
        std::vector<Observation> calls(n);
        bool same = true;
        for (size_t m = 0; m < n; ++m) {
            calls[m].fragment = static_cast<uint32_t>(m);
            calls[m].quality = u(g) < 0.1 ? 25 : 37;
            calls[m].strand = g() & 1;
            calls[m].base = two && (g() & 1) ? 1 : 0;
            if (u(g) < c.error[calls[m].quality]) calls[m].base = 3;
            same = same && calls[m].base == calls[0].base;
        }
        if (same) { ++agreeing[r * kClasses + depthClass(n)]; continue; }
        const Evidence e = judge(&calls[0], &calls[0] + n);
        const double o = (e.one[0] + e.one[1] + e.one[2] + e.one[3]) / (1 - c.second), t = (e.two[0] + e.two[1] + e.two[2] + e.two[3]) / c.second;
        open.push_back({static_cast<uint32_t>(r), static_cast<uint32_t>(n), t / (o + t)});
    }
    const Differing d = learnDiffering(open, agreeing, kClasses, c.second);
    double near = 0, far = 0;
    for (size_t r = 0; r < kRecords; ++r) (r < 5 ? near : far) += d.share(r, 2) / (r < 5 ? 5 : kRecords - 5);
    std::printf("  two genomes differ: with a relative 0.03, learned %.4f; else 0.0005, learned %.5f\n", near, far);
    expect(near > 0.015 && near < 0.06, "records with a relative");
    expect(far > 0.0002 && far < 0.0015, "all others");
    expect(d.share(kRecords, 2) == 0 && Differing().share(0, 2) == 0, "no such record");
    const Differing nothing = learnDiffering({}, std::vector<uint32_t>(2 * kClasses, 0), kClasses, 1e-4);
    expect(std::abs(nothing.share(1, 3) / 1e-4 - 1) < 1e-6, "nothing seen: the usual share");
    expect(std::abs(unanimousRatio(2) - 0.69) < 0.01 && unanimousRatio(40) < 0.07, "molecules that agree speak against two genomes, the more the more they are");
    std::vector<Observation> calls(2);
    calls[0].fragment = 0; calls[0].base = 0; calls[0].quality = 37; calls[0].strand = 0;
    calls[1].fragment = 1; calls[1].base = 2; calls[1].quality = 32; calls[1].strand = 1;
    const Evidence a = withShare(judge(&calls[0], &calls[0] + 2), 1e-4, 0.05), b = certainty::judge(calls, likeA(0.05));
    const auto total = [](const Evidence& e) { return e.of(0) + e.of(1) + e.of(2) + e.of(3); };
    bool alike = true;
    for (size_t x = 0; x < 4; ++x) alike = alike && std::abs(a.of(x) / total(a) - b.of(x) / total(b)) < 1e-4 && std::abs(a.real[x] / total(a) - b.real[x] / total(b)) < 1e-4;
    expect(alike, "the share changed afterwards = judged with it");
}

static std::string randomSequence(std::mt19937& g, size_t n) { std::string s; while (s.size() < n) s += "ACGT"[g() % 4]; return s; }
static char other(char c) { return c == 'A' ? 'G' : c == 'C' ? 'T' : c == 'G' ? 'C' : 'A'; }

static void testRun() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/letter_trust_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string path = dir + "/1.fq.gz";
    std::mt19937 g(21);
    draws::uniform_real_distribution<double> u(0, 1);
    // Three records: 3 fold, 3 fold with a strain (1 in 100 letters) over it, 30 fold. The text has at every place the letter of a read that lies there, whichever.
    std::vector<std::string> genome = {randomSequence(g, 200000), randomSequence(g, 200000), randomSequence(g, 40000)}, text;
    std::string strain = genome[1];
    for (char& x : strain) if (u(g) < 0.01) x = other(x);
    std::vector<std::vector<char>> shown;                  // a read of the genome itself shows its letter
    std::vector<std::vector<int>> cover;                   // reads that lie here
    for (const auto& s : genome) { text.push_back(std::string(s.size(), 'N')); shown.emplace_back(s.size(), 0); cover.emplace_back(s.size(), 0); }
    gzFile f = gzopen(path.c_str(), "wb1");
    const auto sequence = [&](size_t r, int count, bool second) {
        for (int i = 0; i < count; ++i) {
            const size_t from = g() % (genome[r].size() - 150);
            std::string seq = (second ? strain : genome[r]).substr(from, 150), qual(150, 'I');
            const size_t noise = i % 6 == 0 ? 90 + g() % 40 : 150;
            for (size_t j = 0; j < 150; ++j) {
                ++cover[r][from + j];
                const bool bad = j >= noise;
                if (u(g) < (bad ? 0.7 : 0.01)) qual[j] = '/';
                if (u(g) < (bad ? 0.2 : 2e-4)) seq[j] = "ACGT"[g() % 4];
                if (!second && (text[r][from + j] == 'N' || g() % 3 == 0)) text[r][from + j] = seq[j];
                if (!second && seq[j] == genome[r][from + j]) shown[r][from + j] = 1;
            }
            gzprintf(f, "@t\n%s\n+\n%s\n", seq.c_str(), qual.c_str());
        }
    };
    sequence(0, 4000, false);
    sequence(1, 2700, false);
    sequence(1, 1300, true);
    sequence(2, 8000, false);
    gzclose(f);
    for (size_t r = 0; r < text.size(); ++r) for (size_t p = 0; p < text[r].size(); ++p) if (text[r][p] == 'N') text[r][p] = genome[r][p];
    std::vector<Library> single(1);
    single[0].r1 = path;
    ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
    ::setenv("TESSERACT_BEST_LETTER", "1", 1);
    const auto finish = [&](int threads, Judgement& last) {
        std::vector<std::string> now = text;
        writeBetter(now, single, threads, &last);
        return now;
    };
    size_t capital[2] = {0, 0}, wrong[2] = {0, 0}, open[2] = {0, 0}, openRight[2] = {0, 0};
    std::vector<std::string> learnt;
    for (const int on : {0, 1}) {
        ::setenv("TESSERACT_LETTER_TRUST", on ? "1" : "0", 1);
        Judgement last;
        const std::vector<std::string> now = finish(3, last);
        expect(last.made && last.stats.trust.learned() == (on == 1), "the judgement says whether a trust was learned");
        std::vector<std::string> doubt(now.size());
        for (size_t r = 0; r < now.size(); ++r) doubt[r].assign(now[r].size(), 0);
        for (const Site& s : last.sites) if (s.action == Action::Mask || s.settled) doubt[s.record][s.position] = 1;
        for (size_t r = 0; r < now.size(); ++r) for (size_t p = 0; p < now[r].size(); ++p) {
            if (!shown[r][p]) continue;
            const bool right = now[r][p] == genome[r][p];
            if (doubt[r][p]) { ++open[on]; openRight[on] += right; } else { ++capital[on]; wrong[on] += !right; }
        }
        if (on) learnt = now;
    }
    std::printf("  capitals %zu, wrong %zu; with the switch %zu, wrong %zu; small or N %zu (right %zu), with it %zu (right %zu)\n", capital[0], wrong[0], capital[1], wrong[1], open[0], openRight[0], open[1], openRight[1]);
    expect(3 * wrong[1] < wrong[0], "far fewer wrong capitals");
    expect((capital[0] - capital[1]) * 100 < capital[0], "and hardly a letter less in capitals");
    // Threads, room, and what is asked of the finished text when the trust is held.
    ::setenv("TESSERACT_LETTER_TRUST", "1", 1);
    Judgement one, room;
    expect(finish(1, one) == learnt, "one thread = three threads");
    holdCalls(size_t{1} << 17);
    expect(finish(4, room) == learnt, "calls held for few columns at a time: the same letters");
    {   // the judge of one genome does not tell its turns; the one for --meta does
        ::setenv("TESSERACT_LEAN", "1", 1);
        Judgement all, parts;
        expect(finish(4, parts) == learnt && parts.stats.turns > 2, "... and in " + std::to_string(parts.stats.turns) + " turns of the judge for --meta");
        holdCalls(0);
        expect(finish(1, all) == learnt && all.stats.turns == 1, "... and at once");
        holdCalls(size_t{1} << 17);
        ::unsetenv("TESSERACT_LEAN");
    }
    holdCalls(size_t{2} << 30);
    const auto same = [](const std::vector<Site>& a, const std::vector<Site>& b) {
        if (a.size() != b.size()) return false;
        for (size_t i = 0; i < a.size(); ++i)
            if (a[i].record != b[i].record || a[i].position != b[i].position || a[i].action != b[i].action || a[i].best != b[i].best || a[i].wrong != b[i].wrong || a[i].settled != b[i].settled || a[i].bothReal != b[i].bothReal) return false;
        return true;
    };
    expect(same(one.sites, room.sites), "... and the same chances");
    std::vector<Site> sites, better;
    holdTrust(one.stats.trust);
    run(learnt, single, 2, 1, sites, nullptr, nullptr, &better);
    expect(same(sites, one.sites), "asked again with the trust of the first pass: what the last pass said");
    holdTrust(Trust());
    // --meta: no letter that one molecule alone shows is a capital, whatever the text of the sample is worth and however good the read (the strain pair
    // ali: "known" 0.90 at one molecule made capitals of them). With the trust and without it.
    ::setenv("TESSERACT_SMALL_LETTERS", "2", 1);
    for (const int on : {0, 1}) {
        ::setenv("TESSERACT_LETTER_TRUST", on ? "1" : "0", 1);
        Trust sure;                                         // the most that can be learned: every letter was known
        for (auto& d : sure.by) d.assign(20, Trust::Share{1 - 1e-6, 5e-7, 5e-7, 1000});
        if (on) holdTrust(sure);
        sites.clear();
        run(text, single, 3, 1, sites);
        std::vector<std::vector<char>> small;
        for (size_t r = 0; r < text.size(); ++r) {
            std::string file = text[r];
            applyMask(file, "c", text, sites, r, 0, nullptr, smallLetters());
            small.emplace_back(file.size(), 0);
            for (size_t p = 0; p < file.size(); ++p) small.back()[p] = file[p] >= 'a' || file[p] == 'N';
        }
        for (const Site& s : sites) if (s.action == Action::Unseen) small[s.record][s.position] = 1;       // its read was not placed: nobody shows it
        size_t alone = 0, capitals = 0;
        for (size_t r = 0; r < text.size(); ++r) for (size_t p = 0; p < text[r].size(); ++p) if (cover[r][p] == 1) { ++alone; capitals += !small[r][p]; }
        std::printf("  letters of one read alone, trust %d: %zu, capitals %zu\n", on, alone, capitals);
        expect(alone > 10000 && capitals == 0, "no letter of one molecule alone is a capital");
        holdTrust(Trust());
    }
    ::unsetenv("TESSERACT_SMALL_LETTERS");
    ::setenv("TESSERACT_LETTER_TRUST", "1", 1);
    ::unsetenv("TESSERACT_BEST_LETTER");
    // Without BEST_LETTER, as in an isolate: no letter is written small, and those of two real bases stay.
    sites.clear();
    run(text, single, 2, 1, sites);
    size_t two = 0, small = 0;
    for (const Site& s : sites) { two += s.action == Action::Mixed; small += s.settled; }
    expect(two > 0 && small == 0, "without BEST_LETTER two real bases stay as they are");
    ::unsetenv("TESSERACT_LETTER_TRUST");
    ::unsetenv("TESSERACT_THIN_LETTERS");
    std::remove(path.c_str());
    ::rmdir(dir.c_str());
}

int main() {
    testenv::clearTesseractEnv();
    testTrust();
    testDiffering();
    testRun();
    std::printf("letter trust: %d checks, %d failed\n", checks, failures);
    return failures ? 1 : 0;
}
