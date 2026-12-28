// A gap fill must not overwrite bases the graph had assembled (src/fill_check.h, part of
// TESSERACT_WEAK_KMER). Exact probabilities, the word comparison on both sides of a gap, the
// record lookup, and closeGaps() on a thin locus whose flanks a deeper relative shares.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "fill_check.h"
#include "gapfill.h"
#include "kmer.h"
#include "test_env.h"

using namespace ts;
namespace {
int failures = 0, checks = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}
std::mt19937 rng(11);
std::string dna(size_t n) { std::string s(n, 'A'); for (char& c : s) c = codeBase(static_cast<int>(rng() & 3)); return s; }
std::string rc(const std::string& s) { std::string r(s.rbegin(), s.rend()); for (char& c : r) c = codeBase(3 - baseCode(c)); return r; }
char other(char c) { return codeBase((baseCode(c) + 1) & 3); }

struct Pairs { std::vector<std::string> a, b; };
void sample(Pairs& out, const std::string& g, double depth, double err, size_t from = 0, size_t to = std::string::npos) {
    to = std::min(to, g.size());
    const size_t L = 100, F = 300;
    if (to < from + F) return;
    const int n = static_cast<int>(depth * static_cast<double>(to - from) / (2 * L));
    auto damaged = [&](std::string s) { for (char& c : s) if (rng() % 1000000 < err * 1e6) c = other(c); return s; };
    for (int i = 0; i < n; ++i) {
        const std::string f = g.substr(from + rng() % (to - from - F + 1), F);
        const std::string x = damaged(f.substr(0, L)), y = damaged(rc(f).substr(0, L));
        if (rng() & 1) { out.a.push_back(x); out.b.push_back(y); } else { out.a.push_back(y); out.b.push_back(x); }
    }
}
SequenceStore store(const Pairs& p) {
    const auto dir = std::filesystem::temp_directory_path() / ("fillcheck-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    const std::string x = (dir / "1.fa").string(), y = (dir / "2.fa").string();
    { std::ofstream f(x), g(y); for (size_t i = 0; i < p.a.size(); ++i) { f << ">" << i << "\n" << p.a[i] << "\n"; g << ">" << i << "\n" << p.b[i] << "\n"; } }
    SequenceStore st; Library l; l.r1 = x; l.r2 = y; std::string e;
    if (!st.load({l}, 1, e)) { std::printf("load: %s\n", e.c_str()); std::exit(2); }
    std::filesystem::remove_all(dir);
    return st;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const int k = 31;

    // ---- the tail, against enumeration
    for (double e : {0.001, 0.02, 0.2})
        for (int now : {0, 1, 5, 40})
            for (int was = 1; was <= 12; ++was)
                for (int d : {1, 2}) {
                    const int n = was + now;
                    const double p = std::pow(e, d);
                    double low = 0, c = std::pow(1 - p, n);
                    for (int x = 0; x < was; ++x) { low += c; c *= static_cast<double>(n - x) / (x + 1) * p / (1 - p); }
                    check(std::fabs(fillcheck::damageTail(was, now, d, e) - (1 - low)) < 1e-9, "tail by enumeration");
                }
    for (int was : {0, 1, 3, 9}) for (int now : {1, 4, 20}) {
        double tail = 0, c = std::pow(1.0 / 3, was + now);   // P(X = 0), X ~ Binomial(was + now, 2/3)
        for (int x = 0; x <= was + now; ++x) { if (x >= now) tail += c; c *= 2.0 * (was + now - x) / (x + 1); }
        check(std::fabs(fillcheck::deeperTail(was, now) - tail) < 1e-9, "depth tail by enumeration");
    }
    check(fillcheck::deeperTail(5, 0) == 1.0, "nobody shows the new word");
    // 0.3x, 1x, 10x, 100x of a 10x locus against itself, and a relative 20 times as deep.
    for (int d : {3, 10, 100, 1000}) check(fillcheck::deeperTail(d, d) > 0.0099 && fillcheck::deeperTail(d, 2 * d) > 0.0099 && fillcheck::deeperTail(d, 20 * d) < 0.0099,
                                           "like depth, twice, twenty-fold at " + std::to_string(d));
    check(fillcheck::deeperTail(1, 7) > 0.0099 && fillcheck::deeperTail(1, 40) < 0.0099, "one read proves a depth only against many");
    check(fillcheck::damageTail(0, 50, 1, 1e-3) == 1.0, "nobody shows the old word: nothing to defend");
    check(fillcheck::damageTail(3, 50, 1, 0) == 0.0, "unknown error rate: every contradiction counts");
    check(fillcheck::damageTail(9, 400, 1, 1.4e-3) < 1e-6, "nine against four hundred are not errors");
    check(fillcheck::damageTail(1, 5, 1, 1.4e-3) < 0.0099 && fillcheck::damageTail(1, 40, 1, 1.4e-3) > 0.0099, "one against 5 / 40");
    check(fillcheck::damageTail(12, 5500, 1, 1.4e-3) > 0.0099, "twelve against 5,500 can be errors");

    // ---- changed words
    const std::string L = dna(200), M = dna(150), R = dna(200);
    {
        const std::string contig = L + std::string(40, 'N') + R;
        fillcheck::Known none, right, left, wrong;
        right.right = M.substr(50); left.left = M.substr(0, 100);
        auto words = [&](const std::string& fill, const fillcheck::Known& kn) { return fillcheck::changedWords(contig, 200, 40, 200, 40, fill, kn, k); };
        check(words(M, none).empty() && words(M, right).empty() && words(M, left).empty(), "a fill that spells the known bases changes nothing");
        std::string f = M; f[60] = other(f[60]);
        check(words(f, none).empty(), "nothing known: nothing to contradict");
        const auto wr = words(f, right), wl = words(f, left);
        check(wr.size() == 11 && wl.size() == static_cast<size_t>(k), "one changed base: the known words over it (" + std::to_string(wr.size()) + ", " + std::to_string(wl.size()) + ")");
        bool good = true;
        for (const auto& w : wr) good = good && w.differ == 1 && M.find(w.was) != std::string::npos && f.find(w.now) != std::string::npos;
        check(good, "words read in contig direction, old from the old sequence, new from the fill");
        // Flanks that overlap: the fill is shorter than the known bases, which reach into the left contig.
        fillcheck::Known ov; ov.right = L.substr(180) + M.substr(0, 30);
        check(words(M.substr(0, 30), ov).empty(), "known bases that reach into the left flank agree with it");
        ov.right[3] = other(ov.right[3]);
        check(!words(M.substr(0, 30), ov).empty(), "or do not");
        // A moved anchor: 25 flank bases spelled again.
        const auto same = fillcheck::changedWords(contig, 200, 40, 175, 65, L.substr(175) + M, none, k);
        std::string tip = L.substr(175); tip[20] = other(tip[20]);
        const auto diff = fillcheck::changedWords(contig, 200, 40, 175, 65, tip + M, none, k);
        check(same.empty() && !diff.empty(), "a stepped-over tip: respelled as it was, or changed");
        const auto diffR = fillcheck::changedWords(contig, 200, 40, 200, 60, M + std::string(1, other(R[0])) + R.substr(1, 19), none, k);
        check(!diffR.empty(), "the same on the right side");
    }
    // ---- disputed tips
    {
        const std::string contig = L + std::string(40, 'N') + R;
        std::string f = L.substr(175) + M + R.substr(0, 20);
        f[10] = other(f[10]); f[f.size() - 5] = other(f[f.size() - 5]);
        fillcheck::Known none, right, left;
        right.right = M; left.left = M;
        const auto t = fillcheck::disputedTips(contig, 0, 200, 40, 175, 85, f, none);
        check(t.size() == 2 && t[0].left && t[0].bases == 15 && !t[1].left && t[1].bases == 16, "from the first disputed base to the gap, on both sides");
        check(fillcheck::disputedTips(contig, 0, 200, 40, 175, 85, f, right).size() == 1 && fillcheck::disputedTips(contig, 0, 200, 40, 175, 85, f, left).size() == 1,
              "a unitig that goes on behind the tip is not in dispute");
        check(fillcheck::disputedTips(contig, 0, 200, 40, 175, 85, L.substr(175) + M + R.substr(0, 20), none).empty(), "nothing disputed when the tip is spelled as it was");
        // The gap's length and the bases behind it may have changed since; the flanks have not.
        std::vector<std::string> s{L + std::string(7, 'N') + R, contig};
        check(fillcheck::maskTips(s, t) == 31 && s[0] == L.substr(0, 185) + std::string(38, 'N') + R.substr(16) && s[1] == contig, "both tips become N, in their own contig only");
        std::vector<std::string> two{contig + contig};
        check(fillcheck::maskTips(two, t) == 0 && two[0] == contig + contig, "a place that is not unique is left alone");
        std::vector<std::string> gone{L + R};
        check(fillcheck::maskTips(gone, t) == 0 && gone[0] == L + R, "no gap, no change");
    }
    // ---- record lookup, both orientations, shared keys
    {
        GapFlankRecord g;
        g.left = L.substr(168); g.right = R.substr(0, 32); g.nWritten = 40; g.nOpen = 20; g.restore = M.substr(0, 90);
        const std::string s = L + std::string(40, 'N') + R, right = dna(100), plain = dna(100) + "NNN" + right;
        auto a = fillcheck::locate({plain, s}, {g}), b = fillcheck::locate({rc(L).substr(0, 0) + plain, s}, {g, g});
        check(a.size() == 2 && a[0].right.empty() && a[1].right == g.restore && a[1].left.empty(), "found in the second run");
        check(b[1].right.empty(), "a key two records share says nothing");
        const auto c = fillcheck::locate({rc(R) + std::string(40, 'N') + rc(L)}, {g});
        check(c.size() == 1 && c[0].left == rc(g.restore) && c[0].right.empty(), "reversed: the bases adjoin the left flank");
    }

    // ---- closeGaps(): the thin locus T and its relative D share flanks and differ at 4 % over the
    //      middle. T's right unitig begins inside the middle; its first 90 bases are left out while
    //      the gap is open. T at 12x, D at `level` times that.
    int wrongOff = 0, wrongOn = 0, rightOff = 0, rightOn = 0, heldAudit = 0, aloneOff = 0, aloneOn = 0;
    std::string likeOff;
    size_t tipsOn = 0, tipsAudit = 0, tipsWrong = 0;
    for (int trial = 0; trial < 12; ++trial) {
        const std::string A = dna(900), Z = dna(900), mid = dna(260);
        std::string alt = mid;
        for (size_t i = 5; i < alt.size(); i += 25) alt[i] = other(alt[i]);
        const std::string T = A + mid + Z, D = A + alt + Z;
        // T's contig: its own bases up to 30 into the middle, Ns, then from 90 bases before Z on.
        const size_t from = 900 + 30, to = 900 + 170;
        GapFlankRecord g;
        g.nWritten = 60; g.nOpen = 50;
        const std::string contig = T.substr(0, from) + std::string(60, 'N') + T.substr(to + 80);
        g.left = T.substr(from - 32, 32); g.right = T.substr(to + 80, 32); g.restore = T.substr(to, 80);
        for (double level : {0.0, 1.0, 40.0}) {
            Pairs p;
            // In half the trials no read of T crosses the middle (a dropout): nothing may be written then.
            if (trial & 1) { sample(p, T, 12, 0.001, 0, 900 + 75); sample(p, T, 12, 0.001, 900 + 85, T.size()); }
            else sample(p, T, 12, 0.001);
            if (level > 0) sample(p, D, 12 * level, 0.001);
            const SequenceStore st = store(p);
            fillcheck::Context c;
            c.errorRate = 0.0015;
            for (int mode : {0, 1, 2}) {
                std::vector<std::string> s{contig};
                c.mode = mode;
                std::vector<fillcheck::Tip> tips;
                c.tips = &tips;
                c.known = fillcheck::locate(s, {g});
                setenv("TESSERACT_GAPFILL_BACKOFF", "60", 1);
                closeGaps(s, st, 2, 31, 300, nullptr, nullptr, nullptr, nullptr, mode ? &c : nullptr);
                unsetenv("TESSERACT_GAPFILL_BACKOFF");
                const bool shut = s[0].find('N') == std::string::npos, right = s[0] == T;
                if (level == 0) { if (mode == 0) aloneOff += right; if (mode == 1) aloneOn += right; continue; }
                if (level == 1) {   // like depth: exactly today's result
                    if (mode == 0) likeOff = s[0];
                    else check(s[0] == likeOff, "a relative at the same depth: nothing withdrawn");
                    continue;
                }
                if (mode == 0) { wrongOff += shut && !right; rightOff += right; }
                if (mode == 1) {
                    wrongOn += shut && !right; rightOn += right; tipsOn += tips.size();
                    if (right) tipsWrong += tips.size();
                }
                if (mode == 2) tipsAudit += tips.size();
                if (mode == 2) heldAudit += shut && !right;
            }
        }
    }
    std::printf("thin locus with a 40-fold relative, 12 trials: wrong fills %d -> %d, right fills %d -> %d; without relative right %d -> %d\n",
                wrongOff, wrongOn, rightOff, rightOn, aloneOff, aloneOn);
    check(wrongOff >= 4, "the fixture shows the fault without the check");
    check(wrongOn == 0, "no fill of the relative's sequence is left");
    check(rightOn == rightOff && aloneOn == aloneOff && aloneOff >= 5, "right fills stay");
    check(heldAudit == wrongOff, "audit withdraws nothing");
    check(tipsOn >= 1 && tipsAudit == 0 && tipsWrong == 0, "withdrawn fills hand over the tip they dispute, audit and right fills none (" + std::to_string(tipsOn) + ")");
    // A damaged tip that a deep locus overwrites is still repaired: that is what the back-off is for.
    {
        const std::string G = dna(1500);
        Pairs p; sample(p, G, 60, 0.0);
        std::string contig = G.substr(0, 700) + std::string(30, 'N') + G.substr(730);
        contig[690] = other(contig[690]);
        const std::string hurt = contig.substr(640, 60) + G.substr(700, 40);
        p.a.push_back(hurt); p.b.push_back(rc(G.substr(900, 100)));
        const SequenceStore st = store(p);
        fillcheck::Context c; c.errorRate = 0.0015; c.mode = 1; c.known = fillcheck::locate({contig}, {});
        std::vector<std::string> s{contig};
        setenv("TESSERACT_GAPFILL_BACKOFF", "60", 1);
        closeGaps(s, st, 1, 31, 300, nullptr, nullptr, nullptr, nullptr, &c);
        unsetenv("TESSERACT_GAPFILL_BACKOFF");
        check(s[0] == G, "one read against sixty is an error: the tip is respelled");
    }
    std::printf("test_fill_check: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
