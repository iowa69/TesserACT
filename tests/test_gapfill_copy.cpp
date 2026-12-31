// Gaps filled from their own fragments (src/gapfill_copy.h, TESSERACT_GAPFILL_COPY). Simulated loci whose
// truth is known: the right sequence or an open gap are the only correct outcomes, at any depth.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <vector>

#include "steady_draws.h"
#include "gapfill.h"
#include "gapfill_copy.h"
#include "gapfill_thread.h"
#include "kmer.h"
#include "test_env.h"

using namespace ts;
using gapcopy::Fragment;
using gapcopy::Site;
namespace {
int failures = 0, checks = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}
std::mt19937 rng(5);
std::string dna(size_t n) { std::string s(n, 'A'); for (char& c : s) c = codeBase(static_cast<int>(rng() & 3)); return s; }
std::string rc(const std::string& s) { std::string r(s.rbegin(), s.rend()); for (char& c : r) c = codeBase(3 - baseCode(c)); return r; }
char other(char c) { return codeBase((baseCode(c) + 1 + static_cast<int>(rng() % 3)) & 3); }
std::string diverged(std::string s, int every) { for (size_t i = static_cast<size_t>(every) / 2; i < s.size(); i += static_cast<size_t>(every)) s[i] = other(s[i]); return s; }

constexpr size_t L = 150;
// Fragments of 400 +- 60 bases over `g` at `depth` reads per base, 0.3 % errors.
// Without the fragments that have a read over a base in [holeFrom, holeTo).
void sample(std::vector<Fragment>& out, const std::string& g, double depth, size_t holeFrom = 0, size_t holeTo = 0) {
    draws::normal_distribution<double> size(400, 60);
    const int n = static_cast<int>(depth * static_cast<double>(g.size()) / (2 * L));
    auto damaged = [&](std::string s) { for (char& c : s) if (rng() % 1000 < 3) c = other(c); return s; };
    for (int i = 0; i < n; ++i) {
        const size_t F = static_cast<size_t>(std::max(160.0, size(rng)));
        if (F >= g.size()) continue;
        const size_t at = rng() % (g.size() - F + 1);
        auto over = [&](size_t from) { return from < holeTo && from + L > holeFrom; };
        if (over(at) || over(at + F - std::min(F, L))) continue;
        const std::string f = g.substr(at, F);
        const std::string x = damaged(f.substr(0, L)), y = damaged(rc(f).substr(0, L));
        out.push_back(rng() & 1 ? Fragment{x, y} : Fragment{y, x});
    }
}
// The site of a gap [at, at + gap) of `g` (gap < 0: the flanks overlap), words counted over `assembly`,
// with the fragments of `pool` that hold a once-word.
Site siteOf(const std::string& left, const std::string& right, const std::vector<std::string>& assembly, const std::vector<Fragment>& pool) {
    std::unordered_map<Kmer, int, KmerHasher> n;
    auto each = [&](const std::string& s, auto&& fn) {
        for (size_t p = 0; p + gapcopy::kAnchor <= s.size(); ++p) { bool ok = false; const Kmer w = stringToKmer(s.substr(p, gapcopy::kAnchor), gapcopy::kAnchor, ok); if (ok) fn(p, canonical(w, gapcopy::kAnchor)); }
    };
    for (const std::string& s : assembly) each(s, [&](size_t, const Kmer& w) { ++n[w]; });
    Site t;
    t.left = left;
    t.right = right;
    t.leftOnce.assign(left.size(), 0);
    t.rightOnce.assign(right.size(), 0);
    std::unordered_map<Kmer, int, KmerHasher> mine;
    each(left, [&](size_t p, const Kmer& w) { if (n[w] == 1) { t.leftOnce[p] = 1; mine[w] = 1; } });
    each(right, [&](size_t p, const Kmer& w) { if (n[w] == 1) { t.rightOnce[p] = 1; mine[w] = 1; } });
    for (const Fragment& f : pool) {
        bool hit = false;
        for (const std::string* s : {&f.a, &f.b}) for (size_t p = 0; !hit && p + gapcopy::kAnchor <= s->size(); p += 4) { bool ok = false; const Kmer w = stringToKmer(s->substr(p, gapcopy::kAnchor), gapcopy::kAnchor, ok); hit = ok && mine.count(canonical(w, gapcopy::kAnchor)); }
        if (hit) t.fragments.push_back(f);
    }
    return t;
}
gapcopy::Model model() { gapcopy::Model m; m.insert.mean = 400; m.insert.sd = 60; return m; }
enum { Right, Open, Wrong };
int judge(const Site& t, const std::string& truth, bool marked = false) {
    const gapcopy::Verdict v = gapcopy::solve(t, model());
    if (!v.close) return Open;
    const std::string got = t.left.substr(0, t.left.size() - static_cast<size_t>(v.dropLeft)) + v.fill + t.right.substr(static_cast<size_t>(v.dropRight));
    if (got == truth) return Right;
    if (!marked || got.size() != truth.size()) return Wrong;
    const size_t from = t.left.size() - static_cast<size_t>(v.dropLeft);   // wrong, but written as doubtful
    for (size_t i = 0; i < got.size(); ++i) if (got[i] != truth[i] && !(i >= from && i - from < v.weak.size() && v.weak[i - from])) return Wrong;
    return Right;
}

SequenceStore store(const std::vector<Fragment>& p) {
    const auto dir = std::filesystem::temp_directory_path() / ("gapcopy-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    const std::string x = (dir / "1.fa").string(), y = (dir / "2.fa").string();
    { std::ofstream f(x), g(y); for (size_t i = 0; i < p.size(); ++i) { f << ">" << i << "\n" << p[i].a << "\n"; g << ">" << i << "\n" << p[i].b << "\n"; } }
    SequenceStore st; Library l; l.r1 = x; l.r2 = y; std::string e;
    if (!st.load({l}, 1, e)) { std::printf("load: %s\n", e.c_str()); std::exit(2); }
    std::filesystem::remove_all(dir);
    return st;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    constexpr size_t F = 800;

    // ---- unique sequence, 0.3x to 100x of a 20x library, gaps and overlaps, a wrong base in a flank tip
    for (const double depth : {2.0, 6.0, 20.0, 100.0, 600.0, 2000.0}) {
        int n[3] = {0, 0, 0};
        for (int i = 0; i < (depth > 500 ? 3 : 20); ++i) {
            const int gap = (i % 5 == 0) ? -80 : (i % 5 == 1) ? 0 : (i % 5) * 45;
            const std::string g = dna(3000);
            const size_t a = 1400;
            std::string left = g.substr(a - F, F), right = g.substr(static_cast<size_t>(static_cast<int>(a) + gap), F);
            const std::string truth = g.substr(a - F, F + static_cast<size_t>(static_cast<int>(F) + gap));
            if (i % 3 == 0) left[F - 5] = other(left[F - 5]);
            std::vector<Fragment> pool;
            sample(pool, g, depth);
            ++n[judge(siteOf(left, right, {left, right}, pool), truth, true)];
        }
        const std::string at = " at " + std::to_string(depth) + "x";
        check(n[Wrong] == 0, "unique gaps: none wrong" + at);
        if (depth >= 20) check(n[Open] == 0, "unique gaps: all closed" + at + " (" + std::to_string(n[Open]) + " open)");
        std::printf("  unique%s: right %d open %d wrong %d\n", at.c_str(), n[Right], n[Open], n[Wrong]);
    }

    // ---- the gap lies in a repeat; the other copy is as deep, or 10 or 100 times deeper
    for (const double ratio : {0.1, 1.0, 10.0, 100.0}) {
        int n[3] = {0, 0, 0};
        for (int i = 0; i < 12; ++i) {
            const std::string rep = dna(260), copy = diverged(rep, 60);
            const std::string g3 = dna(1300), g = dna(1300) + rep + g3, h3 = dna(1300), h = dna(1300) + copy + h3;
            const std::string left = g.substr(1400 - F, F), right = g.substr(1500, F), truth = g.substr(1400 - F, F + 100 + F);
            std::vector<Fragment> pool;
            sample(pool, g, 20);
            sample(pool, h, 20 * ratio);
            ++n[judge(siteOf(left, right, {left, right, h}, pool), truth, true)];
        }
        check(n[Wrong] == 0, "two copies, other at " + std::to_string(ratio) + ": none wrong");
        check(n[Right] >= 10, "two copies, other at " + std::to_string(ratio) + ": closed with the own copy (" + std::to_string(n[Right]) + " of 12)");
        std::printf("  copy ratio %.1f: right %d open %d wrong %d\n", ratio, n[Right], n[Open], n[Wrong]);
    }

    // ---- MUST REFUSE: both flanks shared by two loci that the assembly holds once
    {
        int n[3] = {0, 0, 0};
        for (int i = 0; i < 12; ++i) {
            const std::string a = dna(1300), b = dna(1300), x = dna(120), y = i % 2 ? dna(120) : diverged(x, 12);
            const std::string left = a.substr(1300 - F), right = b.substr(0, F);
            std::vector<Fragment> pool;
            sample(pool, a + x + b, 20);
            sample(pool, a + y + b, i % 3 == 0 ? 20 : 8);
            ++n[judge(siteOf(left, right, {left, right}, pool), left + x + right)];
        }
        check(n[Right] + n[Wrong] == 0, "two sequences behind the same flanks: refused (" + std::to_string(n[Open]) + " of 12)");
    }

    // ---- MUST REFUSE OR BE RIGHT: a tandem array longer than the reads
    {
        int n[3] = {0, 0, 0};
        for (int i = 0; i < 16; ++i) {
            const std::string u = dna(static_cast<size_t>(60 + 20 * (i % 4))), l = dna(1300), r = dna(1300);
            std::string arr;
            for (int c = 0; c < 3 + i % 3; ++c) arr += u;
            const std::string left = l.substr(1300 - F), right = r.substr(0, F);
            std::vector<Fragment> pool;
            sample(pool, l + arr + r, i % 2 ? 40 : 15);
            ++n[judge(siteOf(left, right, {left, right}, pool), left + arr + right)];
        }
        check(n[Wrong] == 0, "tandem array: no wrong number of units (" + std::to_string(n[Wrong]) + " wrong)");
        std::printf("  tandem: right %d open %d wrong %d\n", n[Right], n[Open], n[Wrong]);
    }

    // ---- MUST REFUSE: nobody read the stretch between the flanks, and one molecule has lost it
    {
        int closed = 0, alone = 0;
        for (int i = 0; i < 24; ++i) {
            const std::string a = dna(1500), x = dna(static_cast<size_t>(50 + 50 * (i % 4))), b = dna(1500);
            std::vector<Fragment> pool;
            sample(pool, a + x + b, 40, 1500, 1500 + x.size());
            const std::string f = (a + b).substr(1400 + rng() % 40, 400);
            pool.push_back({f.substr(0, L), rc(f).substr(0, L)});
            // A clean library: strays alone would not stop it.
            gapcopy::Model clean = model();
            clean.stray = 0.003;
            const gapcopy::Verdict v = gapcopy::solve(siteOf(a.substr(1500 - F), b.substr(0, F), {a, b}, pool), clean);
            closed += v.close + gapcopy::solve(siteOf(a.substr(1500 - F), b.substr(0, F), {a, b}, pool), model()).close;
            alone += std::string(v.why) == "one_fragment";
        }
        check(closed == 0, "one molecule without the stretch: open (" + std::to_string(closed) + " closed)");
        check(alone >= 12, "one molecule without the stretch: refused for that reason (" + std::to_string(alone) + " of 24)");
    }

    // ---- MUST REFUSE: A-R-B and D-R-C are true, the scaffold says A|C; A|B is closed
    for (const size_t R : {200u, 300u, 400u}) {
        int closed = 0, n[3] = {0, 0, 0};
        for (int i = 0; i < 12; ++i) {
            const std::string a = dna(1500), b = dna(1500), c = dna(1500), d = dna(1500), r = dna(R);
            std::vector<Fragment> pool;
            sample(pool, a + r + b, 20);
            sample(pool, d + r + c, 20);
            closed += gapcopy::solve(siteOf(a.substr(1500 - F), c.substr(0, F), {a, b, c, d}, pool), model()).close;
            ++n[judge(siteOf(a.substr(1500 - F), b.substr(0, F), {a, b, c, d}, pool), a.substr(1500 - F) + r + b.substr(0, F), true)];
        }
        const std::string at = " (repeat of " + std::to_string(R) + ")";
        check(closed == 0, "wrong neighbours: open" + at + ", closed " + std::to_string(closed));
        check(n[Wrong] == 0 && (R > 300 || n[Right] >= 9), "true neighbours: closed rightly" + at + ", right " + std::to_string(n[Right]) + " wrong " + std::to_string(n[Wrong]));
    }

    // ---- one flank lies inside the other: no place between them, and nothing read outside the arrays
    {
        const std::string g = dna(3000);
        const size_t at[2][4] = {{500, 500, 870, 100}, {1000, 120, 950, 800}};
        for (const auto& x : at) {
            const std::string left = g.substr(x[0], x[1]), right = g.substr(x[2], x[3]);
            std::vector<Fragment> pool;
            sample(pool, g.substr(300, 1700), 30);
            const gapcopy::Verdict v = gapcopy::solve(siteOf(left, right, {left, right}, pool), model());
            check(!v.close && v.carried >= 0 && v.carried < 10000, std::string("a flank inside the other: open, ") + v.why);
        }
    }

    // ---- nothing to go by
    {
        const std::string g = dna(2000);
        check(judge(siteOf(g.substr(0, F), g.substr(900, F), {g}, {}), "") == Open, "no fragment: open");
        std::vector<Fragment> pool;                       // all fragments end before the gap
        sample(pool, g.substr(0, 800), 30);
        sample(pool, g.substr(900, 900), 30);
        check(judge(siteOf(g.substr(0, F), g.substr(900, F), {g.substr(0, F), g.substr(900, F)}, pool), "") == Open, "no read in the gap: open");
    }

    // ---- insert sizes as measured
    {
        std::vector<Site> sites;
        std::vector<std::string> known;
        for (int i = 0; i < 64; ++i) {
            const std::string g = dna(2120);
            std::vector<Fragment> pool;
            sample(pool, g, 40);
            sites.push_back(siteOf(g.substr(0, 1000), g.substr(1120), {g}, pool));
            known.push_back(g);
        }
        gapcopy::Insert prior;
        prior.mean = 300; prior.sd = 100;
        const gapcopy::Insert m = gapcopy::measureInsert(sites, 0, known, known.size(), prior);
        check(std::fabs(m.mean - 400) < 8 && std::fabs(m.sd - 60) < 8, "insert sizes measured: " + std::to_string(m.mean) + " +- " + std::to_string(m.sd));
        check(m.at(400) < 0.3 && std::fabs(m.at(520) - 2.0) < 0.6 && m.at(5000) > 20, "insert cost follows the law");
        check(gapcopy::measureInsert(sites, 0, known, 0, prior).mean == 300, "no fragments: the given law stays");
        // Learned: a library that behaves is trusted, one with too few controls is not.
        gapcopy::Learned few, enough;
        gapcopy::learn({sites.begin(), sites.begin() + 5}, 0, {known.begin(), known.begin() + 5}, 5, prior, 2, few);
        check(!few.trusted, "five controls: not trusted");
        gapcopy::learn(sites, 0, known, known.size(), prior, 2, enough);
        check(enough.trusted && enough.wrong == 0 && std::fabs(enough.model.error - 0.003) < 0.001, "64 controls: trusted, error rate found (" + enough.line + ")");
        // MUST REFUSE: "known" sequence that is not what the reads show.
        std::vector<std::string> lie = known;
        for (size_t i = 0; i < lie.size(); i += 5) lie[i].erase(1050, 10);
        gapcopy::Learned bad;
        gapcopy::learn(sites, 0, lie, lie.size(), prior, 2, bad);
        check(!bad.trusted && bad.wrong > 0, "a library where the rule errs is not trusted");
        check(enough.holes == 64 && enough.holesClosed == 0, "reads over the gap taken away: all open (" + std::to_string(enough.holesClosed) + " closed)");
        check(enough.pass[0][0] && enough.thin > 0 && enough.thin < 12, "full depth passes, thin ends at " + std::to_string(enough.thin));
        // The rule errs at the places at repeats only: these stay open, the others are used.
        std::vector<Site> two = sites;
        std::vector<std::string> knownTwo = known;
        for (size_t i = 0; i < sites.size(); ++i) {
            two.push_back(sites[i]);
            std::fill(two.back().leftOnce.end() - 60, two.back().leftOnce.end(), 0);
            knownTwo.push_back(i % 8 == 0 ? known[i].substr(0, 1050) + known[i].substr(1060) : known[i]);
        }
        gapcopy::Learned part;
        gapcopy::learn(two, 0, knownTwo, known.size(), prior, 2, part);
        gapcopy::Verdict deep;
        deep.carried = 1000;
        check(part.pass[0][0] && !part.pass[0][1] && part.uses(deep, two[0]) && !part.uses(deep, two.back()), "errors at repeats stop the closures at repeats only (" + part.line + ")");
        // MUST REFUSE: molecules that lost a stretch are common in this library. Only the windows without reads over the gap show it.
        std::vector<Site> torn = sites;
        for (size_t i = 0; i < torn.size(); i += 4)
            for (int m = 0; m < 3; ++m) {
                const std::string f = (known[i].substr(0, 1000) + known[i].substr(1120)).substr(900 + rng() % 40, 400);
                torn[i].fragments.push_back({f.substr(0, L), rc(f).substr(0, L)});
            }
        gapcopy::Learned lost;
        gapcopy::learn(torn, 0, known, known.size(), prior, 2, lost);
        check(lost.holesClosed > 0 && !lost.trusted, "a library whose molecules lose stretches is not trusted (" + lost.line + ")");
        // The fragments read when needed: the same result as with all of them held.
        std::vector<Site> bare = sites;
        for (Site& t : bare) t.fragments.clear();
        gapcopy::Learned lazy;
        gapcopy::learn(bare, 0, known, known.size(), prior, 3, lazy, [&](size_t i) { return sites[i].fragments; });
        check(lazy.line == enough.line, "fragments read on demand: same result");
    }

    // ---- closeGaps(): the ladder writes the deeper copy, the own fragments the right one
    {
        int ladderWrong = 0, wrong = 0, right = 0, flagOff = 0, audit = 0;
        for (int i = 0; i < 6; ++i) {
            // The copies differ inside the gap only: the ladder sees two ways and takes the deeper one.
            const std::string rep = dna(260);
            std::string copy = rep;
            for (size_t x : {110u, 121u, 150u}) copy[x] = other(copy[x]);
            const std::string g3 = dna(2500), g = dna(2500) + rep + g3, h3 = dna(2500), h = dna(2500) + copy + h3;
            const std::string scaffold = g.substr(0, 2570) + std::string(100, 'N') + g.substr(2690);
            std::vector<Fragment> pool;
            sample(pool, g, 20);
            sample(pool, h, 200);
            std::vector<std::string> plain;
            for (int c = 0; c < 80; ++c) { plain.push_back(dna(2120)); sample(pool, plain.back(), 15); }
            const SequenceStore reads = store(pool);
            GapFillThreadContext ctx;
            ctx.copyControls = plain;
            ctx.insertMean = 400;
            ctx.insertSd = 60;
            std::vector<std::string> base{scaffold, h};
            for (const std::string& p : plain) base.push_back(p);
            auto run = [&](const char* flag) {
                if (flag) setenv("TESSERACT_GAPFILL_COPY", flag, 1); else unsetenv("TESSERACT_GAPFILL_COPY");
                std::vector<std::string> c = base;
                closeGaps(c, reads, 2, 31, 300, nullptr, nullptr, nullptr, &ctx);
                unsetenv("TESSERACT_GAPFILL_COPY");
                return c;
            };
            const auto none = run(nullptr), zero = run("0"), two = run("2"), one = run("1");
            flagOff += none == zero;
            audit += none == two;
            ladderWrong += none[0].find('N') == std::string::npos && none[0] != g;
            if (one[0].find('N') == std::string::npos) (one[0] == g ? right : wrong) += 1;
        }
        std::printf("  closeGaps: ladder wrong %d, with the flag right %d wrong %d of 6\n", ladderWrong, right, wrong);
        check(ladderWrong >= 4, "closeGaps: this case does mislead the ladder (" + std::to_string(ladderWrong) + " of 6)");
        check(flagOff == 6, "closeGaps: flag 0 = flag unset");
        check(audit == 6, "closeGaps: audit changes nothing");
        check(wrong == 0 && right >= 5, "closeGaps: flag 1 writes the own copy");
    }
    // ---- closeGaps(): one molecule without the stretch, weak bases next to another gap, the counts
    {
        int wrong = 0, open = 0, counts = 0, marked = 0, source = 0, lower = 0;
        for (int i = 0; i < 4; ++i) {
            const std::string a = dna(2500), x = dna(100), b = dna(2500);
            // The second scaffold: a gap with thin reads, and 75 bases behind it one that nobody can close.
            const std::string g = dna(3000), far = dna(2500);
            std::vector<Fragment> pool;
            sample(pool, a + x + b, 40, 2500, 2600);
            const std::string f = (a + b).substr(2400 + rng() % 40, 400);
            pool.push_back({f.substr(0, L), rc(f).substr(0, L)});
            sample(pool, g, 25, 1450, 1451);
            for (int m = 0; m < 2; ++m) { const std::string h = g.substr(static_cast<size_t>(1330 + 20 * m), 400); pool.push_back({h.substr(0, L), rc(h).substr(0, L)}); }
            sample(pool, far, 25);
            std::vector<std::string> plain;
            for (int c = 0; c < 80; ++c) { plain.push_back(dna(2120)); sample(pool, plain.back(), 15); }
            const SequenceStore reads = store(pool);
            GapFillThreadContext ctx;
            std::vector<dsingle::Junction> marks;
            ctx.copyControls = plain;
            ctx.insertMean = 400;
            ctx.insertSd = 60;
            ctx.copyJunctions = &marks;
            std::vector<std::string> c{a + std::string(100, 'N') + b, g.substr(0, 1430) + std::string(40, 'N') + g.substr(1470, 75) + std::string(30, 'N') + far};
            for (const std::string& p : plain) c.push_back(p);
            setenv("TESSERACT_GAPFILL_COPY", "1", 1);
            const GapFillStats st = closeGaps(c, reads, 2, 31, 300, nullptr, nullptr, nullptr, &ctx);
            unsetenv("TESSERACT_GAPFILL_COPY");
            (c[0].find('N') == std::string::npos ? wrong : open) += 1;
            counts += st.gapsClosed + st.gapsAmbiguous + st.gapsNoPath == 3;
            for (const dsingle::Junction& j : marks) {
                ++marked;
                source += std::string(j.stage) == "gapfill_copy" && std::string(j.row) == "one_fragment_or_disputed" && j.left.find('N') == std::string::npos && j.right.find('N') == std::string::npos && j.right.size() >= 31;
                std::vector<std::string> written = c, names(c.size(), "r"), rows;
                const dsingle::MarkStats ms = dsingle::markWeak(c, names, {j}, written, rows);
                lower += ms.located == 1 && rows.size() == 1 && rows[0].find("gapfill_copy") != std::string::npos;
            }
        }
        std::printf("  closeGaps, one molecule without the stretch: wrong %d open %d; counts right %d of 4; marked closures %d\n", wrong, open, counts, marked);
        check(wrong == 0, "closeGaps: one molecule without the stretch closes nothing");
        check(counts == 4, "closeGaps: closed + ambiguous + unspanned = all gaps (" + std::to_string(counts) + " of 4)");
        check(marked == source && marked == lower, "closeGaps: weak bases are found again, under their own name (" + std::to_string(marked) + "/" + std::to_string(source) + "/" + std::to_string(lower) + ")");
    }
    // ---- the edit log names the stage a mark comes from
    {
        const std::string g = dna(300);
        dsingle::Junction bridge, fill;
        bridge.left = g.substr(40, 60); bridge.gap = g.substr(100, 20); bridge.right = g.substr(120, 60); bridge.weak.assign(20, 1);
        fill = bridge;
        fill.stage = "gapfill_copy";
        fill.row = "one_fragment_or_disputed";
        std::vector<std::string> written{g}, rows;
        dsingle::markWeak({g}, {"r"}, {bridge, fill}, written, rows);
        check(rows.size() == 2 && rows[0].rfind("r\tdropout_single\tone_read_bridge\t100\t120", 0) == 0 && rows[1].rfind("r\tgapfill_copy\tone_fragment_or_disputed\t100\t120", 0) == 0,
              "edit log: the bridge row as before, the fill under its own name");
    }
    // ---- one fragment supports one join: a fragment that made a join elsewhere closes no gap, and none closes two
    {
        const std::string a = dna(1500), x = dna(30), b = dna(1500), g = a + x + b;
        std::vector<Fragment> pool;
        sample(pool, a, 15);
        sample(pool, b, 15);
        for (int m = 0; m < 3; ++m) { const std::string f = g.substr(static_cast<size_t>(1395 + 25 * m), 400); pool.push_back({f.substr(0, L), rc(f).substr(0, L)}); }
        for (int m = 0; m < 2; ++m) { const std::string f = g.substr(static_cast<size_t>(1200 + 20 * m), 400); pool.push_back({f.substr(0, L), rc(f).substr(0, L)}); }
        Site t = siteOf(a.substr(600), b.substr(0, 900), {a, b}, pool);
        const size_t n = t.fragments.size();
        const gapcopy::Verdict all = gapcopy::solve(t, model());
        check(all.close && all.fill == x && all.fresh == all.carried && all.support.size() >= 2, "spent: the gap closes on its own fragments");
        const std::vector<uint32_t> support = all.support;
        for (uint32_t s : support) t.fragments[s].spent = true;
        const gapcopy::Verdict none = gapcopy::solve(t, model());
        check(!none.close && std::string(none.why) == "fragment_spent" && none.fresh == 0 && none.support.empty() && none.carried == all.carried,
              std::string("spent: the same fragments close nothing when they support another join (") + none.why + ")");
        for (uint32_t s : support) t.fragments[s].spent = false;
        for (size_t s = 1; s < support.size(); ++s) t.fragments[support[s]].spent = true;
        check(!gapcopy::solve(t, model()).close, "spent: one fragment that is left is not enough");
        t.fragments.push_back(t.fragments[support.back()]);
        t.fragments.back().spent = false;
        check(t.fragments.size() == n + 1 && gapcopy::solve(t, model()).fresh <= 1, "spent: a copy of a spent molecule is spent");
    }
    {
        // Two gaps 150 bases apart, both crossed by the same fragments only; and one gap whose fragments the graph has used.
        int two = 0, shared = 0, used = 0, unused = 0;
        for (int i = 0; i < 3; ++i) {
            const std::string g = dna(3000), h = dna(3000);
            std::vector<Fragment> pool;
            sample(pool, g, 25, 1430, 1670);
            sample(pool, h, 25, 1480, 1520);
            std::set<uint64_t> spent;
            for (int m = 0; m < 4; ++m) { const std::string f = g.substr(static_cast<size_t>(1340 + 10 * m), 400); pool.push_back({f.substr(0, L + 50), rc(f).substr(0, L + 50)}); }
            const size_t hFrom = pool.size();
            for (int m = 0; m < 4; ++m) { const std::string f = h.substr(static_cast<size_t>(1390 + 15 * m), 400); pool.push_back({f.substr(0, L), rc(f).substr(0, L)}); }
            const size_t hTo = pool.size();
            std::vector<std::string> plain;
            for (int c = 0; c < 200; ++c) { plain.push_back(dna(2120)); sample(pool, plain.back(), 15); }
            const SequenceStore reads = store(pool);
            for (int mode = 0; mode < 3; ++mode) {   // no ledger, an empty one, one that holds the fragments of h
                GapFillThreadContext ctx;
                ctx.copyControls = plain;
                ctx.insertMean = 400;
                ctx.insertSd = 60;
                if (mode == 2) for (size_t p = hFrom; p < hTo; ++p) spent.insert(p);
                if (mode > 0) ctx.spentFragments = &spent;
                std::vector<gapcopy::Place> places(3);
                std::vector<std::string> c{g.substr(0, 1440) + std::string(40, 'N') + g.substr(1480, 150) + std::string(30, 'N') + g.substr(1660),
                                           h.substr(0, 1490) + std::string(20, 'N') + h.substr(1510)};
                for (const std::string& p : plain) c.push_back(p);
                places[0].start = 1440; places[0].len = 40;
                places[1].start = 1630; places[1].len = 30;
                places[2].contig = 1; places[2].start = 1490; places[2].len = 20;
                gapcopy::Learned learned;
                gapcopy::Insert insert;
                insert.mean = 400;
                insert.sd = 60;
                const std::vector<gapcopy::Outcome> o = gapcopy::run(c, reads, places, plain, insert, 2, learned, ctx.spentFragments);
                const int both = o[0].v.close + o[1].v.close;
                if (mode == 0) two += both;
                if (mode == 1) { shared += both; unused += o[2].v.close; }
                if (mode == 2) used += o[2].v.close;
            }
        }
        std::printf("  spent fragments: neighbouring gaps closed without a ledger %d, with one %d of 6; gap of used fragments closed %d, of unused %d of 3\n", two, shared, used, unused);
        check(two == 6 && shared == 3, "spent: the same fragments close one of two gaps (" + std::to_string(two) + ", " + std::to_string(shared) + ")");
        check(unused == 3 && used == 0, "spent: fragments of a graph join close no gap (" + std::to_string(unused) + ", " + std::to_string(used) + ")");
    }
    std::printf("test_gapfill_copy: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
