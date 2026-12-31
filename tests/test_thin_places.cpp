// TESSERACT_THIN_PLACES (src/thin_places.{h,cpp}): joins, copies and tails that rest on single molecules.
// Truth is simulated: a genome read thinly, and records written wrongly on purpose.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "steady_draws.h"
#include "test_env.h"
#include "thin_places.h"

using namespace ts;
using namespace ts::thinplaces;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(7);
std::string randomSeq(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; return s; }
std::string rc(std::string s) { std::string r(s.rbegin(), s.rend()); for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A'; return r; }
struct Files { std::ofstream a, b; size_t n = 0; };
void pair(Files& f, std::string x, std::string y, double wrong) {
    for (std::string* s : {&x, &y}) for (char& c : *s) if (draws::uniform_real_distribution<>(0, 1)(rng) < wrong) c = "ACGT"[rng() & 3];
    if (rng() & 1) x.swap(y);
    f.a << "@r" << f.n << "/1\n" << x << "\n+\n" << std::string(x.size(), 'I') << "\n";
    f.b << "@r" << f.n++ << "/2\n" << y << "\n+\n" << std::string(y.size(), 'I') << "\n";
}
void sequence(Files& f, const std::string& g, double depth) {
    draws::normal_distribution<double> length(400, 60);
    for (size_t i = 0; i < static_cast<size_t>(static_cast<double>(g.size()) * depth / 300); ++i) {
        const size_t n = static_cast<size_t>(std::max(160.0, length(rng))), p = rng() % (g.size() - n), q = rng() % 500 == 0 ? rng() % (g.size() - n) : p;
        pair(f, g.substr(p, 150), rc(g.substr(q + n - 150, 150)), 0.002);
    }
}
size_t lengthOf(const Result& r, size_t i) { size_t n = 0; for (const Span& s : r.keep[i]) n += s.to - s.from; return n; }
}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    testenv::clearTesseractEnv();
    const std::string dir = (std::filesystem::temp_directory_path() / ("test_thin_places_" + std::to_string(::getpid()))).string();
    std::filesystem::create_directories(dir);

    std::printf("== fragment lengths\n");
    std::vector<int> inserts;
    for (int i = 301; i <= 500; ++i) for (int j = 0; j < 10; ++j) inserts.push_back(i);
    inserts.push_back(90000);
    const Lengths l = lengthsOf(inserts);
    check(l.high <= 500 && l.low >= 301, "one odd pair does not stretch the range");
    check(l.atLeast(0) == 1 && l.atLeast(600) == 0 && std::abs(l.atLeast(401) - 0.5) < 0.02, "share of fragments of a length and more");

    std::printf("== one lost mate\n");
    const double stray = 1e-3;
    check(awayWeight({100, 5000, true}, 0, l, stray).wrong > 5, "room for every fragment, mate elsewhere: speaks against the place");
    check(std::abs(awayWeight({100, 120, true}, 0, l, stray).wrong) < 1e-9, "the record ends before any fragment does: says nothing");
    check(std::abs(awayWeight({600, 5000, true}, 0, l, stray).wrong) < 1.0, "too far from the place to reach it: says nothing");
    check(awayWeight({100, 5000, true}, 450, l, stray).wrong < awayWeight({100, 5000, true}, 0, l, stray).wrong, "shared bases behind the place explain it less");
    check(awayWeight({50, 5000, false}, 200, l, stray).rightShared > 0, "a read in shared bases may come from the other copy although the place is right");

    std::printf("== one place\n");
    const std::vector<std::pair<int, double>> twice{{15, 0.02}, {30, 0.015}, {75, 0.01}};
    const std::vector<Away> lost{{100, 5000, true}, {150, 5000, true}, {200, 5000, true}, {120, 5000, false}, {180, 5000, false}};
    const std::vector<Across> one{{60, true}};
    std::vector<Across> many(12, Across{300, true});
    check(weigh(one, lost, l, stray, 1e-3, 100, twice).logOdds > 20, "one molecule for, five pairs against: wrong");
    check(weigh(one, {}, l, stray, 1e-3, 100, twice).logOdds < 0.1, "one molecule for, nothing against: not wrong");
    check(weigh(many, {lost[0]}, l, stray, 1e-3, 100, twice).logOdds < 0, "twelve molecules for, one pair against: right");
    check(weigh(one, {lost[0]}, l, stray, 1e-3, 100, twice).logOdds < weigh(one, lost, l, stray, 1e-3, 100, twice).logOdds, "more pairs against weigh more");

    std::printf("== a thin library\n");
    const std::string g = randomSeq(120000);
    Files f;
    f.a.open(dir + "/1.fq"); f.b.open(dir + "/2.fq");
    sequence(f, g, 9);
    // One read glued from two far places, and records written from it.
    const std::string glued = g.substr(30000 - 75, 75) + g.substr(80000, 75);
    pair(f, glued, rc(g.substr(80200, 150)), 0);
    // A foreign molecule, and one of another genome that two molecules show.
    const std::string foreign = randomSeq(260), second = randomSeq(300);
    pair(f, foreign.substr(0, 150), rc(foreign.substr(110)), 0);
    pair(f, second.substr(0, 150), rc(second.substr(130, 150)), 0);
    pair(f, second.substr(20, 150), rc(second.substr(150)), 0);
    f.a.close(); f.b.close();
    const std::vector<certainty::Library> files{{dir + "/1.fq", dir + "/2.fq", false}};
    const std::vector<std::string> good{g.substr(0, 60000), g.substr(60000)};
    const std::vector<std::string> bad{g.substr(20000, 10000) + g.substr(80000, 10000), g.substr(0, 20000), g.substr(30000, 50000), g.substr(90000)};
    Stats s;
    s.mode = 1;
    Result r = run(good, files, 3, 500, s);
    check(s.idle.empty() && s.placed > 6000, "the reads find their places");
    check(r.places.empty() && r.keep[0].size() == 1 && r.keep[1].size() == 1, "a right text is not cut");
    check(lengthOf(r, 0) + lengthOf(r, 1) + 400 > g.size(), "and keeps its ends");
    {
        Stats u;
        u.mode = 1;
        const std::vector<std::string> odd{good[0], good[1], foreign, second, g.substr(1000, 300)};      // the last one stands twice: no read is placed on it alone
        const Result o = run(odd, files, 3, 100, u);
        check(o.alone == std::vector<uint8_t>({0, 0, 1, 0, 0}) && u.aloneRecords == 1 && u.aloneBases == 260, "only the record that one molecule made is alone");
        check(r.aloneCount() == 0, "none of the genome is");
    }
    Stats t;
    t.mode = 1;
    r = run(bad, files, 3, 500, t);
    check(r.keep[0].size() == 2, "the glued place is cut");
    if (!r.places.empty()) check(std::abs(static_cast<long>(r.places[0].at) - 10000) < 160 && r.places[0].record == 0, "where it was glued, within a read (" + std::to_string(r.places[0].at) + ")");
    check(!contradicted(bad[0]), "nothing is remembered before");
    remember(bad, r);
    std::string open = bad[0];
    open[9995] = 'N';
    check(contradicted(bad[0]) && contradicted(rc(bad[0])) && contradicted(open), "the cut place is known again, on either strand and with an N");
    check(!contradicted(g) && !contradicted(bad[0].substr(0, 9990)) && !contradicted(std::string(300, 'N')), "the right text, one side alone and a gap are not it");
    forget();
    check(!contradicted(bad[0]), "and forgotten");
    size_t others = 0;
    for (size_t i = 1; i < bad.size(); ++i) others += r.keep[i].size() != 1;
    check(others == 0 && t.cuts == 1, "nothing else is");
    Stats u;
    u.mode = 1;
    const Result again = run(bad, files, 1, 500, u);
    bool same = again.keep.size() == r.keep.size();
    for (size_t i = 0; same && i < r.keep.size(); ++i) {
        same = again.keep[i].size() == r.keep[i].size();
        for (size_t j = 0; same && j < r.keep[i].size(); ++j) same = again.keep[i][j].from == r.keep[i][j].from && again.keep[i][j].to == r.keep[i][j].to;
    }
    check(same, "one thread and three agree");

    std::printf("== an end that is a copy\n");
    // The last 80 bases of the first record come from inside the second one, on the word of one read.
    Files h;
    h.a.open(dir + "/3.fq"); h.b.open(dir + "/4.fq");
    sequence(h, g.substr(0, 40000), 9); sequence(h, g.substr(60000, 40000), 9);
    pair(h, g.substr(39930, 70) + g.substr(80000, 80), rc(g.substr(80200, 150)), 0);
    h.a.close(); h.b.close();
    Stats v;
    v.mode = 1;
    const std::vector<std::string> copied{g.substr(0, 40000) + g.substr(80000, 80), g.substr(60000, 40000)};
    const std::vector<certainty::Library> two{certainty::Library{dir + "/3.fq", dir + "/4.fq", false}}, none{certainty::Library{dir + "/none.fq", dir + "/none2.fq", false}};
    r = run(copied, two, 2, 500, v);
    check(r.keep[0].back().to <= 40000 + 15 && r.keep[0].back().to > 39800, "a copied end goes (" + std::to_string(r.keep[0].back().to) + ")");
    check(r.keep[1].size() == 1 && lengthOf(r, 1) > 39800, "the record it was copied from stays");

    std::printf("== a gap with nothing behind it\n");
    {
        const auto left = [](const std::string& s, Span x, const std::vector<Span>& blank) { x = outermost(s, x, blank); return std::make_pair(x.from, x.to); };
        const auto is = [](size_t a, size_t b) { return std::make_pair(a, b); };
        check(left("ACGTACGT", {0, 8}, {}) == is(0, 8) && left("ACNNNNGT", {0, 8}, {}) == is(0, 8), "letters at both ends: as it was");
        check(left("ACGTNNNN", {0, 8}, {}) == is(0, 4) && left("NNNNACGT", {0, 8}, {}) == is(4, 8), "a gap at an end goes");
        check(left("ACGTNNGT", {0, 8}, {{6, 8}}) == is(0, 4) && left("ACNNNCGT", {0, 8}, {{0, 2}, {5, 6}}) == is(6, 8), "with the piece behind it when that is given up");
        check(left("ACNGNTGT", {0, 8}, {{3, 4}, {5, 6}}) == is(0, 8), "what is blank inside stays inside");
        const std::pair<size_t, size_t> none = left("ACNNGT", {0, 6}, {{0, 2}, {4, 6}});
        check(none.first == none.second, "nothing left is an empty span");
        // One pair of reads shows the last piece, with letters that it is not sure of; and the same record turned around.
        const std::string beyond = randomSeq(80), unsure = std::string(70, 'I') + std::string(80, '-'), sure(150, 'I');
        const std::vector<certainty::Library> weak{certainty::Library{dir + "/5.fq", dir + "/6.fq", false}};
        Files q;
        q.a.open(weak[0].r1); q.b.open(weak[0].r2);
        sequence(q, g.substr(0, 40000), 9); sequence(q, g.substr(60000, 40000), 9);
        q.a << "@weak/1\n" << g.substr(38700, 150) << "\n+\n" << sure << "\n";
        q.b << "@weak/2\n" << rc(g.substr(38950, 70) + beyond) << "\n+\n" << std::string(unsure.rbegin(), unsure.rend()) << "\n";
        q.a.close(); q.b.close();
        const std::string odd = g.substr(0, 39000) + std::string(20, 'N') + beyond;
        std::string turned(odd.rbegin(), odd.rend());
        for (char& c : turned) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
        ::setenv("TESSERACT_THIN_LETTERS", "1", 1);          // as the flow for thin libraries does: without it no letter counts as unsure
        for (const std::string& s : {odd, turned}) {
            Stats u;
            u.mode = 1;
            const std::vector<std::string> both{s, g.substr(60000, 40000)};
            const Result o = run(both, weak, 2, 500, u);
            std::string text = s;
            for (const Span& b : o.blank[0]) for (size_t x = b.from; x < b.to; ++x) text[x] = 'N';
            text = text.substr(o.keep[0][0].from, o.keep[0][0].to - o.keep[0][0].from);
            check(o.keep[0].size() == 1 && text.find('N') == std::string::npos && text.size() <= 39000 && text.size() > 38800,
                  "a piece that is given up takes its gap with it (" + std::to_string(text.size()) + " of " + std::to_string(s.size()) + ")");
        }
        ::unsetenv("TESSERACT_THIN_LETTERS");
    }

    std::printf("== a cut inside a filled gap\n");
    {   // One read closed a gap between two far places, and its 33 letters stand in no segment of the graph.
        const std::string fill = randomSeq(33), left = g.substr(20000, 10000), right = g.substr(80000, 10000);
        const std::vector<certainty::Library> closed{certainty::Library{dir + "/7.fq", dir + "/8.fq", false}}, half{certainty::Library{dir + "/9.fq", dir + "/10.fq", false}};
        for (const auto* files : {&closed, &half}) {
            Files q;
            q.a.open((*files)[0].r1); q.b.open((*files)[0].r2);
            sequence(q, g, 9);
            pair(q, left.substr(9940) + fill + right.substr(0, 57), rc(right.substr(200, 150)), 0);
            // A second molecule goes on from the left side for ten of those letters: they have a witness of their own.
            if (files == &half) pair(q, left.substr(9600, 150), rc(left.substr(9860) + fill.substr(0, 10)), 0);
        }
        const std::vector<std::string> texts{left + fill + right, g.substr(0, 20000), g.substr(30000, 50000), g.substr(90000)};
        const std::vector<std::string> segments{g.substr(0, 30000), rc(g.substr(29970, 50030)), g.substr(79970)};      // a segment may stand turned around
        std::vector<const std::string*> graph;
        for (const std::string& x : segments) graph.push_back(&x);
        size_t at = 0;                                        // where the last run cut: within a read, not always inside the filling
        const auto spans = [&](const std::vector<certainty::Library>& files, const std::vector<const std::string*>* known, int threads, Stats& st) {
            st.mode = 1;
            const Result o = run(texts, files, threads, 500, st, nullptr, known);
            at = o.places.size() == 1 ? o.places[0].at : 0;
            std::string line;
            for (const Span& x : o.keep[0]) line += std::to_string(x.from) + "-" + std::to_string(x.to) + " ";
            for (size_t i = 1; i < o.keep.size(); ++i) if (o.keep[i].size() != 1) line += "cut ";
            return line;
        };
        const std::string end = std::to_string(texts[0].size());
        Stats a, b, c, d;
        const std::string before = spans(closed, nullptr, 3, a), after = spans(closed, &graph, 3, b), one = spans(closed, &graph, 1, c);
        const std::string some = spans(half, &graph, 3, d), behind = std::to_string(std::max<size_t>(at, 10033));
        size_t f1 = 0, t1 = 0, f2 = 0, t2 = 0;
        check(std::sscanf(before.c_str(), "%zu-%zu %zu-%zu", &f1, &t1, &f2, &t2) == 4 && t1 == f2 && t1 > 10000 && t1 < 10033 && a.fillBases == 0, "without the graph the letters of the filling stay at both ends (" + before + ")");
        check(after == "0-10000 10033-" + end + " " && b.fillBases == 33 && b.fillEnds == 2, "with it they go, and nothing else (" + after + ")");
        check(one == after, "one thread and three agree");
        check(at > 10010 && some == "0-10010 " + behind + "-" + end + " ", "letters that a molecule of its own shows stay (" + some + "cut at " + std::to_string(at) + ")");
        // The letters stand in the graph: a cut takes nothing.
        const std::string held = left.substr(9000) + fill + right.substr(0, 1000);
        graph.push_back(&held);
        Stats e;
        check(spans(closed, &graph, 3, e) == before && e.fillBases == 0, "letters that a segment holds stay");
    }

    std::printf("== a deep library\n");
    {   // Ends of right records, with hundreds of mates beyond them: nothing is wrong 15 letters before the end.
        const std::string d1 = dir + "/deep_1.fq", d2 = dir + "/deep_2.fq", deep = randomSeq(40000);
        {
            Files f;
            f.a.open(d1);
            f.b.open(d2);
            draws::exponential_distribution<double> longer(1.0 / 110);      // short fragments of all lengths, as in many libraries
            for (int i = 0; i < 40000; ++i) {
                const size_t n = 100 + std::min<size_t>(600, static_cast<size_t>(longer(rng))), p = rng() % (deep.size() - n);
                pair(f, deep.substr(p, 100), rc(deep.substr(p + n - 100, 100)), 0.002);
            }
        }
        std::vector<std::string> pieces;
        for (size_t p = 0; p < deep.size(); p += 5000) pieces.push_back(deep.substr(p, 5000));
        Stats d;
        const Result r = run(pieces, {{d1, d2}}, 3, 500, d);
        size_t kept = 0;
        for (size_t i = 0; i < pieces.size(); ++i) kept += lengthOf(r, i);
        check(d.idle.empty() && r.places.empty(), "no place is cut (" + std::to_string(r.places.size()) + ")");
        check(kept + 100 > deep.size(), "and the ends stay (" + std::to_string(deep.size() - kept) + " letters gone)");
    }

    std::printf("== nothing to read\n");
    Stats w;
    check(run(good, none, 1, 500, w).keep.size() == 2 && !w.idle.empty(), "unreadable input changes nothing");
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
    std::printf("%s\n", failures ? "FAILED" : "all passed");
    return failures ? 1 : 0;
}
