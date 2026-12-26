// TESSERACT_BASE_CERTAINTY: src/base_certainty.{h,cpp}.
//  1. judge() against an enumeration written another way; order, mates and duplicates.
//  2. decide(): N, list, leave; one good read is enough, thin or faint evidence is only listed, two real bases stay.
//  3. learnShare() and learnStrands() against drawn truth; without data they give the prior.
//  4. locate() and applyMask(): cut, trimmed, turned and rotated texts; three uncertain bases do not cut a contig;
//     a repeat copy in another piece, lower case, the ends of a sequence.
//  5. run() on simulated genomes at 0.3x to 100x: planted wrong bases, a strand that fails with weak calls,
//     repeats, gaps; threads, audit mode, unreadable input.
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "steady_draws.h"
#include "base_certainty.h"
#include "emit_post.h"
#include "test_env.h"

using namespace ts;
using namespace ts::certainty;

static int checks = 0, failures = 0;
static void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}

static Observation call(uint32_t f, int b, int q, int s) {
    Observation o;
    o.fragment = f; o.base = static_cast<uint8_t>(b); o.quality = static_cast<uint8_t>(q); o.strand = static_cast<uint8_t>(s);
    return o;
}

// P(calls | true base t), summed state by state, molecule by molecule.
static double enumerate(const std::vector<Observation>& calls, const Calibration& c, int t) {
    const double level[3] = {0.25, 0.5, 0.8}, own[4] = {0.05, 0.2, 0.5, 0.8};
    std::set<uint32_t> names;
    bool weak[2] = {false, false};
    for (const auto& o : calls) { names.insert(o.fragment); if (c.weak(o.quality)) weak[o.strand] = true; }
    auto molecule = [&](uint32_t f, int m, int kind, int d, int x, double l) {   // calls of f given its base m
        double p = 1;
        for (const auto& o : calls) if (o.fragment == f) {
            const double e = std::min(0.75, c.error[o.quality]), normal = o.base == m ? 1 - e : e / 3;
            const bool hit = kind > 0 && o.strand == d && (kind == 2 || c.weak(o.quality));
            p *= hit ? l * (o.base == x ? 1 : 0) + (1 - l) * normal : normal;
        }
        return p;
    };
    auto fragment = [&](uint32_t f, int truth, int kind, int d, int x, double l) {
        double p = 0;
        for (int m = 0; m < 4; ++m) p += (m == truth ? 1 - c.molecule : c.molecule / 3) * molecule(f, m, kind, d, x, l);
        return p;
    };
    auto all = [&](int kind, int d, int x, double l) { double p = 1; for (uint32_t f : names) p *= fragment(f, t, kind, d, x, l); return p; };
    double sum = 0, rest = 1 - c.second;
    for (int d = 0; d < 2; ++d) {
        const double w = weak[d] ? c.weakSite : 0;
        rest -= w + c.strandSite;
        for (int x = 0; x < 4; ++x) for (int l = 0; l < 3; ++l) if (x != t)
            sum += w / 3 * c.level[static_cast<size_t>(l)] * all(1, d, x, level[l]) + c.strandSite / 9 * all(2, d, x, level[l]);
    }
    for (int y = 0; y < 4; ++y) for (int l = 0; l < 4; ++l) if (y != t) {
        double p = 1;
        for (uint32_t f : names) p *= own[l] * fragment(f, t, 0, 0, 0, 0) + (1 - own[l]) * fragment(f, y, 0, 0, 0, 0);
        sum += c.second / 12 * p;
    }
    return sum + rest * all(0, 0, 0, 0);
}

static void testJudge() {
    std::mt19937 g(1);
    for (int round = 0; round < 300; ++round) {
        Calibration c;
        c.molecule = 1e-3; c.strandSite = 1e-3; c.weakSite = 0.05; c.second = 1e-3;
        c.level = {{0.2, 0.5, 0.3}};
        std::vector<Observation> calls;
        const int n = 1 + static_cast<int>(g() % 7);
        const int q[4] = {12, 20, 30, 37};
        for (int i = 0; i < n; ++i) calls.push_back(call(g() % 5, g() % 3 ? 2 : static_cast<int>(g() % 4), q[g() % 4], g() & 1));
        const Evidence e = judge(calls, c);
        double sum = 0, truth = 0, p[4];
        for (int t = 0; t < 4; ++t) { p[t] = enumerate(calls, c, t); truth += p[t]; sum += e.of(static_cast<size_t>(t)); }
        bool same = true;
        for (int t = 0; t < 4; ++t) same &= std::abs(e.of(static_cast<size_t>(t)) / sum - p[t] / truth) < 1e-9;
        expect(same, "judge = enumeration, round " + std::to_string(round));
        draws::shuffle(calls.begin(), calls.end(), g);
        const Evidence f = judge(calls, c);
        expect(std::abs(oddsAgainst(e, 2) / oddsAgainst(f, 2) - 1) < 1e-9, "order of the calls");
    }
    Calibration c;
    c.molecule = 1e-3;
    const double mates = oddsAgainst(judge({call(1, 0, 37, 0), call(1, 0, 37, 1)}, c), 2);
    const double two = oddsAgainst(judge({call(1, 0, 37, 0), call(2, 0, 37, 1)}, c), 2);
    std::printf("  odds of two calls against the text: mates %.3g, two molecules %.3g\n", mates, two);
    expect(mates < 4000 && two > 10 * mates, "two mates are one molecule");
    expect(judge({call(1, 0, 37, 0), call(1, 0, 37, 1)}, c).fragments == 1, "one molecule counted");
    expect(judge({}, c).fragments == 0 && oddsAgainst(judge({}, c), 1) == 1.0, "no calls, no evidence");
    std::vector<Observation> many;
    for (uint32_t i = 0; i < 3000; ++i) many.push_back(call(i, i % 2 ? 1 : 3, 37, i / 2 % 2));
    expect(std::isfinite(oddsAgainst(judge(many, c), 1)) && bothReal(judge(many, c)), "3000 calls stay finite");
}

static void testDecide() {
    const Calibration c;
    auto action = [&](const std::vector<Observation>& calls, int written, double share) { return decide(judge(calls, c), written, share).action; };
    expect(action({call(1, 1, 37, 0)}, 1, 0.08) == Action::Keep, "one good read supports a base");
    expect(action({call(1, 1, 14, 0)}, 1, 0.08) == Action::Keep, "one weak read that agrees: as today");
    const std::vector<Observation> against = {call(1, 0, 37, 0), call(2, 0, 37, 1), call(3, 0, 37, 0), call(4, 0, 37, 1)};
    const Decision d = decide(judge(against, c), 1, 0.05);
    expect(d.action == Action::Mask && d.best == 0 && d.wrong > 0.99, "four good reads of both strands against the text: N, the table names the other base");
    expect(action({call(1, 0, 14, 0), call(2, 0, 14, 0), call(3, 0, 14, 0)}, 1, 0.05) == Action::Mask, "three weak reads of one strand against: N");
    expect(action({call(1, 0, 37, 0), call(2, 1, 37, 1)}, 1, 0.05) == Action::Doubt, "one good read each way: listed, not N");
    expect(action({call(1, 0, 37, 0)}, 1, 0.5) == Action::Doubt && action({call(1, 0, 37, 0), call(1, 0, 37, 1), call(2, 0, 37, 1)}, 1, 0.5) == Action::Doubt, "two molecules are too few for an N");
    // Two mates that disagree are one molecule, and the answer is the same on the other strand.
    for (int flip = 0; flip < 2; ++flip) {
        auto at = [&](int base) { return flip ? 3 - base : base; };
        const Decision tie = decide(judge({call(1, at(0), 37, 0), call(1, at(0), 37, 1), call(2, at(0), 37, 0), call(2, at(2), 37, 1)}, c), at(2), 0.5);
        expect(tie.action == Action::Doubt, "a molecule and a tie: no N");
        const Decision three = decide(judge({call(1, at(0), 37, 0), call(2, at(0), 37, 1), call(3, at(0), 37, 0), call(3, at(2), 37, 1)}, c), at(2), 0.5);
        expect(three.action == Action::Mask && three.best == at(0), "two molecules and a tie: N on either strand");
    }
    const Evidence faint = judge({call(1, 0, 37, 0), call(2, 1, 37, 1), call(3, 0, 14, 0)}, c);
    double low = 0.9;
    expect(decide(faint, 1, low).action == Action::Mask, "two against one, most such columns wrong: N");
    while (decide(faint, 1, low).wrong >= kMaskFrom) low /= 1.1;
    expect(decide(faint, 1, low).action == Action::Doubt && decide(faint, 1, low * 1.2).action == Action::Mask, "the probability where N begins");
    // The failure measured: weak calls of one strand outvote good ones of the other.
    std::vector<Observation> pack = {call(1, 0, 38, 1), call(2, 0, 38, 1), call(3, 0, 38, 1)};
    for (uint32_t i = 4; i < 9; ++i) pack.push_back(call(i, 1, 14, 0));
    expect(action(pack, 1, 0.05) == Action::Mask && action(pack, 1, 0.5) == Action::Mask, "a pack of weak calls does not hold the text: N");
    Calibration alone = c;
    alone.weakSite = 0;
    expect(oddsAgainst(judge(pack, c), 1) > 10 * oddsAgainst(judge(pack, alone), 1), "... because they fail together");
    expect(action(pack, 0, 0.05) == Action::Keep, "the good calls hold their base");
    std::vector<Observation> copies;
    for (uint32_t i = 0; i < 40; ++i) copies.push_back(call(i, i % 2 ? 1 : 0, 37, i / 2 % 2));
    expect(action(copies, 1, 0.5) == Action::Mixed && action(copies, 0, 0.5) == Action::Mixed, "two real bases: not ours to decide");
    copies.clear();
    for (uint32_t i = 0; i < 60; ++i) copies.push_back(call(i, i % 20 ? 0 : 1, 37, i / 2 % 2));
    expect(action(copies, 1, 0.5) == Action::Mixed, "a copy with one molecule in twenty is real too");
    for (int w = 0; w < 4; ++w) expect(decide(Evidence(), w, 0.005).action == Action::Keep, "nothing known, small share: keep");
    expect(decide(judge(against, c), -1, 0.05).action == Action::Keep, "a gap is not judged");
}

static void testLearning() {
    std::mt19937 g(2);
    draws::normal_distribution<double> noise(0, 1);
    for (const double share : {0.02, 0.1, 0.4}) {
        // log odds of two normal groups 2m apart, unit m: log ratio = 2 m z
        std::vector<double> odds;
        double wrong = 0, expected = 0, sure = 0, sureWrong = 0;
        std::vector<char> truth;
        for (int i = 0; i < 6000; ++i) {
            const bool w = draws::uniform_real_distribution<double>(0, 1)(g) < share;
            truth.push_back(w);
            wrong += w;
            odds.push_back(std::exp(2 * 1.5 * (noise(g) + (w ? 1.5 : -1.5))));
        }
        const double s = learnShare(odds);
        for (size_t i = 0; i < odds.size(); ++i) {
            const double p = s * odds[i] / (1 - s + s * odds[i]);
            expected += p;
            if (p > 0.9) { sure += p; sureWrong += truth[i]; }
        }
        expect(std::abs(s / share - 1) < 0.25, "share of wrong bases learned, " + std::to_string(share));
        expect(std::abs(expected - wrong) < 0.15 * wrong + 10 && std::abs(sure - sureWrong) < 0.15 * sure + 8, "probabilities are honest");
    }
    expect(std::abs(learnShare({}) - 1.0 / 101) < 1e-12, "no contested column: break-even share");
    expect(learnShare(std::vector<double>(500, 0.02)) < 0.001, "nothing speaks against the text: small share");

    for (const double rate : {0.0, 0.03}) {
        std::vector<KnownStrand> known;
        draws::uniform_real_distribution<double> u(0, 1);
        Calibration c;
        for (int i = 0; i < 40000; ++i) {
            KnownStrand k;
            k.truth = static_cast<uint8_t>(g() % 4);
            k.good = 8;
            const bool event = u(g) < rate;
            for (int j = 0; j < 5; ++j) {
                const int q = g() % 2 ? 15 : 37;
                int b = u(g) < c.error[static_cast<size_t>(q)] ? static_cast<int>((k.truth + 1 + g() % 3) % 4) : k.truth;
                if (event && q == 15 && u(g) < 0.8) b = (k.truth + 1) % 4;
                k.calls.push_back(call(static_cast<uint32_t>(j), b, q, 0));
            }
            known.push_back(k);
        }
        learnStrands(known, c);
        expect(rate > 0 ? std::abs(c.weakSite / rate - 1) < 0.3 : c.weakSite < 2e-3, "strand failures learned, rate " + std::to_string(rate) + " got " + std::to_string(c.weakSite));
        expect(c.strandSite < 5e-5, "good calls did not fail");
        if (rate > 0) expect(c.level[2] > 0.5, "strength learned");
    }
    Calibration c;
    learnStrands({}, c);
    expect(c.weakSite == Calibration().weakSite && c.strandSite == Calibration().strandSite, "no known strand: priors");
    expect(shrink(0, 0, 0.2, 5) == 0.2 && std::abs(shrink(10, 95, 0.2, 5) - 0.11) < 1e-12, "shrink");
}

static std::string randomSequence(std::mt19937& g, size_t n) { std::string s; while (s.size() < n) s += "ACGT"[g() % 4]; return s; }
static std::string turn(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}
static char other(char c) { return c == 'A' ? 'G' : c == 'C' ? 'T' : c == 'G' ? 'C' : 'A'; }

static void testMask() {
    std::mt19937 g(3);
    const std::string left = randomSequence(g, 700), right = randomSequence(g, 500);
    const std::vector<std::string> records = {left + std::string(40, 'N') + right};
    std::vector<Site> sites;
    for (size_t p : {size_t(5), size_t(300), size_t(301), size_t(800)}) {
        Site s; s.position = p; s.action = Action::Mask; s.written = records[0][p]; s.best = 'A'; s.wrong = 0.3;
        sites.push_back(s);
    }
    Site doubt; doubt.position = 1000; doubt.action = Action::Doubt; doubt.written = records[0][1000]; doubt.best = 'A'; sites.push_back(doubt);
    Site unseen; unseen.position = 1010; unseen.action = Action::Unseen; unseen.written = records[0][1010]; sites.push_back(unseen);
    Site mixed; mixed.position = 1100; mixed.action = Action::Mixed; sites.push_back(mixed);
    std::vector<EmitPiece> pieces = splitAtGaps(records, {""}, {1.0});
    expect(pieces.size() == 2, "the gap still cuts, the uncertain bases do not");
    std::vector<std::string> rows;
    std::string a = pieces[0].seq, b = pieces[1].seq;
    expect(applyMask(a, "a", records, sites, 0, pieces[0].objBegin, &rows) == 3 && applyMask(b, "b", records, sites, 0, pieces[1].objBegin, &rows) == 1, "N in their own pieces");
    std::string want = left;
    for (size_t p : {5, 300, 301}) want[p] = 'N';
    expect(a == want && a.size() == left.size(), "three N, same length, nothing else touched");
    expect(b[800 - 740] == 'N' && std::count(b.begin(), b.end(), 'N') == 1, "coordinate behind the gap");
    expect(rows.size() == 6 && rows[4].find("\tdoubtful\t") != std::string::npos && rows[4].substr(0, 6) == "b\t260\t" && rows[5].substr(0, 13) == "b\t270\tunseen\t", "table rows: " + (rows.size() > 4 ? rows[4] : ""));
    std::string cut = left.substr(100);
    expect(applyMask(cut, "c", records, sites, 0, 100, nullptr) == 2 && cut[200] == 'N' && cut[201] == 'N', "trimmed at the front");
    std::string turned = turn(left);
    expect(applyMask(turned, "d", records, sites, 0, 0, nullptr) == 3 && turned[699 - 300] == 'N' && turned[699 - 301] == 'N', "turned");
    std::string rotated = left.substr(350) + left.substr(0, 350);
    expect(applyMask(rotated, "e", records, sites, 0, 0, nullptr) == 3 && rotated[650] == 'N' && rotated[355] == 'N', "rotated");
    std::string twice = left + left;
    expect(locate(twice, records[0], 300, 5000) == std::string::npos, "two places: none");
    std::string foreign = randomSequence(g, 700);
    expect(applyMask(foreign, "f", records, sites, 0, 0, nullptr) == 0 && foreign.find('N') == std::string::npos, "a text without the base stays");
    // A repeat in both pieces, the site in the second one: the first keeps its base, whichever way the pieces are cut.
    const std::string copy = randomSequence(g, 200), a1 = randomSequence(g, 500) + copy + randomSequence(g, 500), b1 = randomSequence(g, 400) + copy + randomSequence(g, 300);
    const std::vector<std::string> two = {a1 + std::string(50, 'N') + b1};
    Site s; s.position = a1.size() + 50 + 500; s.action = Action::Mask; s.written = two[0][s.position]; s.best = 'A'; s.wrong = 0.3;
    std::string pa = a1, pb = b1, turnedA = turn(a1), turnedB = turn(b1);
    rows.clear();
    expect(applyMask(pa, "a", two, {s}, 0, 0, &rows) == 0 && pa == a1 && applyMask(pb, "b", two, {s}, 0, a1.size() + 50, &rows) == 1 && pb[500] == 'N' && rows.size() == 1, "the copy in the other piece is not this base");
    expect(applyMask(turnedA, "a", two, {s}, 0, 0, nullptr) == 0 && applyMask(turnedB, "b", two, {s}, 0, a1.size() + 50, nullptr) == 0, "turned pieces: a word the record holds twice finds nothing");
    // Weak bases are written in lower case before the N.
    std::string lower = left;
    for (size_t p = 280; p < 295; ++p) lower[p] = static_cast<char>(lower[p] - 'A' + 'a');
    lower[300] = static_cast<char>(lower[300] - 'A' + 'a');
    rows.clear();
    want = lower;
    for (size_t p : {5, 300, 301}) want[p] = 'N';
    expect(applyMask(lower, "l", records, sites, 0, 0, &rows) == 3 && lower == want && rows.size() == 3, "lower case near an uncertain base changes nothing");
    // A piece never begins or ends with N; the table keeps the base.
    std::string end = left.substr(300, 200), tail = left.substr(100, 202);
    rows.clear();
    expect(applyMask(end, "x", records, sites, 0, 300, &rows) == 1 && end[0] == left[300] && end[1] == 'N' && rows.size() == 2 && rows[0].find("doubtful") != std::string::npos, "no N at the first base");
    expect(applyMask(tail, "y", records, sites, 0, 100, nullptr) == 1 && tail[200] == 'N' && tail[201] == left[301], "no N at the last base");
    std::string whole = records[0];
    expect(applyMask(whole, "s", records, sites, 0, 0, nullptr) == 4 && whole.size() == records[0].size(), "scaffold: same coordinates");
}

// ---- simulated libraries ------------------------------------------------------------------------
struct Molecule { std::string seq; double depth; };
struct Weak { size_t molecule, position; int strand; char shown; };   // where one strand fails

static void simulate(std::mt19937& g, const std::vector<Molecule>& molecules, const std::vector<Weak>& weak, const std::string& f1, const std::string& f2) {
    gzFile a = gzopen(f1.c_str(), "wb1"), b = gzopen(f2.c_str(), "wb1");
    draws::uniform_real_distribution<double> u(0, 1);
    draws::normal_distribution<double> size(400, 50);
    int id = 0;
    for (size_t m = 0; m < molecules.size(); ++m) {
        const std::string& s = molecules[m].seq;
        const size_t pairs = static_cast<size_t>(molecules[m].depth * static_cast<double>(s.size()) / 300 + u(g));
        for (size_t i = 0; i < pairs; ++i) {
            const size_t len = static_cast<size_t>(std::max(160.0, size(g)));
            if (len >= s.size()) continue;
            const size_t at = g() % (s.size() - len);
            const bool flip = g() & 1;
            for (int mate = 0; mate < 2; ++mate) {
                const bool reverse = (mate == 1) != flip;
                const size_t from = reverse ? at + len - 150 : at;
                std::string seq = s.substr(from, 150), qual(150, 'F');   // Q37
                for (size_t j = 0; j < 150; ++j) {
                    if (u(g) < 0.06) qual[j] = '/';                      // Q14
                    for (const Weak& w : weak) if (w.molecule == m && w.position == from + j && w.strand == reverse && u(g) < 0.9) { qual[j] = '/'; seq[j] = w.shown; }
                    if (u(g) < (qual[j] == 'F' ? 2e-4 : 0.04)) seq[j] = other(seq[j]);
                }
                if (reverse) { seq = turn(seq); std::reverse(qual.begin(), qual.end()); }
                gzprintf(mate ? b : a, "@r%d/%d\n%s\n+\n%s\n", id, mate + 1, seq.c_str(), qual.c_str());
            }
            ++id;
        }
    }
    gzclose(a);
    gzclose(b);
}

// A copy that the text does not hold: its reads must not put N on the copy that is there, however many they are.
// Differences every 25 bases, and isolated ones where every read contradicts only once.
static void testForeign(const std::string& f1, const std::string& f2) {
    std::mt19937 g(5);
    struct Case { double own, deep; size_t apart, most; };
    const std::vector<Case> cases = {{10, 10, 25, 5}, {10, 40, 25, 5}, {10, 100, 25, 5}, {1.5, 41, 25, 1}, {10, 100, 300, 1}, {5, 100, 300, 1}, {3, 30, 300, 1}, {2, 60, 300, 1}};
    for (const Case& k : cases) {
        const std::string genome = randomSequence(g, 90000);
        std::string foreign = randomSequence(g, 1000) + genome.substr(20000, 15000) + randomSequence(g, 1000);
        std::set<size_t> differ;
        for (size_t p = 1010; p < 16000; p += k.apart) { foreign[p] = other(foreign[p]); differ.insert(p + 19000); }
        simulate(g, {{genome, k.own}, {foreign, k.deep}}, {}, f1, f2);
        const std::vector<std::string> records = {genome};
        std::vector<Site> sites;
        const Stats st = run(records, {{f1, f2, false}}, 3, 1, sites);
        size_t hit = 0;
        for (const Site& s : sites) hit += s.action == Action::Mask && differ.count(s.position) > 0;
        std::printf("  foreign copy at %gx over %gx, %zu apart: N %zu, %zu of them on %zu differences, mixed %zu (%zu by depth)\n", k.deep, k.own, k.apart, st.masked, hit, differ.size(), st.mixed, st.foreign);
        expect(hit <= k.most, "a copy missing from the text puts no N on the one that is there, " + std::to_string(hit));
    }
}

// Copies of one molecule: single reads that begin and end alike are one, so their common error is no evidence.
static void testDuplicates(const std::string& f1, const std::string& f2) {
    std::mt19937 g(6);
    const std::string genome = randomSequence(g, 40000);
    simulate(g, {{genome, 20}}, {}, f1, f2);
    gzFile a = gzopen(f1.c_str(), "ab1");
    std::string island = randomSequence(g, 160), wrong = island;   // a stretch that only the copies cover
    wrong[80] = other(wrong[80]);
    const std::string read = wrong.substr(5, 150), quality(150, 'F');
    for (int i = 0; i < 4; ++i) gzprintf(a, "@d%d\n%s\n+\n%s\n", i, read.c_str(), quality.c_str());
    gzclose(a);
    const std::vector<std::string> records = {genome, island};
    std::vector<certainty::Library> single(1);
    single[0].r1 = f1;
    std::vector<Site> sites;
    run(records, single, 2, 1, sites);
    bool seen = false;
    for (const Site& s : sites) if (s.record == 1 && s.position == 80) { seen = true; expect(s.fragments == 1 && s.action == Action::Doubt, "four copies of a single read are one molecule"); }
    expect(seen, "the copies' base is listed");
    size_t unseen = 0;
    for (const Site& s : sites) unseen += s.record == 1 && s.action == Action::Unseen;
    expect(unseen == 10, "bases without a read are listed, " + std::to_string(unseen));
}

static void testRun() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/base_certainty_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string f1 = dir + "/1.fq.gz", f2 = dir + "/2.fq.gz";
    std::mt19937 g(4);
    size_t left = 0, masked = 0, maskedRight = 0;
    for (const double depth : {0.3, 1.0, 3.0, 10.0, 30.0, 100.0}) {
        std::string genome = randomSequence(g, depth > 50 ? 40000 : 120000), small = randomSequence(g, 6000);
        std::string repeat = randomSequence(g, 1200), second = repeat;
        for (size_t p = 50; p < second.size(); p += 200) second[p] = other(second[p]);
        genome.replace(10000, repeat.size(), repeat);
        genome.replace(25000, second.size(), second);
        std::vector<Weak> weak;
        for (size_t p = 30500; p < 34000; p += 500) weak.push_back({0, p, static_cast<int>(p / 500 % 2), other(other(genome[p]))});
        simulate(g, {{genome, depth}, {small, std::min(100.0, depth * 3)}}, weak, f1, f2);
        std::vector<std::string> truth = {genome.substr(0, 20000), genome.substr(20000), small}, records = truth;
        records[1].replace(3000, 60, std::string(60, 'N'));                // a gap, 60 bases in the genome
        std::set<std::pair<size_t, size_t>> planted;
        for (size_t p = 1500; p < 19000; p += 1750) planted.insert({0, p});
        planted.insert({2, 3000});
        for (const Weak& w : weak) planted.insert({1, w.position - 20000});  // the failing strand wrote the text
        for (const auto& p : planted) records[p.first][p.second] = other(records[p.first][p.second]);
        for (const Weak& w : weak) records[1][w.position - 20000] = w.shown;
        std::vector<Site> sites, again;
        const Stats st = run(records, {{f1, f2, false}}, 3, 1, sites);
        size_t n = 0, falseN = 0, named = 0;
        for (const Site& x : sites) {
            if (x.action != Action::Mask) continue;
            const bool p = planted.count({x.record, x.position}) > 0;
            n += p;
            falseN += !p;
            named += p && x.best == truth[x.record][x.position];
        }
        expect(n + falseN == st.masked, "counts agree");
        if (depth < 3) expect(falseN <= 1, "1x and less: hardly an N on a right base, " + std::to_string(falseN));
        // all but one inside a repeat
        if (depth >= 30) expect(n + 1 >= planted.size() && named + weak.size() + 1 >= n, "deep: every planted base found, " + std::to_string(n) + " of " + std::to_string(planted.size()));
        if (depth >= 30) expect(falseN <= 2, "deep: hardly an N on a right base, " + std::to_string(falseN));
        std::printf("  %5.1fx planted %zu N %zu (right base named %zu) | N on right bases %zu | listed: doubtful %zu unseen %zu | weak_site %.3g contested %zu share %.3g idle %s\n",
                    depth, planted.size(), n, named, falseN, st.doubtful, st.unseen, st.calibration.weakSite, st.contestedColumns, st.contestedWrong, st.idle.c_str());
        masked += n; left += planted.size() - n; maskedRight += falseN;
        if (depth == 10.0) {
            const std::vector<certainty::Library> files(1, {f1, f2, false}), missing(1, {f1, dir + "/none", false});
            run(records, files, 1, 1, again);
            bool same = again.size() == sites.size();
            for (size_t i = 0; same && i < sites.size(); ++i) same = sites[i].position == again[i].position && sites[i].wrong == again[i].wrong && sites[i].action == again[i].action;
            expect(same, "one thread = three threads");
            const Stats au = run(records, files, 3, 2, again);
            expect(again.size() == sites.size() && au.masked == st.masked, "audit judges the same");
            expect(run(records, files, 3, 0, again).judged == 0 && again.empty(), "mode 0 does nothing");
            expect(run(records, missing, 3, 1, again).idle == "reads-not-readable" && again.empty(), "unreadable input: nothing judged");
        }
        // The finished text itself: nothing to mark.
        const Stats cs = run(truth, {{f1, f2, false}}, 3, 1, again);
        if (depth >= 10) expect(cs.masked <= 2, "right text: hardly an N, " + std::to_string(cs.masked));
    }
    std::printf("  all depths: N %zu, left %zu; N on right bases %zu\n", masked, left, maskedRight);
    testDuplicates(f1, f2);
    testForeign(f1, f2);
    std::remove(f1.c_str());
    std::remove(f2.c_str());
    std::remove(dir.c_str());
}

int main() {
    testenv::clearTesseractEnv();
    expect(mode() == 0, "off by default");
    setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
    expect(mode() == 1, "1 = act");
    unsetenv("TESSERACT_BASE_CERTAINTY");
    testJudge();
    testDecide();
    testLearning();
    testMask();
    testRun();
    std::printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
