// MOSAIC (TESSERACT_MOSAIC, src/mosaic.{h,cpp}): contigs that run from one place of the genome into another.
//
// A sample is made of a long ordinary stretch, from which the step learns, and of places A W X and Y W R that share W.
// 1. A contig A W R is found, and opened inside W without losing a letter.
// 2. The right contigs, a thin place without another text, and three copies of which one is A W R stay whole.
// 3. A contig with one letter of the other copy gets its own back.
// 4. W wider than the molecules: silent, unless guesses are asked for.
// 5. A small plasmid that is there hundreds of times: every letter is wrong on some molecule; the question ends, and the plasmid stays whole.
// 6. TESSERACT_MOSAIC_RIM: the longest contig of a sample has 9900 letters. Long enough to learn how long pairs are, too short to count at the same
//    distance from the ends how many of them tie strangers.
// 8. TESSERACT_RING_TIED: in thin copies a contig gets its own letters back. The places without a tie that are named are those of its new text.
// 7. TESSERACT_MOSAIC_MIRROR: pairs longer than two reads and W. The contig and its other strand are told the same.
#include "rule_count.h"
#include "mosaic.h"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <random>

#include "steady_random.h"
#include "test_env.h"

using ts::mosaic::Answer;
using ts::mosaic::Place;
using std::string;
using std::vector;

namespace {

int failed = 0;
void check(bool good, const string& what) { std::printf("  %s  %s\n", good ? "ok  " : "FAIL", what.c_str()); failed += !good; }

string back(const string& s) {
    string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return r;
}

struct Sample {
    std::mt19937 g;
    vector<ts::oneplace::Pair> pairs;
    explicit Sample(unsigned seed) : g(seed) {}
    string random(int n) { string s; for (int i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; }
    double mean = 380, spread = 50;
    void read(const string& text, double depth) {           // 150 letters from both ends of 380 +- 50, or of `mean` +- `spread`
        ts::steady::Normal wide;                            // the same reads with every C++ library
        const int m = static_cast<int>(depth * static_cast<double>(text.size()) / 300);
        for (int i = 0; i < m; ++i) {
            const int n = std::max(160, static_cast<int>(mean + spread * wide(g)));
            string f = text.substr(g() % (text.size() - n), n);
            if (g() & 1) f = back(f);
            ts::oneplace::Pair p;
            p.seq[0] = f.substr(0, 150);
            p.seq[1] = back(f).substr(0, 150);
            for (int t = 0; t < 2; ++t) {
                p.qual[t] = string(150, 'F');
                for (int k = 0; k < 150; ++k) if (g() % 1000 == 0) { p.seq[t][k] = p.seq[t][k] == 'A' ? 'C' : 'A'; p.qual[t][k] = '-'; }
            }
            pairs.push_back(p);
        }
    }
    std::function<ts::oneplace::PairSource()> open() const {
        return [this] {
            auto at = std::make_shared<size_t>(0);
            return ts::oneplace::PairSource([this, at](ts::oneplace::Pair& p) { if (*at >= pairs.size()) return false; p = pairs[(*at)++]; return true; });
        };
    }
    vector<Place> shown(const vector<string>& contigs, bool guesses = false) const { return ts::mosaic::shown(ts::mosaic::ask(contigs, open(), 2, guesses).places); }
};

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    int found = 0, inside = 0, whole = 0, right = 0, thin = 0, third = 0, letters = 0, silent = 0, guessed = 0;
    const int rounds = 6;
    for (int seed = 0; seed < rounds; ++seed) {
        Sample s(100 + seed);
        const string plain = s.random(120000), A = s.random(3000), X = s.random(3000), Y = s.random(3000), R = s.random(3000), W = s.random(160);
        s.read(plain, 10);
        const vector<ts::oneplace::Pair> usual = s.pairs;
        s.read(A + W + X, 10);
        s.read(Y + W + R, 10);
        const string wrong = A + W + R;
        const vector<Place> m = s.shown({plain, wrong, X, Y});
        if (m.size() == 1 && m[0].contig == 1) {
            ++found;
            const int at = ts::mosaic::cutAt(m[0], static_cast<int>(wrong.size()), 100);
            inside += at >= 3000 - 3 && at <= 3160 + 3;
            whole += wrong.substr(0, at) + wrong.substr(at) == wrong;
        }
        right += s.shown({plain, A + W + X, Y + W + R}).empty();
        s.read(A + W + R, 10);
        third += s.shown({plain, wrong, X, Y}).empty();

        s.pairs = usual;                                    // hardly a molecule in the middle, and no other text
        s.read(A + W, 10);
        s.read(W + R, 10);
        thin += s.shown({plain, wrong}).empty();

        s.pairs = usual;                                    // copies of 3000 that differ in every 120th letter
        string copy = A;
        for (int i = 60; i < 3000; i += 120) copy[i] = copy[i] == 'A' ? 'C' : 'A';
        s.read(X + A + Y, 10);
        s.read(R + copy + W + s.random(2000), 10);
        string mixed = X + A + Y;
        mixed[3000 + 1500] = copy[1500];
        const Answer a = ts::mosaic::ask({plain, mixed}, s.open(), 2);
        const vector<Place> two = ts::mosaic::shown(a.places);
        if (two.size() == 2) letters += ts::mosaic::rewrite(mixed, two[0], two[1], a.bonds) == 1 && mixed == X + A + Y;

        s.pairs = usual;                                    // W of 2000
        const string wide = s.random(2000);
        s.read(A + wide + X, 10);
        s.read(Y + wide + R, 10);
        silent += s.shown({plain, A + wide + R, X, Y}).empty();
        guessed += s.shown({plain, A + wide + R, X, Y}, true).size() == 1;
    }
    auto line = [&](int n, const char* what) { check(n == rounds, string(what) + " (" + std::to_string(n) + " of " + std::to_string(rounds) + ")"); };
    line(found, "A W R is found, and nothing else");
    line(inside, "it is opened inside W");
    line(whole, "without losing a letter");
    line(right, "the right contigs stay whole");
    line(third, "three copies, one of them A W R: whole");
    line(thin, "a thin place without another text: whole");
    line(letters, "one letter of the other copy is given back");
    line(silent, "W wider than the molecules: silent");
    check(guessed >= rounds - 1, "and a guess when guesses are asked for (" + std::to_string(guessed) + " of " + std::to_string(rounds) + ", one may miss)");
    Sample deep(7);
    const string plain = deep.random(120000), ring = deep.random(5000);
    deep.read(plain, 10);
    deep.read(ring, 4000);
    const Answer ask = ts::mosaic::ask({plain, ring}, deep.open(), 2);
    check(ask.idle.empty() && ts::mosaic::shown(ask.places).empty() && ask.places.size() < 100, "a plasmid at 4000-fold: whole, and " + std::to_string(ask.places.size()) + " places asked");
    {
        Sample s(700);
        vector<string> contigs;
        for (int i = 0; i < 12; ++i) { contigs.push_back(s.random(9900)); s.read(contigs.back(), 40); }
        const string A = s.random(3000), X = s.random(3000), Y = s.random(3000), R = s.random(3000), W = s.random(160);
        s.read(A + W + X, 12);
        s.read(Y + W + R, 12);
        contigs.push_back(A + W + R);
        const Answer before = ts::mosaic::ask(contigs, s.open(), 2);
        check(before.lib.strange == 0.5 && ts::mosaic::shown(before.places).empty(), "no contig above 10 kb: one pair in two counts as a stranger, and the wrong contig stays");
        ::setenv("TESSERACT_MOSAIC_RIM", "1", 1);
        const Answer now = ts::mosaic::ask(contigs, s.open(), 2);
        const vector<Place> m = ts::mosaic::shown(now.places);
        check(now.lib.strange < 0.01 && m.size() == 1 && m[0].contig == 12, "TESSERACT_MOSAIC_RIM: strangers are counted nearer to the ends, and only the wrong contig is found");
        ::unsetenv("TESSERACT_MOSAIC_RIM");
        check(ts::fired::count(ts::fired::MosaicRim) == 1, "and the log says so, once");
        Sample t(41);
        const string whole = t.random(100000);
        t.read(whole, 30);
        const double plain = ts::mosaic::ask({whole}, t.open(), 2).lib.strange;
        ::setenv("TESSERACT_MOSAIC_RIM", "1", 1);
        check(ts::mosaic::ask({whole}, t.open(), 2).lib.strange == plain && plain < 0.01 && ts::fired::count(ts::fired::MosaicRim) == 1, "where contigs are long nothing changes");
        ::unsetenv("TESSERACT_MOSAIC_RIM");
    }
    {
        int cut[2][2] = {{0, 0}, {0, 0}};                   // without and with the switch: contig opened, its other strand opened
        double apart[2] = {0, 0};
        for (const int on : {0, 1}) {
            ::setenv("TESSERACT_MOSAIC_MIRROR", on ? "1" : "0", 1);
            Sample s(505);
            s.mean = 800;
            s.spread = 100;
            const string plain = s.random(100000), A = s.random(3000), Y = s.random(3000), R = s.random(3000), W = s.random(300);
            string X = R;                                   // the arms behind W are copies that differ in every 60th letter
            for (int i = 30; i < 3000; i += 60) X[i] = X[i] == 'A' ? 'C' : 'A';
            s.read(plain, 10);
            s.read(A + W + X, 3);
            s.read(Y + W + R, 3);
            double most[2] = {-999, -999};
            for (const int turned : {0, 1}) {
                const Answer a = ts::mosaic::ask({plain, turned ? back(A + W + R) : A + W + R}, s.open(), 2);
                for (const Place& k : a.places) if (k.contig == 1) most[turned] = std::max(most[turned], k.odds);
                cut[on][turned] = !ts::mosaic::shown(a.places).empty();
            }
            apart[on] = std::fabs(most[0] - most[1]);
        }
        ::unsetenv("TESSERACT_MOSAIC_MIRROR");
        check(ts::fired::count(ts::fired::MosaicMirror) > 0, "TESSERACT_MOSAIC_MIRROR: the log counts the cuts whose answer it turned");
        check(cut[0][0] != cut[0][1], "without the switch the contig stays or is opened, by the strand it is written in");
        check(cut[1][0] && cut[1][1] && apart[1] < 1, "TESSERACT_MOSAIC_MIRROR: opened on both, with the same odds (" + std::to_string(apart[1]) + " bits apart, " + std::to_string(apart[0]) + " without it)");
    }
    {
        const string at = (std::filesystem::temp_directory_path() / ("mosaic_" + std::to_string(std::random_device{}()))).string();
        const vector<ts::certainty::Library> lib(1, {at + "_1.fq", at + "_2.fq", false});
        int rewritten = 0, same = 0;
        for (int seed = 0; seed < 40; ++seed) {
            Sample s(100 + seed);
            const int every = 60 + 20 * (seed % 6), span = 1 + seed % 4;
            const string plain = s.random(60000), A = s.random(3000), X = s.random(3000), Y = s.random(3000), R = s.random(3000);
            s.read(plain, 10);
            string copy = A, mixed = X + A + Y;
            for (int i = 60; i < 3000; i += every) copy[i] = copy[i] == 'A' ? 'C' : 'A';
            const double deep = 2.5 + 0.5 * (seed % 10);
            s.read(mixed, deep);
            s.read(R + copy + s.random(2000), deep);
            for (int i = 0, p = 60 + every * (1300 / every); i < span; ++i, p += every) mixed[3000 + p] = copy[p];
            for (int t = 0; t < 2; ++t) {
                std::FILE* f = std::fopen((t ? lib[0].r2 : lib[0].r1).c_str(), "w");
                for (const auto& p : s.pairs) std::fprintf(f, "@r\n%s\n+\n%s\n", p.seq[t].c_str(), p.qual[t].c_str());
                std::fclose(f);
            }
            vector<string> text = {plain, mixed};
            const ts::mosaic::Done d = ts::mosaic::run(text, 100, lib, 2, 1);
            if (!d.rewritten || d.opened) continue;
            ++rewritten;
            const auto places = [](const vector<Place>& of) { vector<std::pair<int, int>> v; for (const Place& k : of) v.push_back({k.contig, k.p}); std::sort(v.begin(), v.end()); return v; };
            const vector<std::pair<int, int>> named = places(d.untied);
            same += named == places(ts::mosaic::run(text, 100, lib, 2, 2).untied);
        }
        std::filesystem::remove(lib[0].r1);
        std::filesystem::remove(lib[0].r2);
        check(rewritten > 10 && same == rewritten, "loose places are those of the text as it is written (" + std::to_string(same) + " of " + std::to_string(rewritten) + ")");
    }
    const Answer none = ts::mosaic::ask({string(500, 'A')}, Sample(1).open(), 1);
    check(!none.idle.empty() && none.places.empty(), "nothing to learn from: idle");
    return failed != 0;
}
