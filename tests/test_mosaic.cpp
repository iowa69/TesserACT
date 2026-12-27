// MOSAIC (TESSERACT_MOSAIC, src/mosaic.{h,cpp}): contigs that run from one place of the genome into another.
//
// A sample is made of a long ordinary stretch, from which the step learns, and of places A W X and Y W R that share W.
// 1. A contig A W R is found, and opened inside W without losing a letter.
// 2. The right contigs, a thin place without another text, and three copies of which one is A W R stay whole.
// 3. A contig with one letter of the other copy gets its own back.
// 4. W wider than the molecules: silent, unless guesses are asked for.
// 5. A small plasmid that is there hundreds of times: every letter is wrong on some molecule; the question ends, and the plasmid stays whole.
#include "mosaic.h"

#include <cstdio>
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
    void read(const string& text, double depth) {           // 150 letters from both ends of 380 +- 50
        ts::steady::Normal wide;                            // the same reads with every C++ library
        const int m = static_cast<int>(depth * static_cast<double>(text.size()) / 300);
        for (int i = 0; i < m; ++i) {
            const int n = std::max(160, static_cast<int>(380 + 50 * wide(g)));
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
    const Answer none = ts::mosaic::ask({string(500, 'A')}, Sample(1).open(), 1);
    check(!none.idle.empty() && none.places.empty(), "nothing to learn from: idle");
    return failed != 0;
}
