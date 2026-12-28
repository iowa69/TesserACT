// mate_join.h, mate_words.h: two mates that overlap are one molecule read to its full length. The truth is drawn.
#include <unistd.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "counter.h"
#include "mate_join.h"
#include "mate_words.h"
#include "steady_draws.h"
#include "test_env.h"
#include "weak_kmer.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(11);
std::string drawn(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
std::string turned(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}
std::string canon(const std::string& w) { return std::min(w, turned(w)); }
char other(char c) { return "CGTA"[std::string("ACGT").find(c)]; }

struct Read { std::string s, q; };
struct Pair { Read a, b; int length = 0; };     // b as sequenced; length: the truth
Pair cut(const std::string& fragment, int L, double errors) {
    Pair p;
    p.length = static_cast<int>(fragment.size());
    const std::string t = turned(fragment);
    for (int m = 0; m < 2; ++m) {
        Read& r = m ? p.b : p.a;
        r.s = (m ? t : fragment).substr(0, static_cast<size_t>(L));
        r.q.assign(r.s.size(), 'F');            // Q37
        for (size_t i = 0; i < r.s.size(); ++i) {
            if (rng() % 10 == 0) r.q[i] = '1';   // Q16
            const double e = r.q[i] == '1' ? errors * 9 : errors / 9;
            if (draws::uniform_real_distribution<>(0, 1)(rng) < e) r.s[i] = other(r.s[i]);
        }
    }
    return p;
}
std::string folder;
SequenceStore load(const std::vector<Pair>& pairs) {
    std::ofstream a(folder + "/1.fq"), b(folder + "/2.fq");
    for (size_t i = 0; i < pairs.size(); ++i) {
        a << "@p" << i << "/1\n" << pairs[i].a.s << "\n+\n" << pairs[i].a.q << "\n";
        b << "@p" << i << "/2\n" << pairs[i].b.s << "\n+\n" << pairs[i].b.q << "\n";
    }
    a.close();
    b.close();
    Library lib;
    lib.r1 = folder + "/1.fq";
    lib.r2 = folder + "/2.fq";
    SequenceStore s;
    QualityTrim off;
    off.enabled = false;
    s.setQualityTrim(off);
    std::string why;
    if (!s.load({lib}, 2, why)) { std::printf("  FAIL  load: %s\n", why.c_str()); std::exit(1); }
    return s;
}
std::map<std::string, int> wordsOf(const std::string& s, int k) {
    std::map<std::string, int> w;
    for (size_t i = 0; i + static_cast<size_t>(k) <= s.size(); ++i) ++w[canon(s.substr(i, static_cast<size_t>(k)))];
    return w;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    ::setenv("TESSERACT_MATE_JOIN", "1", 1);     // the store keeps the qualities
    testenv::Scratch where("tesseract-mate-join");
    folder = mkdtemp(where);

    const std::string genome = drawn(200000);
    draws::normal_distribution<> size(270, 25);
    std::vector<Pair> pairs;
    for (int i = 0; i < 6000; ++i) {
        const int f = std::max(160, static_cast<int>(size(rng)));
        std::string t = genome.substr(rng() % (genome.size() - static_cast<size_t>(f)), static_cast<size_t>(f));
        pairs.push_back(cut(rng() % 2 ? t : turned(t), 150, 0.005));
    }
    {
        const SequenceStore reads = load(pairs);
        MateWords one, four;
        one.find(reads, 1);
        four.find(reads, 4);
        size_t overlap = 0, found = 0, wrong = 0, same = 0, apart = 0;
        for (size_t i = 0; i < pairs.size(); ++i) {
            const int o = 300 - pairs[i].length, j = one.lengthOf(i);
            overlap += o >= 12;
            found += o >= 12 && j == pairs[i].length;
            wrong += j != 0 && j != pairs[i].length;
            apart += o <= 0 && j != 0;
            same += j == four.lengthOf(i);
        }
        check(static_cast<double>(found) >= 0.97 * static_cast<double>(overlap), "overlaps of 12 letters and more are found: " + std::to_string(found) + " of " + std::to_string(overlap));
        check(wrong <= 5 && apart <= 2, "hardly a wrong one: " + std::to_string(wrong) + ", of these without an overlap " + std::to_string(apart));
        check(same == pairs.size(), "one thread and four say the same");
        const matejoin::Model& m = one.model();
        check(std::abs(m.middle - 270) < 12, "the lengths are learned: " + std::to_string(m.middle));
        check(m.wrong[16] > 10 * m.wrong[37], "the qualities are learned");
    }
    {   // an array that is longer than the reads can show: nobody knows how long
        const std::string unit = drawn(23);
        std::string array;
        while (array.size() < 400) array += unit;
        std::vector<Pair> more = pairs;
        for (int i = 0; i < 60; ++i) {
            const int f = 200 + static_cast<int>(rng() % 90);
            const std::string behind = drawn(100), t = drawn(100) + array.substr(0, static_cast<size_t>(f) - 160) + behind;
            more.push_back(cut(t.substr(20, static_cast<size_t>(f)), 150, 0.0));
        }
        for (int i = 0; i < 60; ++i) {
            const std::string behind = drawn(120), t = drawn(120) + array.substr(0, 160) + behind;
            more.push_back(cut(t, 150, 0.0));    // 400 letters: no overlap, but both reads end in the array
        }
        const SequenceStore reads = load(more);
        MateWords w;
        w.find(reads, 3);
        size_t wrong = 0;
        for (size_t i = pairs.size(); i < more.size(); ++i) wrong += w.lengthOf(i) != 0 && w.lengthOf(i) != more[i].length;
        check(wrong == 0, "no join through an array of like pieces at a wrong length: " + std::to_string(wrong));
    }
    {   // exactly the words that neither read shows, once for the molecule
        std::vector<Pair> clean;
        for (int i = 0; i < 1500; ++i) {
            const int f = 160 + static_cast<int>(rng() % 135);
            clean.push_back(cut(genome.substr(rng() % (genome.size() - 300), static_cast<size_t>(f)), 150, 0.0));
        }
        const SequenceStore reads = load(clean);
        MateWords w;
        w.find(reads, 3);
        for (const int k : {21, 55, 99, 151}) {
            const SequenceStore texts = w.texts(reads, k, 3);
            std::map<std::string, int> want, have;
            for (size_t i = 0; i < clean.size(); ++i) {
                if (!w.lengthOf(i)) continue;
                const std::string f = clean[i].a.s + turned(clean[i].b.s).substr(static_cast<size_t>(300 - clean[i].length));
                const auto a = wordsOf(clean[i].a.s, k), b = wordsOf(clean[i].b.s, k);
                for (const auto& x : wordsOf(f, k)) if (!a.count(x.first) && !b.count(x.first)) want[x.first] += x.second;
            }
            for (size_t i = 0; i < texts.size(); ++i) for (const auto& x : wordsOf(texts.decode(i), k)) have[x.first] += x.second;
            check(want == have && !want.empty() == (k > 21 || !want.empty()), "k=" + std::to_string(k) + ": the missing words and no other: " + std::to_string(have.size()));
            if (k > 99) continue;
            KmerCounter plain(k, 3), full(k, 3);
            plain.count(reads, {}, 0);
            full.setMolecules(texts);
            full.count(reads, {}, 0);
            bool right = true;
            size_t shown = 0;
            for (const auto& x : have) {
                bool ok = true;
                const Kmer key = canonical(stringToKmer(x.first, k, ok), k);
                right = right && full.countOf(key) == plain.countOf(key) + static_cast<uint32_t>(x.second);
                ++shown;
            }
            check(right && full.stats().totalKmers == plain.stats().totalKmers + static_cast<uint64_t>(texts.totalBases()) - texts.size() * static_cast<uint64_t>(k - 1),
                  "k=" + std::to_string(k) + ": the counter adds them to the reads");
        }
    }
    {   // a letter on which the mates contradict each other
        std::vector<Pair> two = pairs;
        const std::string f = genome.substr(777, 270);
        Pair p = cut(f, 150, 0.0);
        p.a.q.assign(150, 'F');
        p.b.q.assign(150, 'F');
        Pair q = p;
        p.a.s[135] = other(p.a.s[135]);
        q.a.s[135] = other(q.a.s[135]);
        q.a.q[135] = '1';
        two.push_back(p);
        two.push_back(q);
        const SequenceStore reads = load(two);
        MateWords w;
        w.find(reads, 3);
        check(w.lengthOf(two.size() - 2) == 270 && w.lengthOf(two.size() - 1) == 270, "one contradiction does not hide the overlap");
        MateWords only;
        const SequenceStore pair = [&] { std::vector<Pair> v(two.end() - 2, two.end()); return load(v); }();
        only.find(pair, 1);
        check(!only.any(), "two pairs teach nothing, nothing is joined");
        const SequenceStore texts = w.texts(reads, 99, 3);
        size_t whole = 0, broken = 0;
        for (size_t i = 0; i < texts.size(); ++i) {
            const std::string t = texts.decode(i);
            whole += f.find(t) != std::string::npos && t.size() == 166;
            std::string g = f;
            g[135] = p.a.s[135];
            broken += f.find(t) == std::string::npos && g.find(t) != std::string::npos;
        }
        SequenceStore after = load(two);
        const size_t x = 2 * (two.size() - 2), y = x + 2;      // the pair without a better letter, and the one with it
        after.maskRange(y + 1, 145, 150);                      // letters 120 to 125 of the fragment, which the first read shows
        after.maskRange(y + 1, 0, 5);                          // its other end lies outside the overlap
        const auto s = w.settle(after, 3);
        check(s.givenBack >= 5 && after.decode(y) == f.substr(0, 150) && after.decode(y + 1) == "NNNNN" + turned(f).substr(5, 145),
              "the better letter and the letters that the mate still shows go into the reads");
        check(after.decode(x) == p.a.s && after.decode(x + 1) == p.b.s && s.open >= 1, "two letters of the same quality stay as they are");
        check(whole == 1 && broken == 0, "the better letter counts; two letters of the same quality make no word: " + std::to_string(whole) + " " + std::to_string(broken));
    }
    {   // Lengths that spread widely and no use of the qualities: a repeat at any length must not be taken for the cause of the overlaps.
        std::vector<Pair> wide;
        for (int i = 0; i < 12000; ++i) {
            const size_t f = 60 + rng() % 400;
            Pair p = cut(genome.substr(rng() % (genome.size() - 500), f), 136, 0.003);
            p.a.q.assign(p.a.q.size(), 'F');
            p.b.q.assign(p.b.q.size(), 'F');
            wide.push_back(p);
        }
        MateWords w;
        w.find(load(wide), 3);
        size_t overlap = 0, found = 0, wrong = 0;
        for (size_t i = 0; i < wide.size(); ++i) {
            const int both = static_cast<int>(wide[i].a.s.size() + wide[i].b.s.size()) - wide[i].length;
            overlap += both >= 14;
            found += both >= 14 && w.lengthOf(i) == wide[i].length;
            wrong += w.lengthOf(i) != 0 && w.lengthOf(i) != wide[i].length;
        }
        check(static_cast<double>(found) >= 0.97 * static_cast<double>(overlap) && wrong <= 3,
              "lengths that spread widely: found " + std::to_string(found) + " of " + std::to_string(overlap) + ", wrong " + std::to_string(wrong));
    }
    {   // Two open ends that only the whole molecule joins: no read reaches from one to the other.
        const std::string place = drawn(1600);
        std::vector<Pair> with = pairs;
        for (const size_t from : {size_t{0}, size_t{900}})
            for (size_t p = from; p + 160 <= from + 700; p += 12) with.push_back(cut(place.substr(p, 160), 150, 0.0));
        for (int twice = 0; twice < 2; ++twice) { with.push_back(cut(place.substr(540, 160), 150, 0.0)); with.push_back(cut(place.substr(900, 160), 150, 0.0)); }
        with.push_back(cut(place.substr(660, 280), 150, 0.0));
        const SequenceStore reads = load(with);
        MateWords w;
        w.find(reads, 3);
        const int k = 33;
        const SequenceStore texts = w.texts(reads, k, 3);
        size_t held[2] = {0, 0};
        for (int whole = 0; whole < 2; ++whole) {
            KmerCounter c(k, 2);
            c.setMolecules(texts);
            if (whole) c.setWitnesses(&w);
            c.count(reads, {}, 0);
            weakk::ErrorRates er;
            er.all = 1e-6;
            c.setWeakKmers(&reads, 1, er);
            KmerTable solid;
            c.extractSolid(2, solid);
            bool ok = false;
            for (size_t p = 640; p + static_cast<size_t>(k) <= 960; ++p) held[whole] += solid.get(canonical(stringToKmer(place.substr(p, static_cast<size_t>(k)), k, ok), k)) != 0;
        }
        check(w.lengthOf(with.size() - 1) == 280 && held[0] < 200 && held[1] == 320 - 33 + 1,
              "a molecule joins two open ends that none of its reads joins: " + std::to_string(held[0]) + " and " + std::to_string(held[1]) + " of 288 words");
    }
    std::filesystem::remove_all(folder);
    std::printf("test_mate_join: %s\n", failures ? "FAILED" : "all passed");
    return failures ? 1 : 0;
}
