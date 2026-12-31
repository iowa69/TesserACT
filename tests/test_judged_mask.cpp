// TESSERACT_JUDGED_MASK (correct.h): one sample that holds a genome read 40 times and one read 4 times. The corrector must take the
// misread bases out of the deep one and leave the thin ends of the other one alone. Truth is drawn.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "correct.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(11);
constexpr int k = 21, kRead = 150;
constexpr double kWrong = 0.003;

std::string drawn(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
std::string turned(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return r;
}
void read(const std::string& genome, double depth, std::vector<std::string>& out) {
    draws::uniform_real_distribution<double> u(0, 1);
    for (size_t i = 0; i < static_cast<size_t>(depth * static_cast<double>(genome.size()) / kRead); ++i) {
        std::string r = genome.substr(rng() % (genome.size() - kRead), kRead);
        for (char& c : r) if (u(rng) < kWrong) { char w = c; while (w == c) w = "ACGT"[rng() % 4]; c = w; }
        out.push_back(rng() % 2 ? turned(r) : r);
    }
}
using Words = std::unordered_map<std::string, uint32_t>;
std::string canon(const std::string& w) { return std::min(w, turned(w)); }
template <class Base> void countRead(int len, const Base& at, Words& w) {
    std::string s;
    for (int i = 0; i < len; ++i) { const int c = at(i); if (c < 0) { s.clear(); continue; } s += "ACGT"[c]; if (s.size() >= k) ++w[canon(s.substr(s.size() - k))]; }
}
Words count(const SequenceStore& reads) {
    Words w;
    for (size_t r = 0; r < reads.size(); ++r) countRead(static_cast<int>(reads.length(r)), [&](int i) { return reads.baseAt(r, static_cast<uint32_t>(i)); }, w);
    return w;
}
std::unordered_set<std::string> wordsOf(const std::string& g) { std::unordered_set<std::string> s; for (size_t i = 0; i + k <= g.size(); ++i) s.insert(canon(g.substr(i, k))); return s; }
struct Sides { size_t deepTrue = 0, thinTrue = 0, wrong = 0; };   // wrong: words of no genome that one raw read shows; what two reads share the counts cannot tell from a real thin branch
Sides sides(const Words& w, const std::unordered_set<std::string>& deep, const std::unordered_set<std::string>& thin, const Words& raw) {
    Sides s;
    for (const auto& e : w) if (deep.count(e.first)) ++s.deepTrue; else if (thin.count(e.first)) ++s.thinTrue; else if (const auto it = raw.find(e.first); it != raw.end() && it->second == 1) ++s.wrong;
    return s;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    std::printf("== the chance that all other reads end here ==\n");
    {   // against drawn reads: n reads over a word, each starting anywhere in 130 places
        draws::uniform_int_distribution<int> start(0, 129);
        for (const auto& c : {std::pair<uint32_t, double>{2, 1.0}, {3, 10.0}, {5, 40.0}, {8, 60.0}}) {
            size_t falls = 0;
            constexpr size_t kDraws = 400000;
            for (size_t i = 0; i < kDraws; ++i) {
                uint32_t on = 1;                                                  // the read itself goes on
                for (uint32_t o = 1; o < c.first; ++o) on += start(rng) >= c.second;
                falls += on < 2;
            }
            const double p = coverageFalls(c.first, 2, c.second, 130), seen = static_cast<double>(falls) / kDraws;
            check(std::fabs(p - seen) < 4 * std::sqrt(p / kDraws) + 1e-9, std::to_string(c.first) + " reads, " + std::to_string(static_cast<int>(c.second)) + " words: " + std::to_string(p) + " drawn " + std::to_string(seen));
        }
        check(coverageFalls(30, 2, 1, 130) < 1e-50 && coverageFalls(1, 2, 1, 130) == 1 && coverageFalls(9, 2, 130, 130) == 1, "deep: impossible; no trusted word or a whole read away: certain");
        check(coverageFalls(5000, 2, 3, 130) >= 0 && std::isfinite(coverageFalls(5000, 2, 3, 130)), "very deep words stay finite");
    }

    std::printf("== a deep and a thin genome in one sample ==\n");
    const std::string deep = drawn(30000), thin = drawn(120000);
    std::vector<std::string> raw;
    read(deep, 40, raw);
    read(thin, 4, raw);
    testenv::Scratch own("test-judged-mask");
    const char* made = mkdtemp(own);
    if (!made) { std::perror("mkdtemp"); return 2; }
    const auto path = std::filesystem::path(made) / "reads.fa";
    { std::ofstream f(path); for (size_t i = 0; i < raw.size(); ++i) f << ">" << i << "\n" << raw[i] << "\n"; }
    auto load = [&] {
        Library l;
        l.r1 = path.string();
        SequenceStore s;
        std::string error;
        if (!s.load({l}, 1, error)) { std::printf("  FAIL  %s\n", error.c_str()); std::exit(1); }
        return s;
    };
    const auto dw = wordsOf(deep), tw = wordsOf(thin);
    const SequenceStore first = load();
    KmerTable solid;
    const Words shown = count(first);
    for (const auto& e : shown) if (e.second >= 2) { bool ok = false; solid.put(stringToKmer(e.first, k, ok), e.second); }
    auto run = [&](int mode, int threads) {   // 0: nothing masked, 1: judged, 2: every stretch masked that no trusted word covers
        SequenceStore r = load();
        JudgedMask j;
        j.on = mode == 1;
        j.wrongBase = kWrong;
        correctReads(r, solid, k, threads, mode == 2 ? 8 : UINT32_MAX, nullptr, j);
        return count(r);
    };
    const Words judgedWords = run(1, 1);
    const Sides none = sides(run(0, 1), dw, tw, shown), judged = sides(judgedWords, dw, tw, shown), all = sides(run(2, 1), dw, tw, shown);
    std::printf("  words: true deep, true thin, wrong | nothing masked %zu %zu %zu | judged %zu %zu %zu | all masked %zu %zu %zu\n", none.deepTrue, none.thinTrue, none.wrong, judged.deepTrue, judged.thinTrue, judged.wrong, all.deepTrue, all.thinTrue, all.wrong);
    check(judged.deepTrue == none.deepTrue, "the deep genome loses no true word");
    check(none.thinTrue - judged.thinTrue < none.thinTrue / 200, "the thin genome loses less than one true word in 200");
    check(none.thinTrue - judged.thinTrue < (none.thinTrue - all.thinTrue) / 20, "and less than a twentieth of what masking everything takes");
    {   // the wrong words of the deep genome alone: a sample without the thin one
        const std::vector<std::string> both = raw;
        raw.assign(both.begin(), both.begin() + static_cast<long>(40 * deep.size() / kRead));
        { std::ofstream f(path); for (size_t i = 0; i < raw.size(); ++i) f << ">" << i << "\n" << raw[i] << "\n"; }
        const Sides open = sides(run(0, 1), dw, tw, shown), closed = sides(run(1, 1), dw, tw, shown);
        std::printf("  deep reads alone: wrong words %zu -> %zu, true %zu -> %zu\n", open.wrong, closed.wrong, open.deepTrue, closed.deepTrue);
        check(open.wrong > 100 && closed.wrong * 100 < open.wrong, "of the wrong words that one read shows less than one in a hundred stays");
        check(closed.deepTrue == open.deepTrue, "no true word goes with them");
        { std::ofstream f(path); for (size_t i = 0; i < both.size(); ++i) f << ">" << i << "\n" << both[i] << "\n"; }
    }
    check(run(1, 6) == judgedWords, "six threads: the same reads");
    std::filesystem::remove(path);
    std::printf("%s\n", failures ? "FAILED" : "all passed");
    return failures ? 1 : 0;
}
