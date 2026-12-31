// TESSERACT_DEPTH_FLOW (src/depth_flow.{h,cpp}): when does a library start the flow for thin libraries?
// Truth is drawn: a genome of known size read to a known depth.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <vector>

#include "depth_flow.h"
#include "test_env.h"

using namespace ts;
using namespace ts::depthflow;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(5);
// Words of a genome of `places` words at `mean` reads each, spread as a negative binomial, and `errors` words seen once.
std::vector<uint64_t> drawn(double places, double mean, double spread, double errors) {
    std::vector<uint64_t> h(400, 0);
    for (size_t c = 1; c < h.size(); ++c) h[c] = static_cast<uint64_t>(places * negativeBinomial(static_cast<double>(c), mean, spread) + 0.5);
    h[1] += static_cast<uint64_t>(errors);
    h[2] += static_cast<uint64_t>(errors / 30);
    h[3] += static_cast<uint64_t>(errors / 600);
    return h;
}
weakk::ErrorRates rates(double sure, double weak, double share) {
    weakk::ErrorRates r;
    r.confident = sure; r.other = weak; r.byQuality = true; r.all = share * weak + (1 - share) * sure;
    return r;
}
}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    testenv::clearTesseractEnv();
    const weakk::ErrorRates usual = rates(1e-4, 0.02, 0.05);

    std::printf("== the genome's words among the counts\n");
    for (const double mean : {6.0, 9.0, 30.0, 90.0}) {
        const Fit f = fit(drawn(5e6, mean, 16, 1.5e6));
        const double once = 5e6 * negativeBinomial(1, mean, 16);
        check(f.usable && std::abs(f.mean - mean) < 0.06 * mean + 0.2, "mean found at " + std::to_string(static_cast<int>(mean)) + " (" + std::to_string(f.mean) + ")");
        check(std::abs(f.places - 5e6) < 2.5e5 && std::abs(f.once - once) < 0.25 * once + 50, "words of the genome and those seen once");
    }
    std::vector<uint64_t> overlap = drawn(5e6, 50, 12, 1e5);
    overlap[2] += 600000;                                  // mates that overlap: a word of one molecule counts twice
    check(std::abs(fit(overlap).mean - 50) < 4, "a climb from one to two is not taken for the genome");
    std::vector<uint64_t> falling(60, 0);
    for (size_t c = 1; c < 60; ++c) falling[c] = 1000000 / (c * c);
    check(!weigh(fit(falling), 150, 21, usual, 0).start && !weigh(fit({}), 150, 21, usual, 0).start, "no mode: does not start");

    std::printf("== the decision\n");
    const Forecast thin = weigh(fit(drawn(5e6, 6, 16, 1.5e6)), 150, 21, usual, 0);
    check(thin.start && thin.breaksTwo > thin.breaksOne && thin.breaksOne > 0, "six reads per word: starts");
    check(!weigh(fit(drawn(5e6, 60, 16, 5e6)), 150, 21, usual, 0).start, "sixty reads per word: does not");
    check(!weigh(fit(drawn(5e6, 6, 16, 1.5e6)), 150, 21, rates(0.009, 0.0095, 0.05), 0).start, "reads that are wrong too often: letters cost more than breaks");
    const double saved = thin.breaksTwo - thin.breaksOne;
    const Forecast few = weigh(thin.words, 150, 21, usual, 100);
    check(few.start && few.glued > 0 && few.glued < 100 && few.worth < thin.worth, "a hundred glued molecules: most of them stand among others, it still starts");
    check(!weigh(thin.words, 150, 21, usual, 100 * saved / (100 * few.glued) * 1.05).start, "so many of them that the joins cost more than the breaks: does not");
    check(weigh(thin.words, 150, 21, rates(1e-4, 0.5, 0.05), 0).letters <= thin.letters * 1.01, "calls that are mostly wrong are written N and cost nothing");
    check(!weigh(thin.words, 20, 21, usual, 0).start, "reads shorter than a word: does not start");

    std::printf("== reads glued from two places\n");
    std::string g(40000, 'A');
    for (char& c : g) c = "ACGT"[rng() & 3];
    const std::string dir = (std::filesystem::temp_directory_path() / ("test_depth_flow_" + std::to_string(::getpid()))).string(), p = dir + "/r.fa";
    std::filesystem::create_directories(dir);
    { std::ofstream o(p);
      for (int i = 0; i < 4000; ++i) { std::string r = g.substr(rng() % (g.size() - 150), 150);
          if (i % 5 == 0) { const size_t at = 25 + rng() % 100; r[at] = r[at] == 'A' ? 'C' : 'A'; }             // one wrong base: 21 words are gone
          o << ">r\n" << r << "\n"; }
      for (int i = 0; i < 25; ++i) o << ">x\n" << g.substr(rng() % 19000, 75) << g.substr(20000 + rng() % 19000, 75) << "\n"; }
    Library lib; lib.r1 = p;
    SequenceStore st;
    std::string err;
    if (!st.load({lib}, 1, err)) { std::printf("load: %s\n", err.c_str()); return 1; }
    KmerTable solid;
    { std::unordered_map<std::string, uint32_t> n; std::vector<Kmer> keys;
      auto each = [&](auto fn) { for (size_t r = 0; r < st.size(); ++r) { Kmer x = 0; for (uint32_t i = 0; i < st.length(r); ++i) { x = pushBack(x, st.baseAt(r, i), 21); if (i >= 20) fn(canonical(x, 21)); } } };
      each([&](Kmer x) { if (++n[kmerToString(x, 21)] == 2) keys.push_back(x); });
      for (Kmer x : keys) solid.put(x, n[kmerToString(x, 21)]); }
    const double found = gluedReads(st, solid, 21, 3);
    check(found >= 20 && found <= 27, "25 glued reads among 4000, 800 of them with a wrong base: " + std::to_string(static_cast<int>(found)));
    check(found == gluedReads(st, solid, 21, 1), "one thread and three agree");
    check(bridgedPlaces(st, solid, 21, 2, 3).places <= 1, "fifteen reads per place: errors and glued reads are no bridges (" + std::to_string(static_cast<int>(bridgedPlaces(st, solid, 21, 2, 3).places)) + ")");

    std::printf("== places that one read bridges\n");
    // Twenty stretches read three times, with a hole in the middle that one read alone crosses in twelve of them, wrong at one base in four of the twelve.
    { std::ofstream o(p);
      for (int i = 0; i < 20; ++i) {
          const std::string s = g.substr(static_cast<size_t>(i) * 1900, 700);
          for (int copy = 0; copy < 3; ++copy) { o << ">a\n" << s.substr(static_cast<size_t>(copy) * 10, 310 - static_cast<size_t>(copy) * 10) << "\n>b\n" << s.substr(330, 300) << "\n"; }
          std::string bridge = s.substr(250, 150);
          if (i < 4) bridge[70] = bridge[70] == 'A' ? 'C' : 'A';
          if (i < 12) o << ">c\n" << (i % 2 ? bridge : [&] { std::string t(bridge.rbegin(), bridge.rend()); for (char& c : t) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A'; return t; }()) << "\n"; } }
    SequenceStore thinReads;
    if (!thinReads.load({lib}, 1, err)) { std::printf("load: %s\n", err.c_str()); return 1; }
    KmerTable held;
    { std::unordered_map<std::string, uint32_t> n; std::vector<Kmer> keys;
      for (size_t r = 0; r < thinReads.size(); ++r) { Kmer x = 0; for (uint32_t i = 0; i < thinReads.length(r); ++i) { x = pushBack(x, thinReads.baseAt(r, i), 21); if (i >= 20) { const Kmer c = canonical(x, 21); if (++n[kmerToString(c, 21)] == 2) keys.push_back(c); } } }
      for (Kmer x : keys) held.put(x, n[kmerToString(x, 21)]); }
    // Single foreign molecules whose mates overlap: a word counts twice, a wrong base in one mate looks like a hole.
    SequenceStore mates;
    Library both; both.r1 = dir + "/m1.fa"; both.r2 = dir + "/m2.fa";
    { std::ofstream a(both.r1), b(both.r2);
      for (int i = 0; i < 30; ++i) { std::string f(200, 'A'); for (char& c : f) c = "ACGT"[rng() & 3];
          std::string x = f.substr(0, 180), y = f.substr(20); y = std::string(y.rbegin(), y.rend()); for (char& c : y) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
          x[100] = x[100] == 'A' ? 'C' : 'A';
          a << ">f\n" << x << "\n"; b << ">f\n" << y << "\n"; } }
    if (!mates.load({both}, 1, err)) { std::printf("load: %s\n", err.c_str()); return 1; }
    KmerTable twiceHeld;
    { std::unordered_map<std::string, uint32_t> n; std::vector<Kmer> keys;
      for (size_t r = 0; r < mates.size(); ++r) { Kmer x = 0; for (uint32_t i = 0; i < mates.length(r); ++i) { x = pushBack(x, mates.baseAt(r, i), 21); if (i >= 20) { const Kmer c = canonical(x, 21); if (++n[kmerToString(c, 21)] == 2) keys.push_back(c); } } }
      for (Kmer x : keys) twiceHeld.put(x, n[kmerToString(x, 21)]); }
    check(twiceHeld.size() > 1000 && bridgedPlaces(mates, twiceHeld, 21, 2, 2).places == 0, "overlapping mates of one molecule bridge nothing");
    const Bridges bridges = bridgedPlaces(thinReads, held, 21, 2, 2);
    check(bridges.places == 12 && bridges.bases == 12 * 20, "twelve holes of 20 bases that one read crosses, of twenty: " + std::to_string(static_cast<int>(bridges.places)) + ", " + std::to_string(static_cast<int>(bridges.bases)) + " bases");
    check(bridgedPlaces(thinReads, held, 21, 4, 2).places == 0, "a sequence that is as thin all along is not this genome");
    check(!weigh(thin.words, 150, 21, usual, 0, {0, 0}).start && weigh(thin.words, 150, 21, usual, 0, {1e6, 1e9}).worth == thin.worth, "no more is healed than the reads show, and no more than this depth lets expect");
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
    std::printf("%s\n", failures ? "FAILED" : "all passed");
    return failures ? 1 : 0;
}
