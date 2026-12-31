// TESSERACT_SHARED_ERRORS (letter_rates.h): places where many reads err alike must be written over; the two copies of a repeat
// and a thin second strain, which look the same to the counts, must stay. Truth is drawn.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "letter_rates.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(std::getenv("SEED") ? std::atoi(std::getenv("SEED")) : 5);      // the limits below hold for draws 5 to 16
draws::uniform_real_distribution<double> u(0, 1);
constexpr int k = 21, kRead = 150;
char other(char c) { return c == 'A' ? 'C' : c == 'C' ? 'T' : c == 'G' ? 'A' : 'G'; }
std::string drawn(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
std::string turned(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return r;
}
std::string canon(const std::string& w) { return std::min(w, turned(w)); }
std::unordered_set<std::string> wordsOf(const std::string& g) { std::unordered_set<std::string> s; for (size_t i = 0; i + k <= g.size(); ++i) s.insert(canon(g.substr(i, k))); return s; }
// `hard`: places where a read errs alike with this chance. Wrong letters are doubtful nine times in ten, right ones once in thirty.
void readFrom(std::ofstream& f, const std::string& genome, double depth, const std::unordered_map<size_t, double>& hard, size_t& n, bool oneWay = false) {
    for (size_t i = 0; i < static_cast<size_t>(depth * static_cast<double>(genome.size()) / kRead); ++i) {
        const size_t at = rng() % (genome.size() - kRead);
        const bool turn = rng() & 1;
        std::string s = genome.substr(at, kRead), q(kRead, 'I');
        for (size_t x = 0; x < s.size(); ++x) {
            bool wrong = false;
            if (const auto h = hard.find(at + x); h != hard.end() && u(rng) < (!oneWay ? h->second : ((at + x) / 40 % 2 == 0) == turn ? 2 * h->second : 0)) { s[x] = other(s[x]); wrong = true; }
            else if (u(rng) < 0.002) { char w = s[x]; while (w == s[x]) w = "ACGT"[rng() % 4]; s[x] = w; wrong = true; }
            if (u(rng) < (wrong ? 0.9 : 1.0 / 30)) q[x] = '-';
        }
        if (turn) { s = turned(s); std::reverse(q.begin(), q.end()); }
        f << "@r" << n++ << "\n" << s << "\n+\n" << q << "\n";
    }
}
std::unordered_map<std::string, uint32_t> count(const SequenceStore& reads) {
    std::unordered_map<std::string, uint32_t> w;
    for (size_t r = 0; r < reads.size(); ++r) {
        std::string s;
        for (uint32_t i = 0; i < reads.length(r); ++i) { const int c = reads.baseAt(r, i); if (c < 0) { s.clear(); continue; } s += "ACGT"[c]; if (s.size() >= k) ++w[canon(s.substr(s.size() - k))]; }
    }
    return w;
}
// The way of --meta, which keeps less in memory: every number the same to the last bit, and every letter of the reads.
void inLittle(const std::string& path, const KmerTable& solid, const LetterRates& rates, const SharedErrors& plain, const SequenceStore& written) {
    ::setenv("TESSERACT_LEAN", "1", 1);
    for (const int threads : {1, 5}) {
        SequenceStore reads;
        std::string error;
        Library lib;
        lib.r1 = path;
        if (!reads.load({lib}, 3, error)) { check(false, error); break; }
        const SharedErrors out = rewriteSharedErrors(reads, solid, k, threads, rates);
        bool same = out.places == plain.places && out.wrong == plain.wrong && out.letters == plain.letters && out.chance == plain.chance && out.hot == plain.hot && out.oneWay == plain.oneWay &&
                    out.joins == plain.joins && out.versions == plain.versions && reads.size() == written.size();
        for (size_t r = 0; same && r < reads.size(); ++r) for (uint32_t i = 0; same && i < reads.length(r); ++i) same = reads.baseAt(r, i) == written.baseAt(r, i);
        check(same && plain.places > 0, "kept in little memory, " + std::to_string(threads) + " threads: the same numbers and the same reads");
    }
    ::unsetenv("TESSERACT_LEAN");
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    ::setenv("TESSERACT_WEAK_KMER", "1", 1);                 // the store keeps the quality class of every letter
    const std::string path = (std::filesystem::temp_directory_path() / ("test_shared_errors_" + std::to_string(::getpid()) + ".fq")).string();
    // A genome with a repeat of 1,000 in two copies that differ in five letters, and a second strain with a letter in 500 changed.
    std::string genome = drawn(80000), copy = genome.substr(10000, 1000);
    for (const size_t x : {100, 300, 520, 700, 910}) copy[x] = other(copy[x]);
    genome.replace(50000, 1000, copy);
    std::string strain = genome;
    for (size_t x = 250; x < strain.size(); x += 500) strain[x] = other(other(strain[x]));
    // Places where reads err alike: their rates fall off as measured in real libraries (a beta distribution, 0+ and 40), but there
    // are five times as many. Archives serve reads without qualities; there may be a thin strain or not; and motifs may mislead the
    // reads of one direction only.
    std::unordered_map<size_t, double> hard;
    for (size_t x = 1201; x + 200 < genome.size(); x += 97) {
        if ((x > 9800 && x < 11200) || (x > 49800 && x < 51200)) continue;
        double rate;
        do rate = 0.005 * std::pow(60, u(rng)); while (u(rng) > std::pow(1 - rate, 39));
        hard[x] = rate;
    }
    { std::ofstream f(path); size_t n = 0; readFrom(f, genome, 30, hard, n); readFrom(f, strain, 6, {}, n); }
    const std::string plain = path + ".plain", motif = path + ".motif";
    { std::ofstream f(plain); size_t n = 0; readFrom(f, genome, 30, hard, n); }
    { std::ofstream f(motif); size_t n = 0; readFrom(f, genome, 60, hard, n, true); readFrom(f, strain, 12, {}, n); }
    const auto truth = wordsOf(genome), thin = wordsOf(strain);
    size_t both = 0;
    for (const std::string& w : thin) both += truth.count(w);
    std::unordered_set<std::string> bad;
    for (const auto& h : hard) { std::string s = genome.substr(h.first - k + 1, 2 * k - 1); s[k - 1] = other(s[k - 1]); for (int i = 0; i < k; ++i) bad.insert(canon(s.substr(static_cast<size_t>(i), k))); }

    size_t reference = 0;
    std::vector<std::string> first;
    for (const int threads : {1, 6, 2, 5, 4, 3}) {
        const bool blind = threads < 6 && threads > 2;       // without qualities. 5 threads: the same reads; 4: no strain; 3: errors of one direction; 2: no strain, with qualities
        ::setenv("TESSERACT_WEAK_KMER", blind ? "0" : "1", 1);
        SequenceStore reads;
        std::string error;
        Library lib;
        lib.r1 = threads == 4 || threads == 2 ? plain : threads == 3 ? motif : path;
        if (!reads.load({lib}, 3, error)) { std::printf("  FAIL  %s\n", error.c_str()); return 1; }
        KmerTable solid;
        const auto raw = count(reads);
        for (const auto& e : raw) if (e.second >= 2) { bool ok = false; solid.put(stringToKmer(e.first, k, ok), e.second); }
        const LetterRates rates = learnLetters(reads, solid, k, threads, 0.002);
        const SharedErrors out = rewriteSharedErrors(reads, solid, k, threads, rates);
        inLittle(lib.r1, solid, rates, out, reads);
        const auto left = count(reads);
        size_t before = 0, after = 0, lost = 0, lostThin = 0, copies = 0;
        for (const std::string& w : bad) { const auto a = raw.find(w), b = left.find(w); before += a != raw.end() && a->second >= 2; after += b != left.end() && b->second >= 2; }
        for (const auto& e : raw) if (!left.count(e.first)) { lost += truth.count(e.first); lostThin += !truth.count(e.first) && thin.count(e.first) && e.second >= 2; }
        for (size_t i = 0; i + k <= copy.size(); ++i) copies += left.count(canon(copy.substr(i, k))) != 0;
        std::printf("  %s, %d threads: beside=%d letters %.1e to %.1e places=%zu wrong=%zu written=%zu versions=%.1e chance=%.3g hot=%.3g one way=%.2f joins=%.2g | shared wrong words %zu -> %zu, true words lost %zu, of the thin strain %zu\n", blind ? "no qualities" : "qualities", threads,
                    rates.width, rates.least(), rates.most(), out.places, out.wrong, out.letters, out.versions, out.chance, out.hot, out.oneWay, out.joins, before, after, lost, lostThin);
        const double gone = before ? 1 - static_cast<double>(after) / static_cast<double>(before) : 0;
        if (!blind) check(gone > (threads == 2 ? 0.7 : 0.33), "with qualities: most of the wrong words that reads share are gone, a third beside a thin strain (" + std::to_string(gone) + ")");
        else if (threads == 3) check(gone > 0.15, "without qualities, errors of one direction beside a thin strain: some are gone (" + std::to_string(gone) + ")");
        else if (threads == 5) check(out.wrong * 20 <= out.places, "without qualities, errors of both directions beside a thin strain: nothing tells them apart, hardly anything is written over");
        check(lost == 0 && copies == copy.size() - k + 1, "no word of the genome, nor of either copy of its repeat");
        check(lostThin * 40 < thin.size() - both, "and not one in forty of the thin strain's own words");
        std::vector<std::string> texts;
        for (size_t r = 0; r < reads.size(); ++r) { std::string s; for (uint32_t i = 0; i < reads.length(r); ++i) s += "ACGTN"[reads.baseAt(r, i) < 0 ? 4 : reads.baseAt(r, i)]; texts.push_back(s); }
        if (blind || threads == 2) continue;
        if (threads == 1) { reference = out.letters; first = texts; } else check(reference == out.letters && first == texts, "six threads: the same reads");
    }
    {   // An element in 40 copies, misread alike at eight places; and for each of them stretches of the genome that hold the element up
        // to the letter and truly go on with the wrong one. A word with the letter at its edge stands in both: those reads are right.
        const std::string element = drawn(400);
        std::string g = drawn(20000);
        std::unordered_map<size_t, double> misread;
        for (int c = 0; c < 40; ++c) {
            for (size_t x = 40; x < 400; x += 45) misread[g.size() + x] = 0.006;
            g += element + drawn(600);
        }
        std::vector<std::pair<std::string, std::string>> edges;      // the words that both hold; the word around the letter where it is true
        for (size_t x = 40; x < 400; x += 45) for (const int more : {0, 4, 8}) for (const bool behind : {false, true}) {
            std::string s = element.substr(x - 24 * !behind - static_cast<size_t>(behind ? more : 0), static_cast<size_t>(25 + more));
            const size_t at = static_cast<size_t>(behind ? more : 24);
            s[at] = other(s[at]);
            const size_t from = g.size() + 300;
            const std::string after = drawn(300);
            g += drawn(300) + s + after;
            edges.push_back({canon(behind ? g.substr(from + at, k) : g.substr(from + at + 1 - k, k)), canon(g.substr(from + at - k / 2, k))});
        }
        std::ofstream f(path);
        size_t n = 0;
        readFrom(f, g, 40, misread, n);
        f.close();
        for (const bool blind : {false, true}) {
            ::setenv("TESSERACT_WEAK_KMER", blind ? "0" : "1", 1);
            SequenceStore reads;
            std::string error;
            Library lib;
            lib.r1 = path;
            if (!reads.load({lib}, 3, error)) { std::printf("  FAIL  %s\n", error.c_str()); return 1; }
            KmerTable solid;
            const auto raw = count(reads);
            for (const auto& e : raw) if (e.second >= 2) { bool ok = false; solid.put(stringToKmer(e.first, k, ok), e.second); }
            const LetterRates rates = learnLetters(reads, solid, k, 4, 0.002);
            const SharedErrors out = rewriteSharedErrors(reads, solid, k, 4, rates);
            inLittle(path, solid, rates, out, reads);
            const auto left = count(reads);
            auto in = [&](const auto& words, const std::string& w) { const auto i = words.find(w); return i == words.end() ? 0u : i->second; };
            size_t harmed = 0, wrongLeft = 0, wrongBefore = 0;
            for (const auto& e : edges) harmed += in(left, e.second) < in(raw, e.second);
            for (size_t x = 40; x < 400; x += 45) { std::string w = element.substr(x - k / 2, k); w[k / 2] = other(w[k / 2]); wrongBefore += in(raw, canon(w)); wrongLeft += in(left, canon(w)); }
            std::printf("  misread element%s: places=%zu wrong=%zu written=%zu | its wrong letters %zu -> %zu, places where the same letter is right %zu, harmed %zu\n", blind ? ", no qualities" : "", out.places, out.wrong, out.letters, wrongBefore, wrongLeft, edges.size(), harmed);
            if (!blind) check(wrongLeft * 4 < wrongBefore * 3, "wrong letters of the element are written over");
            check(harmed == 0, "and no read of a place where the same words are right");
        }
    }
    std::filesystem::remove(path);
    std::filesystem::remove(plain);
    std::filesystem::remove(motif);
    std::printf(failures ? "%d failed\n" : "all passed\n", failures);
    return failures != 0;
}
