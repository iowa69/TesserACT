// last_witness.h: a hidden letter goes back where its read is the only one that goes across, and nowhere else. Truth is drawn.
#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <unordered_set>
#include <vector>

#include "last_witness.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(5);
constexpr int k = 21;
std::string drawn(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
std::string turned(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}
char other(char c) { return "CGTA"[std::string("ACGT").find(c)]; }
std::string canon(const std::string& w) { return std::min(w, turned(w)); }

// Reads as letters; a small letter is one that the corrector hid.
struct Bench {
    SequenceStore reads;
    KmerTable seen;
    std::vector<HiddenStretch> hidden;
    std::vector<std::vector<double>> wrong;
    explicit Bench(const std::vector<std::string>& in, std::vector<std::vector<double>> w = {}) : wrong(std::move(w)) {
        testenv::Scratch own("test-last-witness");
        const char* made = mkdtemp(own);
        if (!made) { std::perror("mkdtemp"); std::exit(2); }
        const auto path = std::filesystem::path(made) / "reads.fa";
        { std::ofstream f(path); for (size_t i = 0; i < in.size(); ++i) { std::string s = in[i]; for (char& c : s) c = static_cast<char>(std::toupper(c)); f << ">" << i << "\n" << s << "\n"; } }
        Library l; l.r1 = path.string();
        std::string error;
        if (!reads.load({l}, 1, error)) { std::printf("  FAIL  %s\n", error.c_str()); std::exit(1); }
        std::filesystem::remove(path);
        for (uint32_t r = 0; r < in.size(); ++r)
            for (uint32_t p = 0; p < in[r].size(); ++p) {
                if (!std::islower(in[r][p])) continue;
                uint32_t q = p; while (q < in[r].size() && std::islower(in[r][q])) ++q;
                hidden.push_back({r, p, q}); reads.maskRange(r, p, q); p = q;
            }
        KmerCounter c(k, 2); c.count(reads, {}, 0); c.extractSolid(1, seen);
    }
    LastWitness run() { return giveBackLastWitness(reads, hidden, seen, k, 2, [&](size_t r, std::vector<double>& out) { if (r < wrong.size()) out = wrong[r]; else out.assign(reads.length(r), 0.1); }); }
    std::string read(size_t r) const { std::string s; for (uint32_t p = 0; p < reads.length(r); ++p) { const int c = reads.baseAt(r, p); s += c < 0 ? 'N' : "ACGT"[c]; } return s; }
};
std::string hide(std::string s, size_t p, size_t n = 1) { for (size_t i = p; i < p + n; ++i) s[i] = static_cast<char>(std::tolower(s[i])); return s; }
std::string up(std::string s) { for (char& c : s) c = static_cast<char>(std::toupper(c)); return s; }
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const std::string g = drawn(600);
    std::printf("== one read across ==\n");
    for (const bool back : {false, true}) {
        std::string r = hide(g.substr(200, 150), 75);
        if (back) r = turned(up(r)), r = hide(r, 74);
        Bench b({g.substr(60, 150), r, g.substr(300, 150)});
        const LastWitness w = b.run();
        check(w.given == 1 && w.own == 1 && w.shown == 0 && b.read(1) == up(r), std::string("the read keeps its letter") + (back ? ", other strand" : ""));
    }
    {
        std::string r = g.substr(200, 150); r[60] = other(r[60]); r[70] = other(r[70]);
        const std::string h = hide(hide(r, 60), 70);
        Bench b({g.substr(60, 150), h, g.substr(300, 150)});
        const LastWitness w = b.run();
        check(w.given == 1 && w.own == 2 && b.read(1) == r, "two hidden letters closer than a word are one stretch");
    }
    std::printf("== others show the place ==\n");
    {
        std::string r = g.substr(200, 150); r[75] = other(r[75]);
        Bench b({g.substr(180, 150), g.substr(215, 150), hide(r, 75)});
        const LastWitness w = b.run();
        check(w.given == 0 && w.known == 1 && b.read(2)[75] == 'N', "a path that others show: the misread letter stays hidden");
    }
    {   // read 0 begins 5 letters before the misread one: it shows the letter, but no word of it reaches the left side
        std::string r = g.substr(200, 150); r[75] = other(r[75]);
        Bench b({g.substr(270, 150), hide(r, 75)});
        const LastWitness w = b.run();
        check(w.given == 1 && w.shown == 1 && w.own == 0 && b.read(1) == g.substr(200, 150), "a read that starts just before: its letter is taken");
    }
    {   // the same from the other side: read 0 ends 5 letters behind it
        std::string r = g.substr(200, 150); r[75] = other(r[75]);
        Bench b({g.substr(131, 150), hide(r, 75)});
        const LastWitness w = b.run();
        check(w.given == 1 && w.shown == 1 && w.own == 0 && b.read(1) == g.substr(200, 150), "a read that ends just behind: its letter is taken");
    }
    {   // the left side goes on elsewhere: a repeat, or a read glued together from two places
        const std::string e = drawn(300);
        Bench b({g.substr(200, 75) + e.substr(0, 75), hide(g.substr(200, 75) + g.substr(400, 75), 75)});
        const LastWitness w = b.run();
        check(w.given == 0 && w.elsewhere == 1 && b.read(1)[75] == 'N', "a side that goes on differently in another read: stays hidden");
    }
    std::printf("== what cannot be decided ==\n");
    {
        std::string r = hide(g.substr(200, 150), 140);
        Bench b({g.substr(60, 150), r});
        const LastWitness w = b.run();
        check(w.given == 0 && b.read(1)[140] == 'N', "no word behind the letter: nothing is given back");
    }
    {
        std::string r = g.substr(200, 150); r[74] = 'N';
        Bench b({g.substr(60, 150), hide(r, 75), g.substr(300, 150)});
        const LastWitness w = b.run();
        check(w.given == 0 && w.unread == 1 && b.read(1)[75] == 'N', "a letter that the machine did not read stays unread");
    }
    {   // two reads go across with different letters there: the one with the better letter is taken, whatever the order
        for (const int good : {0, 1}) {
            std::string r = g.substr(200, 150), bad = r; bad[75] = other(bad[75]);
            std::vector<std::vector<double>> w(2, std::vector<double>(150, 0.01));
            w[static_cast<size_t>(1 - good)][75] = 0.4; w[static_cast<size_t>(good)][75] = 0.05;
            std::vector<std::string> in(2); in[static_cast<size_t>(good)] = hide(r, 75); in[static_cast<size_t>(1 - good)] = hide(bad, 75);
            Bench b(in, w);
            const LastWitness o = b.run();
            check(o.given == 1 && o.taken == 1 && b.read(static_cast<size_t>(good)) == r && b.read(static_cast<size_t>(1 - good))[75] == 'N', "two reads, two letters: the better one, read " + std::to_string(good));
        }
    }
    {
        Bench b({hide(g.substr(200, 150), 75), hide(g.substr(190, 150), 85)});
        const LastWitness w = b.run();
        check(w.given == 2 && w.taken == 0 && b.read(0) == g.substr(200, 150) && b.read(1) == g.substr(190, 150), "two reads that say the same: both");
    }
    std::printf("== a genome read 4 times beside one read 40 times ==\n");
    {
        const std::string thin = drawn(60000), deep = drawn(15000);
        std::vector<std::string> in; std::vector<size_t> at;
        draws::uniform_real_distribution<double> u(0, 1);
        auto draw = [&](const std::string& s, double depth, bool isThin) {
            for (size_t i = 0; i < static_cast<size_t>(depth * static_cast<double>(s.size()) / 150); ++i) {
                const size_t p = rng() % (s.size() - 150);
                std::string r = s.substr(p, 150);
                for (char& c : r) if (u(rng) < 0.006) c = static_cast<char>(std::tolower(other(c))); else if (u(rng) < 0.002) c = static_cast<char>(std::tolower(c));
                in.push_back(r); at.push_back(isThin ? p : SIZE_MAX);
            }
        };
        draw(thin, 4, true); draw(deep, 40, false);
        auto words = [&](const SequenceStore& s, size_t from, size_t to) {
            std::unordered_set<std::string> o;
            for (size_t r = from; r < to; ++r) { std::string w; for (uint32_t p = 0; p < s.length(r); ++p) { const int c = s.baseAt(r, p); if (c < 0) { w.clear(); continue; } w += "ACGT"[c]; if (w.size() >= k) o.insert(canon(w.substr(w.size() - k))); } }
            return o;
        };
        // joints of the thin genome: neighbouring words i, i + 1 of a read that goes over both; broken where no read shows both
        auto holes = [&](const SequenceStore& s) {
            std::vector<char> crossed(thin.size(), 0);           // position i: some read shows a chain of words over it
            for (size_t r = 0; r < at.size(); ++r) if (at[r] != SIZE_MAX) { int run = 0; for (uint32_t p = 0; p < 150; ++p) { run = s.baseAt(r, p) < 0 ? 0 : run + 1; if (run > k) crossed[at[r] + p] = 1; } }
            size_t n = 0; for (size_t i = 1; i < crossed.size(); ++i) n += crossed[i - 1] && !crossed[i];
            return n;
        };
        Bench b(in);
        const size_t thinReads = static_cast<size_t>(std::count_if(at.begin(), at.end(), [](size_t x) { return x != SIZE_MAX; }));
        const size_t before = holes(b.reads);
        const auto deepBefore = words(b.reads, thinReads, in.size());
        const LastWitness w = b.run();
        const size_t after = holes(b.reads);
        const auto deepAfter = words(b.reads, thinReads, in.size());
        size_t added = 0; for (const auto& x : deepAfter) added += !deepBefore.count(x);
        std::printf("     holes %zu -> %zu; stretches %zu known %zu elsewhere %zu taken %zu given %zu own %zu shown %zu; words added to the deep genome %zu\n",
                    before, after, w.stretches, w.known, w.elsewhere, w.taken, w.given, w.own, w.shown, added);
        check(after * 4 < before * 3, "the thin genome holds together better");
        check(added == 0, "nothing enters the deep genome");
        check(w.known > w.given, "most hidden letters stay hidden");
    }
    std::printf(failures ? "test_last_witness: %d FAILED\n" : "test_last_witness: OK\n", failures);
    return failures ? 1 : 0;
}
