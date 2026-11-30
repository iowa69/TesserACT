// Component test for the floor-1 gap fill (TESSERACT_GAPFILL_FLOOR1=1) and its read vote.
//
// A gap whose junction no 31-mer of two reads spans is closed at floor 1 only when exactly one
// path exists; that path is then the spelling of the one read that crosses the hole, sequencing
// errors included. The reads on either side of the hole still cover most of the filled bases.
// The vote counts short k-mers over the same recruited reads and withholds a fill when, at any
// written base, another base is seen in at least two reads and more often than the fill's own.
//
// Fixture: a 2400-base genome with a 40-N gap at [1000,1040). Tiled pairs never cross the hole:
// a read either ends by 1035 or starts at 1015 or later, so 31-mers starting in [1005,1014] occur
// in no tiled read and every walk at floor >= 2 dead-ends. One extra pair crosses the hole.
//   V1  the crossing read is correct            -> floor 1 closes, contig == genome
//   V2  the crossing read has an error at 1025   -> fill withheld, no wrong base written
//   V3  two errors 9 bases apart (1022, 1031)    -> fill withheld
//   V4  V2 without the flag                      -> gap stays open (the scenario is floor-1 only)
//   V5  error at 1060: past the stretch only the crossing read covers (31-mers starting
//       in [1005,1019], i.e. bases up to 1049) -> the walk never uses it, closes correctly
//
// A wider hole (no tiled read covers bases [1015,1025)) puts written bases where only crossing
// reads speak, so the vote has nothing to compare:
//   V6  the only crossing read comes from a diverged copy elsewhere in the genome (a paralog:
//       the hole base 1020 plus 960, 975, 1075, 1090 differ) -> fill withheld, since no read
//       that matches this locus' flanks covers the written bases
//   V7  a crossing read from this locus with two sequencing errors in its flanks (960, 1075)
//       -> closes, contig == genome
//   V8  the contig's own seed tip already carries the paralog's bases (985, 993: the graph had
//       followed the other copy for a few bases before dying), and the only crossing read is the
//       paralog's (also 955, 962, 1075, 1090). The fill itself is clean, but the anchors are
//       checked as well: the fill from the release seed is withheld, and the T11 back-off then
//       steps past the tip and re-spells it from this locus' reads -> contig == genome
//   V9  two degraded read pairs match the left flank exactly but carry 8 shared errors from 1004
//       to 1032 (one of them, 1020, in the hole) against one correct crossing read: they are noise,
//       not votes -> closes, contig == genome
//   V10 the only crossing read is correct but short ([975,1075)), reaching no outer flank by 20
//       bases: it may still spell the hole -> closes, contig == genome
//   V11 the crossing read carries a wrong base at 1020; two anchored reads ending at 1029/1030
//       spell the right base, and one clean unanchored 60-base read repeats the wrong one. The
//       unanchored read cannot cancel the anchored vote -> fill withheld, wrong base not written
//   V12 wide hole crossed by no read; two correct reads ([930,1030) and [1003,1103)) overlap by 27
//       bases inside it, so no 31-mer spans the junction -> gap stays open
//   V13 V12 with TESSERACT_GAPFILL_MULTIK=1: the 25-word retry walks the 27-base overlap
//       -> closes, contig == genome
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>

#include "gapfill.h"
#include "seqio.h"

namespace {
int checks = 0;
int failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::fprintf(stderr, "FAIL: %s\n", what.c_str()); }
}

std::string dna(size_t n, unsigned seed) {
    std::mt19937 rng(seed);
    std::string s(n, 'A');
    for (char& b : s) b = "ACGT"[rng() % 4];
    return s;
}
std::string rc(const std::string& s) {
    std::string out;
    for (auto i = s.rbegin(); i != s.rend(); ++i) out += "TGCA"[ts::baseCode(*i)];
    return out;
}
std::string mutate(std::string s, size_t pos) {
    if (pos >= s.size()) { std::fprintf(stderr, "fixture: mutate() past the end\n"); std::exit(2); }
    s[pos] = s[pos] == 'A' ? 'C' : 'A';
    return s;
}

using Pair = std::pair<std::string, std::string>;

// Extra fixture knobs for V9-V11: where the crossing read 1 sits, and further pairs.
struct Extra {
    size_t crossFrom = 950, crossLen = 150;
    std::vector<Pair> pairs;
    bool multiK = false;   // TESSERACT_GAPFILL_MULTIK, pinned either way (envguard sets every flag to 1)
};

ts::SequenceStore store(const std::vector<Pair>& pairs) {
    const auto dir = std::filesystem::temp_directory_path() /
                     ("tesseract-floor1-vote-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    const auto first = dir / "r1.fa", second = dir / "r2.fa";
    {
        std::ofstream f(first), s(second);
        for (size_t i = 0; i < pairs.size(); ++i) {
            f << ">" << i << "\n" << pairs[i].first << "\n";
            s << ">" << i << "\n" << pairs[i].second << "\n";
        }
    }
    ts::SequenceStore st;
    ts::Library lib;
    lib.r1 = first.string();
    lib.r2 = second.string();
    std::string error;
    if (!st.load({lib}, 1, error)) {
        std::fprintf(stderr, "load failed: %s\n", error.c_str());
        std::exit(2);
    }
    std::filesystem::remove_all(dir);
    return st;
}

constexpr size_t kGapStart = 1000, kGapLen = 40;
constexpr size_t kHoleLeftEnd = 1035, kHoleRightStart = 1015;

// Tiled FR pairs (100-base reads, 300-base fragments, a fragment every 10 bases), none of whose
// reads crosses the hole, plus the one crossing pair `cross` (read 1 = genome [950,1100) with
// the given substitutions, read 2 = the reverse complement of [1250,1350)).
std::vector<Pair> reads(const std::string& g, const std::vector<size_t>& errors,
                        size_t holeLeftEnd = kHoleLeftEnd, size_t holeRightStart = kHoleRightStart,
                        const std::string* mate = nullptr, const Extra* x = nullptr) {
    const Extra none;
    if (!x) x = &none;
    std::vector<Pair> out;
    auto clear = [&](size_t a, size_t b) { return b <= holeLeftEnd || a >= holeRightStart; };
    for (size_t p = 0; p + 300 <= g.size(); p += 10) {
        if (!clear(p, p + 100) || !clear(p + 200, p + 300)) continue;
        out.push_back({g.substr(p, 100), rc(g.substr(p + 200, 100))});
    }
    std::string cross = g.substr(x->crossFrom, x->crossLen);
    for (size_t e : errors) cross = mutate(cross, e - x->crossFrom);
    out.push_back({cross, mate ? *mate : rc(g.substr(1250, 100))});
    out.insert(out.end(), x->pairs.begin(), x->pairs.end());
    return out;
}

std::string closeOne(const std::string& g, const std::vector<size_t>& errors, bool floor1,
                     size_t holeLeftEnd = kHoleLeftEnd, size_t holeRightStart = kHoleRightStart,
                     const std::string* mate = nullptr, const std::vector<size_t>& contigSubs = {},
                     const Extra* x = nullptr) {
    if (floor1) setenv("TESSERACT_GAPFILL_FLOOR1", "1", 1);
    else unsetenv("TESSERACT_GAPFILL_FLOOR1");
    if (x && x->multiK) setenv("TESSERACT_GAPFILL_MULTIK", "1", 1);
    else unsetenv("TESSERACT_GAPFILL_MULTIK");
    const ts::SequenceStore st = store(reads(g, errors, holeLeftEnd, holeRightStart, mate, x));
    std::string left = g.substr(0, kGapStart);
    for (size_t p : contigSubs) left = mutate(left, p);
    std::vector<std::string> contigs{left + std::string(kGapLen, 'N') + g.substr(kGapStart + kGapLen)};
    ts::closeGaps(contigs, st, 1, 31, 300);
    unsetenv("TESSERACT_GAPFILL_FLOOR1");
    unsetenv("TESSERACT_GAPFILL_MULTIK");
    return contigs[0];
}

bool hasN(const std::string& s) { return s.find('N') != std::string::npos; }
}  // namespace

int main() {
    const std::string G = dna(2400, 4242);

    const std::string v1 = closeOne(G, {}, true);
    check(v1 == G, "V1: a correct crossing read closes the gap at floor 1 with the genome's bases");

    const std::string v2 = closeOne(G, {1025}, true);
    check(v2.find(mutate(G, 1025).substr(1005, 41)) == std::string::npos,
          "V2: the crossing read's error is not written into the contig");
    check(hasN(v2) && v2.size() == G.size(),
          "V2: the fill is withheld and the gap stays open at its length");

    const std::string v3 = closeOne(G, {1022, 1031}, true);
    check(hasN(v3) && v3.size() == G.size(), "V3: two errors 9 bases apart: the fill is withheld");

    const std::string v4 = closeOne(G, {1025}, false);
    check(hasN(v4) && v4.size() == G.size(), "V4: without the flag no floor reaches the gap");

    const std::string v5 = closeOne(G, {1060}, true);
    check(v5 == G, "V5: an error the walk never uses does not stop a correct fill");

    // Wide hole: no tiled read covers [1015,1025).
    constexpr size_t kWideLeftEnd = 1015, kWideRightStart = 1025;
    const std::string elsewhere = dna(100, 777);  // the paralog read's mate lies at the other copy
    const std::string v6 = closeOne(G, {960, 975, 1020, 1075, 1090}, true, kWideLeftEnd, kWideRightStart,
                                    &elsewhere);
    check(v6.find(mutate(G, 1020).substr(1000, 40)) == std::string::npos,
          "V6: the paralog's base at 1020 is not written into the contig");
    check(hasN(v6) && v6.size() == G.size(), "V6: the fill is withheld and the gap stays open");

    const std::string v7 = closeOne(G, {960, 1075}, true, kWideLeftEnd, kWideRightStart);
    check(v7 == G, "V7: a crossing read with two flank errors still closes the gap correctly");

    const std::string v8 = closeOne(G, {955, 962, 985, 993, 1075, 1090}, true, kHoleLeftEnd, kHoleRightStart,
                                    &elsewhere, {985, 993});
    check(v8 == G, "V8: a paralog tip in the seed k-mer is not kept; the back-off re-spells it correctly");

    // V9: degraded tails. Two pairs, read 1 = genome [900,1050) with the same 8 substitutions.
    {
        Extra x;
        std::string noisy = G.substr(900, 150);
        for (size_t e : {1004, 1008, 1012, 1016, 1020, 1024, 1028, 1032}) noisy = mutate(noisy, e - 900);
        x.pairs.push_back({noisy, rc(G.substr(1150, 100))});
        x.pairs.push_back({noisy, rc(G.substr(1160, 100))});
        const std::string v9 = closeOne(G, {}, true, kWideLeftEnd, kWideRightStart, nullptr, {}, &x);
        check(v9 == G, "V9: degraded read tails do not outvote the one clean crossing read");
    }

    // V10: a correct crossing read that reaches no outer flank by 20 bases.
    {
        Extra x;
        x.crossFrom = 975;
        x.crossLen = 100;
        const std::string v10 = closeOne(G, {}, true, kWideLeftEnd, kWideRightStart, nullptr, {}, &x);
        check(v10 == G, "V10: a clean unanchored crossing read may spell the hole");
    }

    // V11: anchored reads outvote the fill; a clean unanchored read agreeing with it cannot undo that.
    {
        Extra x;
        x.pairs.push_back({G.substr(880, 150), rc(G.substr(1130, 100))});
        x.pairs.push_back({G.substr(881, 150), rc(G.substr(1140, 100))});
        x.pairs.push_back({mutate(G, 1020).substr(1000, 60), rc(G.substr(1200, 100))});
        const std::string v11 = closeOne(G, {1020}, true, kWideLeftEnd, kWideRightStart, nullptr, {}, &x);
        check(v11.find(mutate(G, 1020).substr(1000, 40)) == std::string::npos,
              "V11: the outvoted base at 1020 is not written");
        check(hasN(v11) && v11.size() == G.size(), "V11: the fill is withheld and the gap stays open");
    }

    // V12/V13: two reads overlapping by 27 bases inside the hole; only a word shorter than 28 joins them.
    {
        Extra x;
        x.crossFrom = 930;
        x.crossLen = 100;
        x.pairs.push_back({G.substr(1003, 100), rc(G.substr(1250, 100))});
        const std::string v12 = closeOne(G, {}, true, kWideLeftEnd, kWideRightStart, nullptr, {}, &x);
        check(hasN(v12) && v12.size() == G.size(), "V12: a 27-base read overlap is no 31-mer path: gap stays open");
        x.multiK = true;
        const std::string v13 = closeOne(G, {}, true, kWideLeftEnd, kWideRightStart, nullptr, {}, &x);
        check(v13 == G, "V13: the 25-word retry closes it with the genome's bases");
    }

    std::printf("test_gapfill_floor1_vote: %d checks, %d failures\n", checks, failures);
    return failures == 0 ? 0 : 1;
}
