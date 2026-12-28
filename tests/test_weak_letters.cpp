// The letters of bridges, found in the records before the contigs are written (src/weak_letters.h).
#include "test_env.h"

#include <cctype>
#include <cstdio>
#include <random>

#include "weak_letters.h"

using namespace ts;

static int checks = 0, failures = 0;
static void expect(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; std::fprintf(stderr, "FAILED: %s\n", what.c_str()); } }

int main() {
    std::mt19937 g(5);
    std::string text;
    for (int i = 0; i < 6000; ++i) text += "ACGT"[g() % 4];
    const std::vector<std::string> records{"ACGT", text};
    EmitPiece dropped, piece;
    dropped.scaffold = 1; dropped.seq = text.substr(0, 1000); dropped.drop = 1;
    piece.scaffold = 1; piece.objBegin = 1000; piece.cutFrontSeq = text.substr(1000, 10); piece.seq = text.substr(1010, 4000);
    dsingle::Junction j;                                     // the gap is 3000 .. 3010 of the record
    j.left = text.substr(2940, 60); j.gap = text.substr(3000, 10); j.right = text.substr(3010, 60);
    j.weak.assign(10, 0); j.weak[2] = j.weak[3] = 1;
    j.weakRight.assign(60, 0); j.weakRight[5] = 1;
    j.tipLeft = 2;
    certainty::Site open;
    open.record = 1; open.position = 4000; open.written = text[4000]; open.best = 'N'; open.placeholder = true; open.action = certainty::Action::Mask;
    const weakletters::Found f = weakletters::find({dropped, piece}, records, {open}, {j}, 1);
    std::vector<size_t> at;
    for (const certainty::WeakLetter& w : f.letters) { expect(w.record == 1 && w.why == 'b', "a letter of the record"); at.push_back(w.position); }
    expect(at == std::vector<size_t>({2998, 2999, 3002, 3003, 3015}), "the weak letters of the gap, the one the read contradicts, and the tip: " + std::to_string(at.size()));
    const auto covered = [&](size_t p) { for (const certainty::Stretch& s : f.tips) if (s.record == 1 && p >= s.from && p < s.to) return true; return false; };
    expect(covered(1010) && covered(1210) && !covered(1009) && !covered(1500), "the front of the contig");
    expect(covered(5009) && covered(4810) && !covered(5010) && !covered(4600), "its end");
    expect(covered(2800) && covered(3210) && !covered(2700) && !covered(3300), "both sides of the bridge");
    expect(covered(3800) && covered(4200) && !covered(3700) && !covered(4300), "both sides of an open letter, where the contig may be cut");
    expect(weakletters::find({piece}, records, {}, {}, 1).letters.empty() && weakletters::find({piece}, records, {}, {}, 1).tips.size() == 2, "without a bridge only the ends");
    piece.seq[7] = piece.seq[7] == 'A' ? 'C' : 'A';
    expect(weakletters::find({piece}, records, {}, {j}, 1).tips.empty(), "a contig that is not a part of its record has no place in it");
    std::printf("weak letters: %d checks, %d failures\n", checks, failures);
    return failures != 0;
}
