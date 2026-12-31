// The letters of bridges, found in the records before the contigs are written (src/weak_letters.h).
#include "test_env.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "weak_letters.h"

using namespace ts;

static int checks = 0, failures = 0;
static void expect(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; std::fprintf(stderr, "FAILED: %s\n", what.c_str()); } }

int main() {
    testenv::clearTesseractEnv();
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

    // --uncertain-letters N: the contigs as the last step would show them, their weak ends in lower case. Every small letter has its place in the records, also one of a contig
    // that stands there the other way round. What no record holds is told as a place of the contig, and so is the very end of a contig that is turned: applyMask() does not find it either.
    const auto turned = [](std::string s) { std::reverse(s.begin(), s.end()); for (char& c : s) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A'; return s; };
    const auto lowered = [](std::string s, size_t a, size_t b) { for (size_t i = a; i < b; ++i) s[i] = static_cast<char>(std::tolower(s[i])); return s; };
    piece.seq = text.substr(1010, 4000);
    EmitPiece other, strange;
    other.scaffold = 1; other.objBegin = 5100; other.objEnd = 5900; other.seq = turned(text.substr(5100, 800));
    strange.scaffold = 0; strange.seq = text.substr(100, 400);
    const std::vector<EmitPiece> all{dropped, piece, other, strange};
    const weakletters::Hidden h = weakletters::hidden(all, {2, 1, 3}, records, {j}, {lowered(lowered(other.seq, 0, 1), 40, 42), lowered(piece.seq, 3998, 4000), lowered(strange.seq, 7, 8)}, 1);
    at.clear();
    for (const certainty::WeakLetter& w : h.letters) at.push_back(w.position);
    std::sort(at.begin(), at.end());
    expect(at == std::vector<size_t>({2998, 2999, 3002, 3003, 3015, 5008, 5009, 5858, 5859}), "the bridge, the weak end of a contig, and that of one that is turned: " + std::to_string(at.size()));
    expect(h.beside == std::vector<std::pair<size_t, size_t>>({{0, 0}, {2, 7}}), "letters that applyMask() would not find");

    // Their sites: what the judge calls certain is small there, an N stays what it is, and so does a letter that is small already.
    certainty::Site sure = open, low = open;
    sure.position = 5009; sure.written = sure.best = text[5009]; sure.placeholder = false; sure.closed = true; sure.action = certainty::Action::Keep; sure.fragments = 4;
    low.position = 5859; low.written = low.best = text[5859]; low.placeholder = false; low.fragments = 1; low.forWritten = low.forBest = 1;
    open.position = 3015;
    std::vector<certainty::Site> sites{open, sure, low};
    certainty::addWeak(sites, records, h.letters, certainty::SecondLook());
    expect(sites.size() == 9 && std::is_sorted(sites.begin(), sites.end(), [](const certainty::Site& a, const certainty::Site& b) { return a.position < b.position; }), "a site for each, in order");
    std::string shown = text, hiddenText = text;
    std::vector<std::string> rows, hiddenRows;
    size_t small = 0, hid = 0;
    const size_t n = certainty::applyMask(shown, "c", records, sites, 1, 0, &rows, 2, &small), m = certainty::applyMask(hiddenText, "c", records, sites, 1, 0, &hiddenRows, certainty::kAllN, &hid);
    expect(n == 1 && small == 8 && m == 9 && hid == 8 && shown[3015] == 'N' && shown[5009] == std::tolower(text[5009]) && std::count(hiddenText.begin(), hiddenText.end(), 'N') == 9, "small for the default, N with the option");

    // Whatever a site says: with the option a file holds the same letters, an N for each small one, and the same rows, but that those of small letters say "masked".
    const auto fields = [](const std::string& r) { std::vector<std::string> v(1); for (const char c : r) { if (c == '\t') v.emplace_back(); else v.back() += c; } return v; };
    size_t seen[5] = {0, 0, 0, 0, 0};
    for (int round = 0; round < 400; ++round) {
        std::vector<certainty::Site> many;
        for (size_t p = g() % 3; p < 60; p += 1 + g() % 4) {
            certainty::Site s;
            s.record = 1; s.position = static_cast<uint32_t>(p);
            s.written = s.best = text[p];
            if (g() % 3 == 0) s.best = "ACGT"[g() % 4];
            s.action = static_cast<certainty::Action>(g() % 5);
            s.fragments = g() % 4; s.forWritten = s.fragments ? g() % (s.fragments + 1) : 0; s.forBest = s.fragments - s.forWritten; s.agree = s.forBest;
            s.wrong = 0.01 * (1 + g() % 98);
            if (s.fragments && g() % 2) { s.chance = {0.1f, 0.1f, 0.1f, 0.1f}; s.chance[std::string("ACGT").find(s.best)] = 0.7f; }
            switch (g() % 12) { case 0: s.weak = 'b'; break; case 1: s.otherGenome = "ACGTN"[g() % 5]; break; case 2: s.settled = true; break; case 3: s.replaced = true; break; case 4: s.closed = true; break;
                                case 5: s.placeholder = true; break; case 6: s.oneMolecule = true; break; case 7: s.again = true; break; case 8: s.bothReal = true; break; default: break; }
            many.push_back(s);
        }
        std::string one = text.substr(0, 60), two = one;
        std::vector<std::string> r1, r2;
        const size_t before = certainty::applyMask(one, "c", records, many, 1, 0, &r1, 2), after = certainty::applyMask(two, "c", records, many, 1, 0, &r2, certainty::kAllN);
        std::string want = one;
        size_t less = 0;
        for (char& c : want) if (c >= 'a' && c <= 'z') { c = 'N'; ++less; }
        bool fine = two == want && after == before + less && r1.size() == r2.size();
        for (size_t i = 0; i < r1.size() && fine; ++i) {
            const std::vector<std::string> x = fields(r1[i]), y = fields(r2[i]);
            const char c = one[std::stoul(x[1])];
            const bool wasSmall = c >= 'a' && c <= 'z';
            ++seen[wasSmall ? (x[2] == "strain" ? 1 : 0) : c == 'N' ? 2 : 3];
            fine = x.size() == y.size() && x[1] == y[1] && y[2] == (wasSmall && x[2] != "strain" ? "masked" : x[2]);
            for (size_t f = 3; f < x.size() && fine; ++f) fine = x[f] == y[f];
        }
        if (!fine) { expect(false, "drawn sites, round " + std::to_string(round)); std::fprintf(stderr, "  %s\n  %s\n", one.c_str(), two.c_str()); for (size_t i = 0; i < r1.size() && i < r2.size(); ++i) if (r1[i] != r2[i]) std::fprintf(stderr, "  %s | %s\n", r1[i].c_str(), r2[i].c_str()); break; }
        ++checks;
    }
    expect(seen[0] > 1000 && seen[1] > 20 && seen[2] > 100 && seen[3] > 100, "small letters, those of two genomes, N and capitals were drawn: " + std::to_string(seen[0]) + " " + std::to_string(seen[1]) + " " + std::to_string(seen[2]) + " " + std::to_string(seen[3]));
    expect(certainty::fileLetters() == 0 && !certainty::allN(), "off");
    ::setenv("TESSERACT_ALL_N", "1", 1);
    expect(!certainty::allN(), "not without small letters");
    ::setenv("TESSERACT_SMALL_LETTERS", "2", 1);
    expect(certainty::allN() && certainty::fileLetters() == certainty::kAllN && certainty::smallLetters() == 2, "on: the steps see small letters, the files hold N");
    ::unsetenv("TESSERACT_ALL_N"); ::unsetenv("TESSERACT_SMALL_LETTERS");
    std::printf("weak letters: %d checks, %d failures\n", checks, failures);
    return failures != 0;
}
