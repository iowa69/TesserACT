// short_pieces.h: which graph pieces are written behind the contigs.
#include "short_pieces.h"

#include <cstdio>
#include <random>

static int checks = 0, failed = 0;
static void check(bool ok, const char* what) { ++checks; if (!ok) { ++failed; std::printf("  FAIL %s\n", what); } }

static std::string dna(std::mt19937& g, size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[g() % 4]; return s; }
static std::string turned(std::string s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return r;
}

int main() {
    using ts::shortpieces::missing;
    std::mt19937 g(7);
    const std::string contig = dna(g, 5000), other = dna(g, 3000), fresh = dna(g, 180), fresh2 = dna(g, 140);
    const std::vector<std::string> records = {contig, other};
    const std::vector<char> none;
    check(missing(records, {}, none).empty(), "no pieces");
    check(missing(records, {contig.substr(700, 200)}, none).empty(), "a piece the contig holds");
    check(missing(records, {turned(contig.substr(700, 200))}, none).empty(), "the same on the other strand");
    check(missing(records, {contig.substr(4900) + other.substr(0, 100)}, none).empty(), "only the seam of two contigs is new");
    check(missing(records, {fresh}, none) == std::vector<size_t>{0}, "a piece no contig holds");
    std::string variant = contig.substr(2000, 200);
    variant[100] = variant[100] == 'A' ? 'C' : 'A';
    check(missing(records, {variant}, none) == std::vector<size_t>{0}, "one other base in the middle: a second version of a repeat");
    std::string lower = contig;
    for (size_t i = 900; i < 1000; ++i) lower[i] = static_cast<char>(lower[i] | 32);
    check(missing({lower}, {contig.substr(800, 200)}, none).empty(), "lower case is the same base");
    check(missing(records, {fresh, turned(fresh)}, none).size() == 1, "one piece and its other strand are written once");
    check(missing(records, {fresh.substr(20, 100), fresh}, none) == std::vector<size_t>{1}, "the longer one is written, the part of it is not");
    check(missing(records, {fresh2, fresh}, none) == (std::vector<size_t>{1, 0}), "longest first");
    check(missing(records, {fresh, fresh2}, {1, 0}) == std::vector<size_t>{1}, "a piece that a contig walks through is left out");
    check(missing(records, {fresh.substr(0, 30)}, none).empty(), "shorter than a word");
    std::string gap = contig; gap[2500] = 'N';
    check(missing({gap}, {contig.substr(2400, 200)}, none) == std::vector<size_t>{0}, "an N shows no base");
    // nothing up to the size of a word is lost: every word of every piece is in a record or in a written piece, or beside a seam
    std::vector<std::string> many;
    for (int i = 0; i < 60; ++i) many.push_back(i % 3 ? dna(g, 130 + g() % 100) : contig.substr(g() % 4500, 150));
    const auto pick = missing(records, many, none);
    check(pick.size() == 40, "forty new ones among sixty");
    // records of one molecule: written behind the contigs, in small letters, when no record shows them
    {
        ts::shortpieces::Lone lone;
        check(!lone.holds(fresh), "nothing taken, nothing held");
        lone.add(fresh, 1.5);
        lone.add(contig.substr(300, 250), 1);          // a contig shows it already
        lone.add("", 1);
        check(lone.text.size() == 2 && lone.depth.size() == 2 && lone.depth[0] == 1.5, "an empty record is no piece");
        check(lone.holds(fresh) && !lone.holds(fresh2), "a piece is known by its text");
        check(missing(records, lone.text, none) == std::vector<size_t>{0}, "what a contig shows is not written again");
        check(ts::shortpieces::small("ACGTNacgt") == "acgtNacgt", "one molecule shows it: small letters, and N stays N");
    }
    std::printf("test_short_pieces: %d/%d checks failed\n", failed, checks);
    return failed ? 1 : 0;
}
