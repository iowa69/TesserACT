// Component test for TESSERACT_GAPFILL_OVERLAP: a pair-linked scaffold gap whose two sides overlap
// with a few edits is joined on the overlap, each disagreement spelled as the reads spell it.
//
// Fixture: a 3000-base genome; contig A = [0,1500), contig B = [1420,3000) (an 80-base overlap),
// scaffolded as A + 100 N + B. Reads tile the genome every 7 bases (100-base reads, 300-base
// fragments), so every true 21-mer is read-backed.
//   O1  B carries a 1-base deletion 30 bases into the overlap (genome 1450)  -> joined, == genome
//   O2  O1 without the flag                                               -> gap stays open
//   O3  A carries a substitution 20 bases before its end (genome 1480)      -> joined, == genome
//   O5  an exact 30-base overlap (A = [0,1500), B = [1470,3000))         -> joined, == genome
//   O4  the right side is unrelated sequence no read covers (nothing to walk, no overlap) -> unchanged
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
int checks = 0, failures = 0;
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
ts::SequenceStore store(const std::string& g) {
    const auto dir = std::filesystem::temp_directory_path() / ("tesseract-ovl-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    const auto first = dir / "r1.fa", second = dir / "r2.fa";
    {
        std::ofstream f(first), s(second);
        size_t i = 0;
        for (size_t p = 0; p + 300 <= g.size(); p += 7, ++i) {
            f << ">" << i << "\n" << g.substr(p, 100) << "\n";
            s << ">" << i << "\n" << rc(g.substr(p + 200, 100)) << "\n";
        }
    }
    ts::SequenceStore st;
    ts::Library lib;
    lib.r1 = first.string();
    lib.r2 = second.string();
    std::string error;
    if (!st.load({lib}, 1, error)) { std::fprintf(stderr, "load failed: %s\n", error.c_str()); std::exit(2); }
    std::filesystem::remove_all(dir);
    return st;
}
std::string run(const ts::SequenceStore& st, const std::string& scaffold, bool on) {
    // The other low-depth paths are pinned off (on by default since 1.7.0) so only the join is tested.
    setenv("TESSERACT_GAPFILL_FLOOR1", "0", 1);
    setenv("TESSERACT_GAPFILL_MULTIK", "0", 1);
    setenv("TESSERACT_GAPFILL_BACKOFF_UNSPANNED", "0", 1);
    setenv("TESSERACT_GAPFILL_OVERLAP", on ? "1" : "0", 1);
    std::vector<std::string> contigs{scaffold};
    ts::closeGaps(contigs, st, 1, 31, 300);
    unsetenv("TESSERACT_GAPFILL_OVERLAP");
    return contigs[0];
}
}  // namespace

int main() {
    const std::string G = dna(3000, 9091);
    const ts::SequenceStore st = store(G);
    const std::string N(100, 'N');
    std::string A = G.substr(0, 1500), B = G.substr(1420);

    std::string Bdel = B;
    Bdel.erase(1450 - 1420, 1);
    const std::string o1 = run(st, A + N + Bdel, true);
    check(o1 == G, "O1: a 1-base deletion inside an 80-base overlap is joined to the genome's sequence");
    const std::string o2 = run(st, A + N + Bdel, false);
    check(o2 == A + N + Bdel, "O2: without the flag the gap is left as it was");

    std::string Asub = A;
    Asub[1480] = Asub[1480] == 'A' ? 'C' : 'A';
    const std::string o3 = run(st, Asub + N + B, true);
    check(o3 == G, "O3: a substitution in the left side's overlap takes the right side's (read-backed) base");

    const std::string far = G.substr(0, 1500) + N + dna(1500, 777);
    const std::string o4 = run(st, far, true);
    check(o4 == far, "O4: two sides that do not overlap are not joined");

    const std::string o5 = run(st, G.substr(0, 1500) + N + G.substr(1470), true);
    check(o5 == G, "O5: an exact 30-base overlap is joined");

    std::printf("test_gapfill_overlap: %d checks, %d failures\n", checks, failures);
    return failures == 0 ? 0 : 1;
}
