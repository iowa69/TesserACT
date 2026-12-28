// The depth printed beside a sequence (src/label_depth.h).
//
// 1. Reads left out: factor() gives the share DEEP_NORM took from a deep circle, 1 for the chromosome and for
//    a long contig that only holds a stretch of the circle, and does not depend on the threads.
// 2. Carried contigs: carried() is the weight per occurrence, over the words of the sequence.
// 3. With neither, the depth comes back unchanged to the last bit.
#include "label_depth.h"

#include "deep_norm.h"
#include "graph.h"
#include "seqio.h"
#include "test_env.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

namespace {
int checks = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { std::fprintf(stderr, "FAIL: %s\n", what.c_str()); std::exit(1); }
}
std::mt19937 rng(11);
std::string dna(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }

std::string changed(std::string s, size_t every) { for (size_t i = every / 2; i < s.size(); i += every) s[i] = s[i] == 'A' ? 'C' : 'A'; return s; }

void leftOut() {
    testenv::Scratch templ("tesseract-label-depth");
    const char* tmp = mkdtemp(templ);
    check(tmp != nullptr, "temporary directory");
    const std::string r1 = std::string(tmp) + "/r1.fa", r2 = std::string(tmp) + "/r2.fa";
    const int k = 21;
    const std::string circle = dna(1675), ring = circle + circle;
    // The chromosome holds two stretches that resemble the circle: one base in 40 differs, and one in 120.
    const std::string far = changed(circle, 40), near = changed(circle, 120), third = dna(5000), second = dna(6000), chrom = dna(9000) + far + second + near + third;
    std::ofstream a(r1), b(r2);
    size_t n = 0;
    auto pairs = [&](const std::string& from, size_t starts, double depth, size_t length) {
        const size_t count = static_cast<size_t>(depth * static_cast<double>(length) / 200);
        for (size_t i = 0; i < count; ++i) {
            const std::string f = from.substr(rng() % starts, 300);
            a << ">p" << n << "/1\n" << f.substr(0, 100) << '\n';
            b << ">p" << n++ << "/2\n" << ts::reverseComplement(f.substr(200)) << '\n';
        }
    };
    pairs(chrom, chrom.size() - 300, 50, chrom.size());
    pairs(ring, circle.size(), 50 * 42, circle.size());
    a.close(); b.close();
    ts::Library lib; lib.r1 = r1; lib.r2 = r2;
    ts::SequenceStore reads;
    std::string error;
    check(reads.load({lib}, 2, error), "load " + error);
    std::remove(r1.c_str()); std::remove(r2.c_str()); rmdir(tmp);

    ts::KmerTable all;
    for (size_t r = 0; r < reads.size(); ++r)
        ts::forEachKmer(reads, r, k, [&](const ts::Kmer& w, uint32_t) { all.put(w, all.get(w) + 1); });
    ts::DeepNormConfig c; c.sel = 30; c.both = true;
    const double peak = 40;                     // 50x of 100-base reads at k=21
    std::vector<uint32_t> ids;
    const ts::DeepNormStats st = ts::deepNormApply(reads, all, k, 2, peak, c, &ids);
    const double truth = static_cast<double>(st.selectedPairs) / static_cast<double>(st.selectedPairs - st.thinnedPairs);
    check(st.thinnedPairs > 0 && truth > 15, "the circle is thinned " + std::to_string(truth) + " times");

    ts::LabelDepth one, three;
    one.addLeftOut(reads, ids, all, k, peak, 1);
    three.addLeftOut(reads, ids, all, k, peak, 3);
    const std::string open = ring.substr(700, 1675 + 98);     // cut elsewhere, with the overlap a graph piece has
    check(std::fabs(one.factor(open) / truth - 1) < 0.05, "circle: factor " + std::to_string(one.factor(open)) + " for " + std::to_string(truth));
    check(one.factor(ts::reverseComplement(open)) == one.factor(open), "either strand");
    check(one.factor(open) == three.factor(open) && one.words() == three.words(), "thread count");
    check(one(open, 52.0) == 52.0 * one.factor(open), "printed depth");
    check(one.factor(chrom) == 1.0 && one(chrom, 23.7123) == 23.7123, "chromosome unchanged");
    check(one(chrom.substr(0, 9000) + circle.substr(0, 1300) + chrom.substr(9000), 24.5) == 24.5,
          "a long contig with a stretch of the circle keeps its depth");
    // Kept reads give the depth of the graph, all reads the truth. The stretches that resemble the circle lost reads of their own.
    {
        const int K = 66;                       // the long word for reads of 100 bases
        ts::KmerTable every, kept;
        std::vector<char> out(reads.size(), 0);
        for (const uint32_t r : ids) out[r] = 1;
        for (size_t r = 0; r < reads.size(); ++r)
            ts::forEachKmer(reads, r, K, [&](const ts::Kmer& w, uint32_t) { every.put(w, every.get(w) + 1); if (!out[r]) kept.put(w, kept.get(w) + 1); });
        auto mean = [&](const ts::KmerTable& t, const std::string& q) {
            double sum = 0;
            ts::Kmer f = 0, b = 0;
            for (size_t i = 0; i < q.size(); ++i) {
                const int c = ts::baseCode(q[i]);
                f = ts::pushBack(f, c, K); b = ts::pushFrontRc(b, c, K);
                if (i + 1 >= static_cast<size_t>(K)) sum += t.get(f < b ? f : b);
            }
            return sum / static_cast<double>(q.size() - K + 1);
        };
        for (const auto& [name, q] : std::vector<std::pair<std::string, std::string>>{{"circle", open}, {"one base in 40", far}, {"one base in 120", near}}) {
            const double printed = one(q, mean(kept, q)), all66 = mean(every, q);
            check(std::fabs(printed / all66 - 1) < 0.15, name + ": printed " + std::to_string(printed) + ", in all reads " + std::to_string(all66));
        }
    }
    check(std::fabs(one.factor(changed(open, 900)) / truth - 1) < 0.05, "two wrong letters in the circle do not hide it");
    check(one.factor("ACGT") == 1.0 && one.factor("") == 1.0 && one.factor(std::string(50, 'N')) == 1.0, "no word: no change");

    ts::LabelDepth none;
    none.addLeftOut(reads, {}, all, k, peak, 2);
    check(!none.any() && none(open, 52.4321) == 52.4321, "nothing left out: unchanged");
}

void carriedContigs() {
    const int k = 33;
    const std::string x = dna(400), y = dna(400);
    ts::LabelDepth d;
    d.setCarried({x, ts::reverseComplement(x.substr(0, 200))}, k, 4);
    check(std::fabs(d.carried(x) - 4.0 * (368 + 168) / 368) < 1e-9, "weight per occurrence, either strand");
    check(d.carried(y) == 0 && d(y, 11.5) == 11.5, "a new piece carries nothing");
    check(d(x.substr(200), 34.0) == 30.0, "the constant is taken off");
    check(d(x.substr(200), 3.0) == 0.0, "never below 0");
    d.setCarried({y}, k, 4);
    check(d(x, 34.0) == 34.0 && d(y, 34.0) == 30.0, "only the last step counts");
    d.setCarried({y}, k, 0);
    check(!d.any(), "weight 0: nothing carried");
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    leftOut();
    carriedContigs();
    std::printf("test_label_depth: %d checks passed\n", checks);
    return 0;
}
