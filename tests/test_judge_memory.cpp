// The memory of a judgement on a thin metagenome: most letters stand on one or two reads, nearly every column has to be judged, and what is held
// for one of them decides whether a sample of 300 million letters fits into a computer.
#include "base_certainty.h"
#include "steady_draws.h"
#include "test_env.h"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <random>
#include <string>
#include <vector>
#include <unistd.h>
#include <zlib.h>

// Every piece of memory taken with `new` is counted; its size stands in front of it.
static std::atomic<long long> live{0}, most{0};
static void* take(std::size_t n) {
    auto* p = static_cast<char*>(std::malloc(n + 16));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const long long now = live += static_cast<long long>(n);
    for (long long m = most; now > m && !most.compare_exchange_weak(m, now);) {}
    return p + 16;
}
static void give(void* p) noexcept {
    if (!p) return;
    char* q = static_cast<char*>(p) - 16;
    live -= static_cast<long long>(*reinterpret_cast<std::size_t*>(q));
    std::free(q);
}
void* operator new(std::size_t n) { return take(n); }
void* operator new[](std::size_t n) { return take(n); }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }

using namespace ts::certainty;

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    ::setenv("TESSERACT_LEAN", "1", 1);           // the judge that saves memory: --meta only
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/judge_memory_XXXXXX";
    if (!mkdtemp(&dir[0])) { std::printf("FAIL temporary directory\n"); return 1; }
    const std::string path = dir + "/1.fq.gz";
    std::mt19937 g(77);
    draws::uniform_real_distribution<double> u(0, 1);
    std::vector<std::string> genomes(40);
    for (auto& s : genomes) for (int i = 0; i < 25000; ++i) s += "ACGT"[g() % 4];
    std::vector<std::string> text;
    for (const auto& s : genomes) text.push_back(std::string(s.size(), 'N'));
    gzFile f = gzopen(path.c_str(), "wb1");
    for (int i = 0; i < 12000; ++i) {                                    // 1.8 reads deep
        const size_t c = g() % genomes.size(), from = g() % (genomes[c].size() - 150);
        std::string seq = genomes[c].substr(from, 150), qual(150, 'F');
        for (size_t j = 0; j < 150; ++j) {
            if (u(g) < 0.02) qual[j] = '/';
            if (u(g) < (qual[j] == '/' ? 0.1 : 1e-3)) seq[j] = "ACGT"[g() % 4];
            if (text[c][from + j] == 'N') text[c][from + j] = seq[j];
        }
        gzprintf(f, "@t%d\n%s\n+\n%s\n", i, seq.c_str(), qual.c_str());
    }
    gzclose(f);
    size_t letters = 0;
    for (size_t c = 0; c < text.size(); ++c) for (size_t p = 0; p < text[c].size(); ++p) { if (text[c][p] == 'N') text[c][p] = genomes[c][p]; ++letters; }
    for (const char* name : {"TESSERACT_THIN_LETTERS", "TESSERACT_BEST_LETTER", "TESSERACT_LETTER_TRUST", "TESSERACT_LONE_JUDGED"}) ::setenv(name, "1", 1);
    ::setenv("TESSERACT_SMALL_LETTERS", "2", 1);                          // --meta
    const std::vector<Library> library(1, Library{path, "", false});
    std::vector<Site> sites, better;
    const auto judged = [&](size_t room) {
        holdCalls(room);
        sites = std::vector<Site>();
        better = std::vector<Site>();
        const long long before = live;
        most = before;
        const Stats st = run(text, library, 2, 1, sites, nullptr, nullptr, &better);
        holdCalls(0);
        std::printf("  %zu letters, %zu asked, %zu listed; at most %.0f bytes for one that is asked, %.0f stay in the list\n", letters, st.judged, sites.size(), static_cast<double>(most - before) / static_cast<double>(st.judged),
                    static_cast<double>(live - before) / static_cast<double>(sites.size()));
        return std::make_pair(st, static_cast<double>(most - before) / static_cast<double>(st.judged));
    };
    const auto once = judged(0);
    const std::vector<Site> all = sites;
    expect(once.first.judged > letters / 2 && all.size() > letters / 4, "a thin sample: most letters have to be judged");
    expect(sizeof(Site) <= 72, "a row of the table takes " + std::to_string(sizeof(Site)) + " bytes");
    expect(once.second < 130, "a letter that has to be judged takes " + std::to_string(once.second) + " bytes");        // 1.9.3a0: 224
    for (const size_t room : {size_t{1} << 16, size_t{1} << 18}) {
        const auto parts = judged(room);
        bool same = sites.size() == all.size() && parts.first.expectedWrong == once.first.expectedWrong && parts.first.lone == once.first.lone && parts.first.masked == once.first.masked;
        for (size_t i = 0; same && i < all.size(); ++i)
            same = all[i].record == sites[i].record && all[i].position == sites[i].position && all[i].action == sites[i].action && all[i].best == sites[i].best && all[i].wrong == sites[i].wrong && all[i].chance == sites[i].chance && all[i].fragments == sites[i].fragments;
        expect(same, "room for " + std::to_string(room) + " bytes of calls: the same answer");
    }
    {   // 30,000 reads over every letter of a small plasmid, all from one strand: every letter has to be judged, and a thousand of them have 30 million calls
        std::string plasmid, line;
        for (int i = 0; i < 1000; ++i) plasmid += "ACGT"[g() % 4];
        f = gzopen(path.c_str(), "wb1");
        for (int i = 0; i < 235000; ++i) {
            line = plasmid.substr(g() % (plasmid.size() - 150 + 1), 150);
            if (g() % 8 == 0) line[g() % 150] = "ACGT"[g() % 4];
            gzprintf(f, "@d%d\n%s\n+\n%s\n", i, line.c_str(), std::string(150, 'F').c_str());
        }
        gzclose(f);
        const double calls = 235000.0 * 150;
        const long long before = live;
        most = before;
        const Stats st = run({plasmid}, library, 2, 1, sites);
        const double each = static_cast<double>(most - before) / calls;
        std::printf("  %zu letters asked with %.0f calls each: at most %.1f bytes for a call\n", st.judged, calls / 1000, each);
        expect(st.judged > 500, "one strand only: the letters have to be judged");
        expect(each < 4, "the calls of a thousand very deep letters are never all put in order at once: " + std::to_string(each) + " bytes for each");
    }
    std::remove(path.c_str());
    ::rmdir(dir.c_str());
    std::printf("%s: %d checks, %d failures\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
