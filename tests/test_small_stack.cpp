// The gap filler on threads with little stack. A new thread has 512 KiB on a Mac (8 MiB on Linux). The search through a
// gap went one level deeper with every base and took 416 bytes there, so a gap of 1,300 bases ended the run without a
// message. Its path lies in ordinary memory now. The gaps here have 2,400 bases, and Linux gets the threads of a Mac.
#ifdef __linux__
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#endif
#include <pthread.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "gapfill.h"
#include "gapfill_thread.h"
#include "kmer.h"
#include "seqio.h"
#include "test_env.h"

namespace {
int checks = 0, failures = 0;
void check(bool ok, const char* what) {
    ++checks;
    if (!ok) { ++failures; std::fprintf(stderr, "FAIL: %s\n", what); }
}
std::string rc(const std::string& s) {
    std::string out;
    for (auto i = s.rbegin(); i != s.rend(); ++i) out += "TGCA"[ts::baseCode(*i)];
    return out;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
#ifdef __GLIBC__
    pthread_attr_t a;
    pthread_attr_init(&a);
    check(pthread_attr_setstacksize(&a, 512 * 1024) == 0 && pthread_setattr_default_np(&a) == 0, "threads get 512 KiB");
#endif
    std::mt19937 draw(5);
    std::string g(12000, 'A');
    for (char& b : g) b = "ACGT"[draw() % 4];

    // fragments of 3,000 bases, one from every fifth base
    const auto dir = std::filesystem::temp_directory_path() / ("tesseract-small-stack-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    {
        std::ofstream f(dir / "1.fa"), s(dir / "2.fa");
        for (size_t p = 0; p + 3000 <= g.size(); p += 5) {
            f << ">" << p << "\n" << g.substr(p, 100) << "\n";
            s << ">" << p << "\n" << rc(g.substr(p + 2900, 100)) << "\n";
        }
    }
    ts::SequenceStore reads;
    ts::Library lib;
    lib.r1 = (dir / "1.fa").string();
    lib.r2 = (dir / "2.fa").string();
    std::string error;
    check(reads.load({lib}, 1, error), "reads load");
    std::filesystem::remove_all(dir);

    std::vector<std::string> contigs{g.substr(0, 3000) + std::string(2400, 'N') + g.substr(5400, 1200) + std::string(2400, 'N') + g.substr(9000)};
    ts::closeGaps(contigs, reads, 2, 31, 3000);
    check(contigs[0] == g, "two gaps of 2,400 bases are filled with the right sequence");

    // the search with read-length words
    ts::gapthread::Counts kmers, words;
    ts::gapthread::addSequence(kmers, g, 31, false);
    ts::gapthread::addSequence(words, g, 61, false);
    ts::gapthread::Search found;
    std::thread t([&] { found = ts::gapthread::threadWalk(kmers, words, 31, 61, g.substr(0, 500), g.substr(11000), 11000, 1, 1, 200000, 24); });
    t.join();
    check(found.solutions.size() == 1, "one way over 10,500 bases");

    std::printf("small stack: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
