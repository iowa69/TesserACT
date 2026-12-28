// The worker threads of src/worker_pool.h: all the work is done, what a worker throws reaches the caller when all have ended, and a
// machine that grants no thread gets the same results from the calling one -- also where readers and workers wait for each other.
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <new>
#include <string>
#include <vector>

#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

#include "base_certainty.h"
#include "p2_readpass.h"
#include "test_env.h"
#include "worker_pool.h"

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (ok) return;
    ++failures;
    std::fprintf(stderr, "FAIL: %s\n", what.c_str());
}

std::string file;     // reads of 100 bases
constexpr size_t kReads = 60000;
uint64_t words = 0;   // counted by the first read pass

void pools(const std::string& how) {
    std::vector<int> done(1000, 0);
    {
        ts::WorkerPool pool;
        pool.reserve(4);
        for (size_t t = 0; t < 4; ++t) pool.emplace_back([&](size_t from) { for (size_t i = from; i < done.size(); i += 4) ++done[i]; }, t);
        for (auto& t : pool) t.join();
    }
    check(done == std::vector<int>(1000, 1), how + "every share is done once");

    std::atomic<int> ended{0};
    std::string caught;
    try {
        ts::WorkerPool pool;
        for (int t = 0; t < 4; ++t) pool.emplace_back([&, t] { ++ended; if (t == 1) throw std::bad_alloc(); });
        for (auto& t : pool) t.join();
        caught = "nothing";
    } catch (const std::bad_alloc&) { caught = "bad_alloc"; }
    check(caught == "bad_alloc" && ended == 4, how + "what a worker throws reaches the caller, " + caught);

    int total = 0;
    ts::WorkerPool pool;
    pool.emplace_back([](int& to) { to = 7; }, std::ref(total));
    pool.join();
    check(total == 7, how + "a reference is handed on");
}

void readers(const std::string& how) {
    for (const int threads : {1, 3}) {
        ts::p2::ShardedCountTable table;
        ts::p2::ReadPassSinks sinks;
        sinks.sampled = &table;
        ts::p2::ReadPassStats st;
        const bool fine = ts::p2::runReadPass({file, file, file}, threads, sinks, st);
        check(fine && st.reads == 3 * kReads && st.bases == 300 * kReads, how + "read pass: " + std::to_string(st.reads) + " reads");
        uint64_t sum = 0;
        table.forEach([&](uint64_t, uint32_t c, uint16_t) { sum += c; });
        if (words == 0) words = sum;
        check(sum == words && sum > 0, how + "read pass: " + std::to_string(sum) + " words counted, " + std::to_string(words) + " before");
        std::atomic<size_t> pairs{0};
        const bool read = ts::certainty::eachPair({{file, file, false}}, threads, 0, [&](size_t, const ts::certainty::Read& a, const ts::certainty::Read& b, int) {
            pairs += a.seq.size() == 100 && a.seq == b.seq;
        });
        check(read && pairs == kReads, how + "pairs of two files: " + std::to_string(pairs));
        bool said = false;
        try {
            ts::certainty::eachPair({{file, file, false}}, threads, 0, [&](size_t p, const ts::certainty::Read&, const ts::certainty::Read&, int) { if (p == kReads / 2) throw std::bad_alloc(); });
        } catch (const std::bad_alloc&) { said = true; }
        check(said, how + "no memory for a pair reaches the caller");
    }
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/worker_pool_XXXXXX";
    if (!mkdtemp(&dir[0])) { std::perror("mkdtemp"); return 2; }
    file = dir + "/reads.fq";
    {
        std::ofstream f(file);
        uint64_t x = 1;
        for (size_t i = 0; i < kReads; ++i) {
            std::string s(100, 'A');
            for (char& c : s) { x = x * 6364136223846793005ull + 1442695040888963407ull; c = "ACGT"[x >> 62]; }
            f << "@r" << i << "\n" << s << "\n+\n" << std::string(100, 'I') << "\n";
        }
    }
    pools("");
    readers("");
    std::fflush(nullptr);
    if (const pid_t child = fork(); child == 0) {      // the same without a thread (root is granted them all the same)
        const rlimit none{1, 1};
        checks = failures = 0;
        if (setrlimit(RLIMIT_NPROC, &none) == 0) {
            ts::WorkerPool pool;
            std::fprintf(stderr, "a process limit of 1: %s\n", pool.start([] {}) ? "threads are granted all the same" : "no thread is granted");
            pool.join();
            pools("without threads: ");
            readers("without threads: ");
        }
        std::fflush(nullptr);
        _exit(failures ? 1 : 0);
    } else {
        int status = 1;
        check(child > 0 && waitpid(child, &status, 0) == child && status == 0, "without threads: the same");
    }
    std::remove(file.c_str());
    rmdir(dir.c_str());
    std::printf("test_worker_pool: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
