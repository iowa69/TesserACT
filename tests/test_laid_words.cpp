// Lists of words that lie in a file beside the results: every word comes back, to any number of threads, whatever they had read before, and a file that is not as it was
// written ends the run with a sentence and never gives another word.
#include "laid_words.h"
#include "test_env.h"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include <dirent.h>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

using ts::LaidWords;

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}

std::mt19937_64 g(99);
std::vector<uint64_t> words(size_t n) {
    std::vector<uint64_t> v(n);
    for (uint64_t& w : v) w = g();
    return v;
}

// In a program of its own: how it ended, and what it said.
int apart(const std::function<void()>& what, std::string& said) {
    int tube[2];
    if (::pipe(tube) != 0) return -1;
    std::fflush(nullptr);
    const pid_t child = ::fork();
    if (child == 0) { ::dup2(tube[1], 2); ::close(tube[0]); ::close(tube[1]); what(); std::_Exit(0); }
    ::close(tube[1]);
    char b[4096];
    for (ssize_t n; (n = ::read(tube[0], b, sizeof(b))) > 0;) said.append(b, static_cast<size_t>(n));
    ::close(tube[0]);
    int how = 0;
    ::waitpid(child, &how, 0);
    return how;
}

int theFile(const std::string& folder) {
    int found = -1;
    if (DIR* d = ::opendir("/proc/self/fd")) {
        while (const dirent* e = ::readdir(d)) {
            char to[4096] = {0};
            if (::readlink((std::string("/proc/self/fd/") + e->d_name).c_str(), to, sizeof(to) - 1) > 0 && std::string(to).find(folder + "/.packed_reads_") == 0) found = std::atoi(e->d_name);
        }
        ::closedir(d);
    }
    return found;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const std::string folder = std::filesystem::canonical(std::filesystem::temp_directory_path()).string() + "/laid_words_" + std::to_string(::getpid());
    std::filesystem::create_directories(folder);
    const auto files = [&] { return std::distance(std::filesystem::directory_iterator(folder), std::filesystem::directory_iterator()); };
    {
        const std::vector<uint64_t> a = words(100000), b = words(32768), c = words(65537), none;
        const auto one = LaidWords::lay({&a, &b, &c}, folder), two = LaidWords::lay({&c, &none, &a}, folder);
        expect(one && two && one->bytes() == 8 * (a.size() + b.size() + c.size()) && files() == 0, "two files are laid, and neither has a name");
        if (!one || !two) return 1;
        expect(one->all(0) == a && one->all(1) == b && one->all(2) == c && two->all(0) == c && two->all(1).empty() && two->all(2) == a, "whole lists come back");
        std::atomic<size_t> wrong{0};
        std::vector<std::thread> pool;
        for (size_t t = 0; t < 4; ++t) pool.emplace_back([&, t] {
            for (size_t i = a.size() * t / 4; i < a.size() * (t + 1) / 4; ++i)      // the two of them in turns, and the same list and block of both
                wrong += (one->word(0, i) != a[i]) + (one->word(2, i % c.size()) != c[i % c.size()]) + (i % 1000 == 0 && (two->word(0, i % c.size()) != c[i % c.size()] || two->word(2, i) != a[i]));
        });
        for (std::thread& t : pool) t.join();
        expect(wrong == 0, "four threads read what was written");
        size_t far = 0;
        for (int i = 0; i < 300; ++i) { const size_t p = g() % a.size(); far += one->word(0, p) != a[p]; }
        expect(far == 0, "and in any order");
    }
    {   // a thread that has a block of an earlier file does not take it for one of the next
        size_t wrong = 0;
        for (int i = 0; i < 5; ++i) {
            const std::vector<uint64_t> a = words(10), none;
            const auto x = LaidWords::lay({&a, &none, &none}, folder);
            for (size_t j = 0; x && j < a.size(); ++j) wrong += x->word(0, j) != a[j];
        }
        expect(wrong == 0, "one file after the other");
    }
    const std::vector<uint64_t> a = words(100000), none;
    expect(!LaidWords::lay({&a, &none, &none}, folder + "/nowhere"), "no folder: nothing is laid");
    if (::access("/proc/self/fd", R_OK) == 0) {
        std::string fine, bad, cut;
        const auto run = [&](const std::function<void(int)>& spoil) {
            return [&, spoil] {
                const auto x = LaidWords::lay({&a, &none, &none}, folder);
                const int f = theFile(folder);
                if (!x || f < 0) std::_Exit(78);
                spoil(f);
                for (size_t i = 0; i < a.size(); ++i) if (x->word(0, i) != a[i]) std::_Exit(77);
            };
        };
        const int p = apart(run([](int) {}), fine);
        const int q = apart(run([](int f) { const char x = 0x55; if (::pwrite(f, &x, 1, 300001) != 1) std::_Exit(79); }), bad);
        const int r = apart(run([](int f) { if (::ftruncate(f, 300000) != 0) std::_Exit(79); }), cut);
        expect(WIFEXITED(p) && WEXITSTATUS(p) == 0 && fine.empty(), "a file as it was written: " + fine);
        expect(WIFEXITED(q) && WEXITSTATUS(q) == 1 && bad.find("error: the reads as sequenced") != std::string::npos && bad.find("other bytes") != std::string::npos, "one wrong byte ends the run: " + bad);
        expect(WIFEXITED(r) && WEXITSTATUS(r) == 1 && cut.find("shorter") != std::string::npos, "a file that has lost its end too: " + cut);
    }
    expect(files() == 0, "nothing is left in the folder");
    std::filesystem::remove_all(folder);
    std::printf("%s: %d checks, %d failures\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
