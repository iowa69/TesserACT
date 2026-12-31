// The reads for the last steps: packed in memory, packed in a file, or the gz files again. Whoever reads them must not see which.
#include "base_certainty.h"
#include "copy_bases.h"
#include "one_place.h"
#include "reads_place.h"
#include "steady_draws.h"
#include "test_env.h"
#include "util.h"

#include <algorithm>
#include <atomic>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include <dirent.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

using namespace ts;
using certainty::HeldPairs;
using certainty::Site;

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}

size_t filesIn(const std::string& folder) {
    size_t n = 0;
    DIR* d = ::opendir(folder.c_str());
    if (!d) return 0;
    while (const dirent* e = ::readdir(d)) n += std::string(e->d_name) != "." && std::string(e->d_name) != "..";
    ::closedir(d);
    return n;
}

std::vector<std::string> pairsOf(const std::vector<certainty::Library>& libraries) {      // as the end solver reads them, one after the other
    std::vector<std::string> all;
    const auto next = oneplace::readPairs(libraries);
    oneplace::Pair p;
    while (next(p)) for (int m = 0; m < 2; ++m) all.push_back(p.seq[m] + "\n" + p.qual[m]);
    return all;
}

bool same(const std::vector<Site>& a, const std::vector<Site>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        const auto all = [](const Site& s) { return std::make_tuple(s.record, s.position, s.wrong, s.fragments, s.forWritten, s.forBest, s.agree, s.chance, s.written, s.best, s.action); };
        if (all(a[i]) != all(b[i])) return false;
    }
    return true;
}

// Packed into files of this folder, as readsplace::begin() does it.
void inFile(std::vector<certainty::Library>& libraries, size_t most, const std::string& folder) {
    for (certainty::Library& l : libraries) if (!l.r2.empty() && !l.packed()) l.held = certainty::HeldPairs::readIntoFile(l.r1, l.r2, most, folder);
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    ::setenv("TESSERACT_LEAN", "1", 1);           // the places of the reads: --meta only
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/held_pairs_XXXXXX";
    if (!mkdtemp(&dir[0])) { std::printf("FAIL temporary directory\n"); return 1; }
    const std::string f1 = dir + "/1.fq.gz", f2 = dir + "/2.fq.gz", out = dir + "/out";
    ::mkdir(out.c_str(), 0700);
    std::mt19937 g(5);
    draws::uniform_real_distribution<double> u(0, 1);
    std::vector<std::string> genomes(6);
    for (auto& s : genomes) for (int i = 0; i < 20000; ++i) s += "ACGT"[g() % 4];
    const auto turned = [](std::string s) {
        std::reverse(s.begin(), s.end());
        for (char& c : s) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c == 'a' ? 't' : c;
        return s;
    };
    const auto write = [&](size_t pairs, bool even) {
        gzFile a = gzopen(f1.c_str(), "wb1"), b = gzopen(f2.c_str(), "wb1");
        for (size_t i = 0; i < pairs; ++i) {
            const std::string& of = genomes[g() % genomes.size()];
            const size_t length = 260 + g() % 100, from = g() % (of.size() - length);
            const std::string piece = of.substr(from, length);
            std::string mate[2] = {piece.substr(0, even ? 150 : 80 + g() % 71), turned(piece).substr(0, even ? 150 : 80 + g() % 71)};
            for (int m = 0; m < 2; ++m) {
                std::string qual(mate[m].size(), 'F');
                for (size_t j = 0; j < qual.size(); ++j) {
                    if (u(g) < 0.05) qual[j] = static_cast<char>(33 + g() % (even ? 4 : 40));
                    if (u(g) < (qual[j] == 'F' ? 1e-3 : 0.05)) mate[m][j] = "ACGTNa"[g() % 6];
                }
                gzprintf(m ? b : a, "@p%zu\n%s\n+\n%s\n", i, mate[m].c_str(), qual.c_str());
            }
        }
        gzclose(a);
        gzclose(b);
    };
    const std::vector<certainty::Library> gz(1, certainty::Library{f1, f2, false});
    for (const bool even : {true, false}) {
        write(5000, even);
        const std::string kind = even ? "reads of one length, " : "reads of many lengths, ";
        std::vector<certainty::Library> memory = gz, file = gz, moved = gz;
        certainty::hold(memory);
        inFile(file, SIZE_MAX, out);
        certainty::hold(moved);
        expect(memory[0].packed() && !memory[0].packed()->inFile() && file[0].packed() && file[0].packed()->inFile(), kind + "kept in memory and in a file");
        expect(filesIn(out) == 0, "the file has no name: nothing stays behind, however the program ends");
        const std::vector<certainty::Library> copy = moved;                    // a step has its own list of the libraries
        expect(moved[0].held->intoFile(out) && copy[0].packed()->inFile() && moved[0].held->intoFile(out), kind + "moved out of the memory, for everybody");
        expect(memory[0].packed()->bytes() == file[0].packed()->bytes() && moved[0].packed()->bytes() == file[0].packed()->bytes() && memory[0].packed()->pairs() == 5000 && file[0].packed()->pairs() == 5000, "the same size");
        const auto plain = pairsOf(gz);
        expect(plain.size() == 10000 && pairsOf(memory) == plain && pairsOf(file) == plain && pairsOf(copy) == plain, kind + "the same pairs in the same order");
        std::vector<Site> first;
        double wrong = 0;
        for (const char* what : {"gz", "memory", "file", "moved"}) for (const int threads : {1, 3, 7}) {
            const auto& from = what[0] == 'g' ? gz : what[0] == 'f' ? file : what[1] == 'e' ? memory : moved;
            certainty::holdCalls(threads == 3 ? size_t{1} << 14 : 0);
            std::vector<Site> sites;
            const certainty::Stats st = certainty::run(genomes, from, threads, 1, sites);
            certainty::holdCalls(0);
            if (first.empty()) { first = sites; wrong = st.expectedWrong; expect(st.idle.empty() && sites.size() > 10, "a judgement to compare"); }
            else expect(same(first, sites) && wrong == st.expectedWrong, kind + "the same judgement, " + what + ", threads " + std::to_string(threads));
        }
        std::vector<std::string> records[4] = {genomes, genomes, genomes, genomes};
        std::vector<copybases::Change> changes[4];
        size_t pairs[4];
        for (int i = 0; i < 4; ++i) pairs[i] = copybases::run(records[i], i == 0 ? gz : i == 1 ? memory : i == 2 ? file : moved, 3, true, changes[i]).pairs;
        expect(pairs[0] == 5000 && pairs[1] == pairs[0] && pairs[2] == pairs[0] && pairs[3] == pairs[0] && records[1] == records[0] && records[2] == records[0] && records[3] == records[0], kind + "the same letters of copies");
        moved[0].held->letGo();
        expect(!copy[0].packed() && pairsOf(copy) == plain, "let go: the files are read again");
        std::atomic<bool> fine{true};                                          // several threads at blocks of one file
        std::vector<std::thread> pool;
        for (int k = 0; k < 6; ++k) pool.emplace_back([&] {
            for (size_t block = 0; block < 3; ++block) {
                size_t i = block * HeldPairs::kBlock * 2;
                file[0].packed()->each(block, std::min(HeldPairs::kBlock, 5000 - block * HeldPairs::kBlock), [&](size_t, const char* text, size_t n) { if (plain[i++] != std::string(text, 2 * n + 1)) fine = false; });
            }
        });
        for (auto& x : pool) x.join();
        expect(fine, "blocks read by several threads at a time");
    }
    {   // what goes wrong
        std::vector<certainty::Library> none = gz, small = gz, full = gz;
        inFile(none, SIZE_MAX, dir + "/no/such/folder");
        expect(!none[0].packed() && pairsOf(none) == pairsOf(gz), "a folder that cannot be written: the gz files are read");
        inFile(small, 100000, out);
        expect(!small[0].packed() && filesIn(out) == 0, "less room on the disk than they need");
        certainty::hold(full);
        ::signal(SIGXFSZ, SIG_IGN);
        rlimit had;
        ::getrlimit(RLIMIT_FSIZE, &had);
        const rlimit little = {500000, had.rlim_max};
        ::setrlimit(RLIMIT_FSIZE, &little);                                    // as a disk that fills up while the file is written
        const bool went = full[0].held->intoFile(out);
        std::vector<certainty::Library> begun = gz;
        inFile(begun, SIZE_MAX, out);
        ::setrlimit(RLIMIT_FSIZE, &had);
        expect(!went && full[0].packed() && !full[0].packed()->inFile() && pairsOf(full) == pairsOf(gz), "a disk that is full on the way: they stay in memory, all of them");
        expect(!begun[0].packed() && pairsOf(begun) == pairsOf(gz) && filesIn(out) == 0, "... or the gz files are read, and no piece of the file stays");
    }
    {   // a program that ends in any way leaves no file; one that a disk kept all the same goes at the next start
        // In a program of its own, which holds the reads in a file and then does `what`: how it ended, and what it said.
        const auto apart = [&](const std::function<void(std::vector<certainty::Library>&)>& what, std::string& said) {
            int tube[2];
            if (::pipe(tube) != 0) return -1;
            std::fflush(stdout);
            const pid_t child = ::fork();
            if (child == 0) {
                ::dup2(tube[1], 2);
                ::close(tube[0]);
                std::vector<certainty::Library> libs = gz;
                inFile(libs, SIZE_MAX, out);
                if (!libs[0].packed()) std::_Exit(77);
                what(libs);
                std::_Exit(0);
            }
            ::close(tube[1]);
            char b[4096];
            for (ssize_t n; (n = ::read(tube[0], b, sizeof(b))) > 0;) said.append(b, static_cast<size_t>(n));
            ::close(tube[0]);
            int how = 0;
            ::waitpid(child, &how, 0);
            return how;
        };
        for (const int by : {SIGKILL, SIGINT, SIGTERM}) {
            std::string said;
            const int how = apart([&](std::vector<certainty::Library>&) { ::signal(by, SIG_DFL); ::raise(by); }, said);      // a shell has its background jobs ignore SIGINT
            expect(WIFSIGNALED(how) && WTERMSIG(how) == by && filesIn(out) == 0, "ended by signal " + std::to_string(by) + ": nothing stays");
        }
        const auto theFile = [] {                                              // of this program; -1 where the system has no such list
            int found = -1;
            if (DIR* d = ::opendir("/proc/self/fd")) {
                while (const dirent* e = ::readdir(d)) {
                    char to[4096];
                    const ssize_t n = ::readlink((std::string("/proc/self/fd/") + e->d_name).c_str(), to, sizeof(to));
                    if (n > 0 && std::string(to, static_cast<size_t>(n)).find("/.packed_reads_") != std::string::npos) found = std::atoi(e->d_name);
                }
                ::closedir(d);
            }
            return found;
        };
        if (::access("/proc/self/fd", R_OK) == 0) {
            const auto readAll = [&](std::vector<certainty::Library>& libs) { std::vector<Site> sites; certainty::run(genomes, libs, 3, 1, sites); };
            std::string fine, bad, cut;
            const int a = apart([&](std::vector<certainty::Library>& libs) { if (theFile() < 0) std::_Exit(78); readAll(libs); }, fine);
            const int b = apart([&](std::vector<certainty::Library>& libs) { const char x = 0x55; if (::pwrite(theFile(), &x, 1, 100001) != 1) std::_Exit(79); readAll(libs); }, bad);
            const int c = apart([&](std::vector<certainty::Library>& libs) { if (::ftruncate(theFile(), 300000) != 0) std::_Exit(79); readAll(libs); }, cut);
            expect(WIFEXITED(a) && WEXITSTATUS(a) == 0 && fine.find("error:") == std::string::npos, "a file as it was written is read");
            expect(WIFEXITED(b) && WEXITSTATUS(b) == 1 && bad.find("error: the packed reads") != std::string::npos && bad.find("other bytes") != std::string::npos, "one wrong byte ends the run, and says so: " + bad);
            expect(WIFEXITED(c) && WEXITSTATUS(c) == 1 && cut.find("shorter") != std::string::npos, "a file that has lost its end: the same: " + cut);
        }
        for (const char* name : {"/.packed_reads_aB3xYz", "/.packed_reads_111111", "/.packed_reads_notes.txt", "/contigs.fasta"}) if (std::FILE* f = std::fopen((out + name).c_str(), "w")) std::fclose(f);
        ::mkdir((out + "/.packed_reads_folder").c_str(), 0700);                // six letters behind the name, but no file: it cannot be removed, and is named
        std::vector<std::string> stay;
        expect(certainty::removeLeftOver(out, stay) == 2 && stay == std::vector<std::string>{out + "/.packed_reads_folder"} && filesIn(out) == 3, "what a killed run left goes, and nothing else");
        ::rmdir((out + "/.packed_reads_folder").c_str());
        for (const char* name : {"/.packed_reads_notes.txt", "/contigs.fasta"}) std::remove((out + name).c_str());
    }
    {   // the rule at work: --max-memory decides where they are, and a later step asks again
        const memplan::Late s = memplan::late(1.2e5, 1e4, 1.2e6, 0, 3);
        const auto begin = [&](const char* forced) {
            if (forced) ::setenv("TESSERACT_READS_PLACE", forced, 1); else ::unsetenv("TESSERACT_READS_PLACE");
            std::vector<certainty::Library> libs = gz;
            readsplace::folder(out);
            readsplace::begin(libs, s, "the last steps");
            return libs;
        };
        const auto at = [](const std::vector<certainty::Library>& l) { return !l[0].packed() ? 'g' : l[0].packed()->inFile() ? 'f' : 'm'; };
        expect(at(begin("1")) == 'm' && at(begin("2")) == 'f' && at(begin("3")) == 'g', "each way can be asked for");
        util::allowMemory(static_cast<long long>(4) << 30);
        std::vector<certainty::Library> libs = begin(nullptr);
        expect(at(libs) == 'm' && readsplace::json().find("\"in memory\"") != std::string::npos, "room enough: in memory: " + readsplace::json());
        readsplace::again(libs, 1e6, 0, "a small step");
        expect(at(libs) == 'm' && pairsOf(libs) == pairsOf(gz), "a step that fits leaves them");
        readsplace::again(libs, 40e9, 0, "a large step");
        expect(at(libs) != 'm' && readsplace::json().find("a large step") != std::string::npos && pairsOf(libs) == pairsOf(gz), "a step that needs the room gets it: " + readsplace::json());
        libs = begin(nullptr);
        const std::vector<certainty::Library> others = libs;                   // as every step has them
        expect(at(libs) == 'm' && readsplace::letGo() && at(libs) == 'g' && at(others) == 'g' && pairsOf(others) == pairsOf(gz), "a list needs their room: they go, and the gz files are read");
        expect(!readsplace::letGo(), "there is nothing more to let go");
        libs = begin("2");
        expect(!readsplace::letGo() && at(libs) == 'f', "a file takes no memory: it stays");
        ::unsetenv("TESSERACT_READS_PLACE");
        libs = begin(nullptr);
        readsplace::folder("");
        readsplace::again(libs, 40e9, 0, "a large step");
        expect(at(libs) == 'g' && pairsOf(libs) == pairsOf(gz), "nowhere to write: the gz files again");
        for (const char* way : {"2", "3"}) {                                   // no reads in memory that could go: it is said all the same, once
            libs = begin(way);
            ::unsetenv("TESSERACT_READS_PLACE");
            readsplace::again(libs, 1e6, 0, "a small step");
            const std::string before = readsplace::json();
            readsplace::again(libs, 40e9, 1e9, "a large step");
            const std::string after = readsplace::json();
            readsplace::again(libs, 40e9, 1e9, "a large step");
            expect(before.find("a small step") == std::string::npos && before.find("the last steps") != std::string::npos && after.find("a large step") != std::string::npos && after.find("\"fits\": false") != std::string::npos && readsplace::json() == after, "a step that cannot fit is named: " + after);
        }
        util::allowMemory(0);
    }
    {   // A step asks when a part of what it needs is there already, taken by the steps before it: that part is not asked for a second time. 672 MB in all, 400 of
        // them there, some 500 free.
        const memplan::Late s = memplan::late(1e7, 1e4, 1.2e6, 0, 3);
        for (const char* way : {"0", "3"}) {                                   // the reads in memory, or not
            ::setenv("TESSERACT_READS_PLACE", way, 1);
            std::vector<certainty::Library> libs = gz;
            readsplace::folder("");
            util::allowMemory(util::currentMemoryBytes() + (900LL << 20));
            readsplace::begin(libs, s, "the last steps");
            ::unsetenv("TESSERACT_READS_PLACE");
            const bool kept = libs[0].packed() != nullptr;
            const std::vector<char> copies(size_t{400} << 20, 'x');
            const std::string before = readsplace::json();
            readsplace::again(libs, memplan::Work::Mosaic, "the same step");
            expect(kept == (*way == '0') && copies[copies.size() / 2] == 'x' && readsplace::json() == before && (libs[0].packed() != nullptr) == kept, "what is there is not needed again: " + readsplace::json());
            const std::vector<char> others(size_t{300} << 20, 'x');            // now it does not fit: less is free than it makes anew
            readsplace::again(libs, memplan::Work::Mosaic, "the same step");
            expect(others[others.size() / 2] == 'x' && readsplace::json() != before, "... and what does not fit is said: " + readsplace::json());
        }
        util::allowMemory(0);
    }
    for (const std::string& f : {f1, f2}) std::remove(f.c_str());
    expect(::rmdir(out.c_str()) == 0, "the folder is empty");
    ::rmdir(dir.c_str());
    std::printf("%s: %d checks, %d failures\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
