// The command lines of --map-polish (src/mappolish.cpp), as stand-in mappers receive them: a file of mates, a file of single
// reads and an interleaved file each reach the mapper as what they are.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "mappolish.h"
#include "test_env.h"

namespace {
int checks = 0, failures = 0;
std::string dir;

// What the mapper was called with behind the index, and the reason why nothing was polished.
std::string call(ts::Mapper mapper, const std::vector<std::string>& r1, const std::vector<std::string>& r2, const std::vector<std::string>& single,
                 const std::vector<std::string>& interleaved) {
    std::filesystem::remove(dir + "/log");
    ts::MapPolishOptions o;
    o.mapper = mapper;
    o.mapperDir = dir;
    o.workDir = dir;
    o.reads1 = r1;
    o.reads2 = r2;
    o.single = single;
    o.interleaved = interleaved;
    o.threads = 2;
    std::vector<std::string> contigs(1, std::string(300, 'A'));
    const ts::MapPolishStats st = ts::mapPolish(contigs, o);
    std::ifstream f(dir + "/log");
    std::string line;
    if (!std::getline(f, line)) return st.error;
    const std::string ref = dir + "/mappolish_ref.fasta";
    const size_t at = line.find(ref);
    return at == std::string::npos ? line : line.substr(0, at) + "REF" + line.substr(at + ref.size());
}

void is(const std::string& got, const std::string& wanted) {
    ++checks;
    if (got == wanted) return;
    ++failures;
    std::fprintf(stderr, "FAIL: '%s'\n  not '%s'\n", got.c_str(), wanted.c_str());
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const char* t = std::getenv("TMPDIR");
    dir = std::string(t && *t ? t : "/tmp") + "/mappolish_XXXXXX";
    if (!mkdtemp(&dir[0])) { std::perror("mkdtemp"); return 2; }
    for (const char* name : {"bwa", "bowtie2", "bowtie2-build"}) {
        std::ofstream(dir + "/" + name) << "#!/bin/sh\ncase \"${0##*/} $1\" in *build*|*index*) exit 0 ;; esac\necho \"$*\" >> \"" << dir << "/log\"\n";
        std::filesystem::permissions(dir + "/" + name, std::filesystem::perms::owner_all);
    }
    using ts::Mapper;
    is(call(Mapper::Bowtie2, {"a_1"}, {"a_2"}, {}, {}), "-p 2 -x REF -1 a_1 -2 a_2 --local --no-unal");
    is(call(Mapper::Bowtie2, {}, {}, {"s"}, {}), "-p 2 -x REF -U s --local --no-unal");
    is(call(Mapper::Bowtie2, {}, {}, {}, {"i"}), "-p 2 -x REF --interleaved i --local --no-unal");
    is(call(Mapper::Bowtie2, {"a_1"}, {"a_2"}, {"s", "t"}, {}), "-p 2 -x REF -1 a_1 -2 a_2 -U s,t --local --no-unal");
    is(call(Mapper::Bowtie2, {}, {}, {"s,t"}, {}), "bowtie2 cannot take a read file whose path contains a comma: s,t");
    is(call(Mapper::BwaMem, {"a_1"}, {"a_2"}, {}, {}), "mem -t 2 REF a_1 a_2");
    is(call(Mapper::BwaMem, {}, {}, {"s"}, {}), "mem -t 2 REF s");
    is(call(Mapper::BwaMem, {}, {}, {}, {"i"}), "mem -t 2 -p REF i");
    is(call(Mapper::BwaMem, {"a_1"}, {"a_2"}, {"s"}, {}), "bwa polishing takes a single library");
    is(call(Mapper::BwaMem, {}, {}, {}, {}), "");
    std::filesystem::remove_all(dir);
    std::printf("test_mappolish: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
