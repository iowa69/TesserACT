// v1.8, package WP-G part A: the SPAdes graph ports through the built engine
// (review/v18/spades/PORT_SPEC.md 5.1-5.8). The unit tests call the graph functions; this one
// checks the wiring -- that each TESSERACT_SPADES_* flag reaches simplify() and the stage after
// gap closing (Assembler::iterate, src/assembler.cpp), and that nothing reaches them when the
// flags are off.
//
// It simulates a small library (a 24 kb genome with repeats, 2 x 100 reads at 40x with
// substitution errors and a few chimeric reads), and drives the binary:
//
//   1. no flag: the run prints neither a [spades_ports] nor a [spades_post_gapclose] line;
//   2. every flag set to 0: contigs and graph byte-identical to no flag, and the same log
//      lines absent;
//   3. each flag alone: the run succeeds, writes contigs, and says on every rung that the
//      flag is on;
//   4. all eight, with the decision ledger: decisions.tsv carries rows of the port rules with
//      27 columns each, and the contigs are the ones written without the ledger;
//   5. all eight: the assembly still covers the genome (no rule ran away).
//
// The binary is ./tesseract-asm (make runs tests from the tree root; `make componenttest`
// builds it first). Run by hand without it, the test says SKIP and exits 0.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

#include "graph.h"
#include "test_env.h"

namespace fs = std::filesystem;

namespace {

int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) {
        ++failures;
        std::printf("  FAIL  %s\n", what.c_str());
    }
}

std::string bin;
fs::path root;

std::string slurp(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

struct Run {
    int rc = -1;
    std::string log;
    fs::path out;
    std::string contigs, gfa;
    size_t totalLength = 0;
};

size_t count(const std::string& text, const std::string& what) {
    size_t n = 0;
    for (size_t at = text.find(what); at != std::string::npos; at = text.find(what, at + 1)) ++n;
    return n;
}

// Runs the engine on the simulated library with `env` added to a TESSERACT_*-free environment.
Run run(const std::string& name, const std::vector<std::pair<std::string, std::string>>& env) {
    Run r;
    r.out = root / name;
    const fs::path logPath = root / (name + ".log");
    const std::string r1 = (root / "r_1.fq").string(), r2 = (root / "r_2.fq").string();
    const pid_t pid = fork();
    if (pid == 0) {
        for (const auto& e : env) setenv(e.first.c_str(), e.second.c_str(), 1);
        const int devnull = open("/dev/null", O_WRONLY);
        const int log = open(logPath.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (devnull >= 0) dup2(devnull, 1);
        if (log >= 0) dup2(log, 2);
        execl(bin.c_str(), bin.c_str(), "-1", r1.c_str(), "-2", r2.c_str(), "-o", r.out.c_str(), "-t", "2",
              "-k", "21,33,55", "--no-html", static_cast<char*>(nullptr));
        _exit(127);
    }
    int status = 0;
    if (pid > 0 && waitpid(pid, &status, 0) == pid && WIFEXITED(status)) r.rc = WEXITSTATUS(status);
    r.log = slurp(logPath);
    r.contigs = slurp(r.out / "contigs.fasta");
    r.gfa = slurp(r.out / "assembly_graph.gfa");
    std::istringstream in(r.contigs);
    for (std::string l; std::getline(in, l);) {
        if (!l.empty() && l[0] != '>') r.totalLength += l.size();
    }
    return r;
}

std::string simulate() {
    std::mt19937 rng(20260);
    auto rnd = [&](size_t n) {
        std::string s(n, 'A');
        for (char& c : s) c = "ACGT"[rng() & 3];
        return s;
    };
    std::string genome = rnd(24000);
    // Three copies of a 400-base repeat, and a second repeat whose copies differ by a base.
    const std::string rep = genome.substr(2000, 400);
    genome.replace(9000, 400, rep);
    genome.replace(17000, 400, rep);
    std::string rep2 = genome.substr(5000, 250);
    rep2[125] = rep2[125] == 'A' ? 'C' : 'A';
    genome.replace(13000, 250, rep2);

    std::ofstream f1(root / "r_1.fq"), f2(root / "r_2.fq");
    const size_t readLen = 100, pairs = 24000 * 40 / (2 * readLen);
    auto withErrors = [&](std::string s) {
        for (char& c : s) {
            if (rng() % 150 == 0) c = "ACGT"[rng() & 3];
        }
        return s;
    };
    for (size_t i = 0; i < pairs; ++i) {
        const size_t insert = 250 + rng() % 150;
        const size_t pos = rng() % (genome.size() - insert);
        std::string frag = genome.substr(pos, insert);
        if (rng() % 200 == 0) {   // a chimeric fragment
            const size_t other = rng() % (genome.size() - insert);
            frag = frag.substr(0, insert / 2) + genome.substr(other, insert - insert / 2);
        }
        if (rng() & 1) frag = ts::reverseComplement(frag);
        const std::string a = withErrors(frag.substr(0, readLen));
        const std::string b = withErrors(ts::reverseComplement(frag).substr(0, readLen));
        const std::string q(readLen, 'I');
        f1 << "@p" << i << "/1\n" << a << "\n+\n" << q << "\n";
        f2 << "@p" << i << "/2\n" << b << "\n+\n" << q << "\n";
    }
    return genome;
}

const char* const kFlags[8] = {"TESSERACT_SPADES_EC_ORDER",     "TESSERACT_SPADES_BULGE_RATIO",
                               "TESSERACT_SPADES_TIP_TOPOLOGY", "TESSERACT_SPADES_TIP_REQUEUE",
                               "TESSERACT_SPADES_SCHEDULE",     "TESSERACT_SPADES_ISOLATED_FINAL",
                               "TESSERACT_SPADES_CLEANUP",      "TESSERACT_SPADES_UNITS"};
// What the [spades_ports] line (simplify) or the [spades_post_gapclose] line says when on.
const char* const kSays[8] = {"ec_order=1",   "bulge_ratio=0.5",  "tip_topology=1", "tip_requeue=1",
                              "schedule=1",   "isolated_final=1", "cleanup=1",      "units=1"};

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    bin = "./tesseract-asm";
    if (access(bin.c_str(), X_OK) != 0) {
        std::printf("test_spades_engine: SKIP -- %s is not built (run 'make tesseract-asm' first)\n", bin.c_str());
        return 0;
    }
    bin = fs::absolute(bin).string();
    root = fs::temp_directory_path() / ("test_spades_engine_" + std::to_string(::getpid()));
    fs::remove_all(root);
    fs::create_directories(root);
    const std::string genome = simulate();

    // 1. no flag
    const Run base = run("base", {});
    expect(base.rc == 0 && !base.contigs.empty() && !base.gfa.empty(), "1: the release run succeeds and writes contigs");
    const size_t rungs = count(base.log, "[simplify_count_all]");
    expect(rungs == 3, "1: three rungs simplified (k = 21, 33, 55), got " + std::to_string(rungs));
    expect(count(base.log, "[spades_ports]") == 0 && count(base.log, "[spades_post_gapclose]") == 0,
           "1: no flag: no [spades_ports] and no [spades_post_gapclose] line in the log");
    expect(base.totalLength > genome.size() * 9 / 10, "1: the release assembly covers the genome (" +
                                                          std::to_string(base.totalLength) + " of " +
                                                          std::to_string(genome.size()) + ")");

    // 2. every flag at its off value
    {
        std::vector<std::pair<std::string, std::string>> off;
        for (const char* f : kFlags) off.emplace_back(f, "0");
        const Run r = run("off", off);
        expect(r.rc == 0 && r.contigs == base.contigs && r.gfa == base.gfa,
               "2: every flag set to 0: contigs.fasta and assembly_graph.gfa byte-identical to no flag");
        expect(count(r.log, "[spades_ports]") == 0 && count(r.log, "[spades_post_gapclose]") == 0,
               "2: every flag set to 0: the log lines stay absent");
    }

    // 3. each flag alone
    size_t changed = 0;
    for (int i = 0; i < 8; ++i) {
        const std::string value = i == 1 ? "0.5" : "1";
        const Run r = run(std::string("one_") + std::to_string(i), {{kFlags[i], value}});
        const std::string name = std::string(kFlags[i]) + "=" + value;
        expect(r.rc == 0 && !r.contigs.empty(), name + ": the run succeeds and writes contigs (exit " + std::to_string(r.rc) + ")");
        const bool afterGapClose = i == 5 || i == 6;
        const char* line = afterGapClose ? "[spades_post_gapclose]" : "[spades_ports]";
        size_t said = 0;
        std::istringstream in(r.log);
        for (std::string l; std::getline(in, l);) {
            if (l.find(line) != std::string::npos && l.find(std::string(" ") + kSays[i]) != std::string::npos) ++said;
        }
        expect(said == rungs, name + ": every rung says " + kSays[i] + " on its " + line + " line, got " + std::to_string(said));
        // ISOLATED_FINAL also changes the rounds, so simplify() reports it too.
        if (i == 5) expect(count(r.log, "[spades_ports]") == rungs, name + ": and simplify() reports it");
        if (i == 6) expect(count(r.log, "[spades_ports]") == 0, name + ": simplify() itself is the release one");
        expect(r.totalLength > genome.size() * 9 / 10, name + ": the assembly covers the genome (" +
                                                           std::to_string(r.totalLength) + ")");
        if (r.contigs != base.contigs || r.gfa != base.gfa) ++changed;
    }
    std::printf("  %zu of 8 flags change the contigs or the graph of this library\n", changed);

    // 4, 5. all eight, without and with the ledger
    {
        std::vector<std::pair<std::string, std::string>> all;
        for (int i = 0; i < 8; ++i) all.emplace_back(kFlags[i], i == 1 ? "0.5" : "1");
        const Run plain = run("all", all);
        expect(plain.rc == 0 && !plain.contigs.empty(), "5: all eight flags: the run succeeds");
        expect(plain.totalLength > genome.size() * 9 / 10 && plain.totalLength < genome.size() * 11 / 10,
               "5: all eight flags: the assembly covers the genome (" + std::to_string(plain.totalLength) + " of " +
                   std::to_string(genome.size()) + ")");
        expect(count(plain.log, "[spades_ports]") == rungs && count(plain.log, "[spades_post_gapclose]") == rungs,
               "5: all eight flags: both lines on every rung");

        all.emplace_back("TESSERACT_LEDGER", "1");
        const Run led = run("all_ledger", all);
        expect(led.rc == 0 && led.contigs == plain.contigs && led.gfa == plain.gfa,
               "4: the ledger is report-only with the port rules on: same contigs, same graph");
        std::ifstream in(led.out / "decisions.tsv");
        std::map<std::string, size_t> rules;
        size_t rows = 0, badColumns = 0, badRound = 0;
        const std::set<std::string> known = {"isolated_error", "tip", "tip_multitrunk", "spades_bulge", "ec_order", "ec_order_relative",
                                             "local_weak", "isolated_final"};
        size_t unknown = 0;
        for (std::string l; std::getline(in, l);) {
            std::vector<std::string> f;
            std::istringstream fields(l);
            for (std::string x; std::getline(fields, x, '\t');) f.push_back(x);
            if (f.size() < 2 || f[1] != "graph") continue;
            ++rows;
            if (f.size() != 27) { ++badColumns; continue; }
            ++rules[f[4]];
            if (!known.count(f[4])) ++unknown;
            // Inside the rounds the round is 1..20; the final isolated rule runs outside them.
            const int round = std::atoi(f[3].c_str());
            if (f[4] == "isolated_final" ? round != 0 : (round < 1 || round > 20)) ++badRound;
        }
        std::string seen;
        for (const auto& r : rules) seen += " " + r.first + "=" + std::to_string(r.second);
        std::printf("  ledger with all eight flags: %zu graph rows:%s\n", rows, seen.c_str());
        expect(rows > 0 && badColumns == 0, "4: decisions.tsv has graph rows, 27 columns each");
        expect(unknown == 0, "4: every graph row names a rule that runs with the eight flags on:" + seen);
        expect(badRound == 0, "4: rows carry the iteration they were written in");
        expect(rules["tip"] > 0, "4: tips clipped by the queued pass are in the ledger");
        expect(rules.count("bubble") == 0 && rules.count("ec") == 0 && rules.count("isolated") == 0,
               "4: the release rules that the flags replace wrote nothing");
    }

    fs::remove_all(root);
    std::printf("test_spades_engine: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED", checks,
                failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
