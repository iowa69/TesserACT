// TESSERACT_LOCAL_FLOOR: the floor of two reads asked at each place (weak_kmer.{h,cpp}).
//
// Simulated libraries whose origin is known. Two promises: at a place that nobody but one read shows, the read is kept;
// at a place that others cover, nothing at all changes against the switch off.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "counter.h"
#include "test_env.h"
#include "weak_kmer.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str());
    if (!ok) ++failures;
}
std::string dir;
std::mt19937 rng(11);
std::string randomSeq(size_t n) { std::string s(n, 'A'); for (char& c : s) c = codeBase(static_cast<int>(rng() & 3)); return s; }
std::string rc(const std::string& s) { std::string r(s.rbegin(), s.rend()); for (char& c : r) c = c == 'N' ? 'N' : codeBase(3 - baseCode(c)); return r; }
char other(char c) { return codeBase((baseCode(c) + 1) & 3); }
// Reads that cover [from, to) of g everywhere at least `depth` times, in both directions.
void tile(const std::string& g, size_t from, size_t to, int depth, std::vector<std::string>& out) {
    const size_t len = std::min<size_t>(100, to - from);
    int n = 0;
    for (int d = 0; d < depth; ++d) {
        for (size_t p = from; ; p += len / 2) {
            const size_t at = std::min(p, to - len);
            out.push_back(++n & 1 ? g.substr(at, len) : rc(g.substr(at, len)));
            if (at + len >= to) break;
        }
    }
}
void load(const std::vector<std::string>& reads, SequenceStore& st) {
    const std::string path = dir + "/r.fa";
    { std::ofstream o(path); for (size_t i = 0; i < reads.size(); ++i) o << ">r" << i << "\n" << reads[i] << "\n"; }
    Library lib; lib.r1 = path;
    std::string err;
    if (!st.load({lib}, 1, err)) { std::printf("load: %s\n", err.c_str()); std::exit(1); }
}
void solid(const SequenceStore& st, int k, bool local, KmerTable& t, weakk::Stats* stats = nullptr, double rate = 1e-3, int threads = 2) {
    if (local) setenv("TESSERACT_LOCAL_FLOOR", "1", 1); else unsetenv("TESSERACT_LOCAL_FLOOR");
    KmerCounter c(k, threads);
    c.count(st, {}, 0);
    weakk::ErrorRates er; er.all = rate;
    c.setWeakKmers(&st, 1, er);
    c.extractSolid(2, t);
    if (stats) *stats = c.weakStats();
    unsetenv("TESSERACT_LOCAL_FLOOR");
}
bool spelled(const KmerTable& t, const std::string& s, int k) {
    bool ok = false;
    for (size_t p = 0; p + static_cast<size_t>(k) <= s.size(); ++p)
        if (!t.get(canonical(stringToKmer(s.substr(p, static_cast<size_t>(k)), k, ok), k))) return false;
    return true;
}
bool same(const KmerTable& a, const KmerTable& b) {
    bool eq = a.size() == b.size();
    a.forEach([&](Kmer x, uint32_t c) { eq = eq && b.get(x) == c; });
    return eq;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    testenv::Scratch tmpl("localfloor");
    dir = mkdtemp(tmpl);
    const int k = 21;

    std::printf("the tests on numbers\n");
    {
        weakk::JoinEvidence e; e.errorRate = 1e-3; e.uncovered = 30;
        using V = weakk::Verdict;
        check(weakk::decide(e, 1e-4) == V::UnsureBases && weakk::decide(e, 1e-4, true) == V::Admit, "letters in doubt do not refuse the join");
        e.rivalFragments = 1;
        check(weakk::decide(e, 1e-4, true) == V::Admit, "nor do two reads that differ in letters");
        e.rivalSameLength = false;
        check(weakk::decide(e, 1e-4, true) == V::SeveralSequences, "two lengths do");
        e.rivalFragments = 0; e.weakRival = 2;
        check(weakk::decide(e, 1e-4, true) == V::WeakRival, "and so does a letter that others outvote");
        e.weakRival = 0;
        check(weakk::decide(e, 0.02, true) == V::FalseShare, "the price of a wrong join stays");
    }

    std::vector<std::string> chrom;
    const std::string g = randomSeq(30000);
    tile(g, 0, g.size(), 15, chrom);

    std::printf("one thin place in a deep library\n");
    const std::string p = randomSeq(3000);
    auto thin = [&](std::vector<std::string> more, size_t left, size_t right) {
        std::vector<std::string> r = chrom;
        tile(p, 0, left, 2, r); tile(p, right, p.size(), 2, r);
        for (auto& x : more) r.push_back(x);
        return r;
    };
    {
        // Solid to 1000 and from 1130; between them an island of 5 words that two lone reads share.
        const auto reads = thin({p.substr(970, 90), rc(p.substr(1035, 130))}, 1000, 1130);
        SequenceStore st; load(reads, st);
        KmerTable off, on; weakk::Stats ws;
        solid(st, k, false, off); solid(st, k, true, on, &ws);
        const std::string joint = p.substr(960, 200);
        check(!spelled(off, joint, k) && spelled(on, joint, k), "two lone reads with an island of 5 words between them: closed (" + std::to_string(ws.kmersAdmitted) + " words)");
        KmerTable t8; solid(st, k, true, t8, nullptr, 1e-3, 8);
        check(same(on, t8), "the same with 8 threads");
    }
    for (int overlap : {20, 19}) {
        const size_t meet = 1060;
        const auto reads = thin({p.substr(960, meet - 960), p.substr(meet - static_cast<size_t>(overlap), 130)}, 1000, 1130);
        SequenceStore st; load(reads, st);
        KmerTable on; weakk::Stats ws; solid(st, k, true, on, &ws);
        check(spelled(on, p.substr(960, 200), k) == (overlap == 20) && ws.chainsAdmitted == (overlap == 20 ? 1u : 0u),
              "two lone reads that overlap by " + std::to_string(overlap) + (overlap == 20 ? " bases: a chain" : ": no word crosses, stays open"));
    }
    {
        std::string x = p.substr(960, 200), y = x;
        y[100] = other(y[100]);
        const auto reads = thin({x, y}, 1000, 1130);
        SequenceStore st; load(reads, st);
        KmerTable on; solid(st, k, true, on);
        check(spelled(on, x, k) || spelled(on, y, k), "two lone reads that disagree on a letter: joined");
        std::string z = x; z.erase(100, 3);
        SequenceStore s2; load(thin({x, z}, 1000, 1130), s2);
        KmerTable off, o2; solid(s2, k, false, off); solid(s2, k, true, o2);
        check(!spelled(o2, x, k) && !spelled(o2, z, k), "on the length: open");
    }

    {
        // Two copies of a stretch, one of them shown by two reads up to its end, the other by four.
        std::string q = p; q[960] = other(q[960]);
        std::vector<std::string> two = thin({p.substr(930, 230)}, 1000, 1130);
        tile(q, 700, 1300, 4, two);
        SequenceStore s4; load(two, s4);
        KmerTable off4, on4; solid(s4, k, false, off4); solid(s4, k, true, on4);
        check(same(off4, on4), "an arm that is outnumbered at a fork: open");
        // A motif that makes the same error in one read of five: 5 of 20 reads leave the deep path and end alike, and one runs on.
        std::vector<std::string> reads = chrom;
        std::string bad = g.substr(5000, 100); bad[60] = other(bad[60]);
        for (int i = 0; i < 5; ++i) reads.push_back(bad.substr(static_cast<size_t>(i), 80 - static_cast<size_t>(i)));
        const std::string isle = randomSeq(40);
        reads.push_back(bad.substr(20, 60) + isle); reads.push_back(isle); reads.push_back(rc(isle));
        SequenceStore st; load(reads, st);
        KmerTable off, on; solid(st, k, false, off); solid(st, k, true, on);
        check(same(off, on), "a repeated error with an island behind it: open");
    }

    std::printf("places that others cover\n");
    {
        std::vector<std::string> reads = chrom;
        for (int i = 0; i < 400; ++i) {
            std::string r = g.substr(rng() % (g.size() - 100), 100);
            const size_t at = 25 + rng() % 50;
            r[at] = other(r[at]);
            reads.push_back(r);
            if (i % 4 == 0) reads.push_back(r.substr(0, at + 5));       // the same error twice, and one copy ends there
        }
        for (int i = 0; i < 40; ++i) { const auto right = g.substr(rng() % 29000, 50); reads.push_back(g.substr(rng() % 29000, 50) + right); }
        SequenceStore st; load(reads, st);
        KmerTable off, on; solid(st, k, false, off); solid(st, k, true, on);
        check(same(off, on), "400 errors, 100 of them seen twice, and 40 chimeras: the table is the same");
        // Debris: two islands of words that nobody else shows, and a read that runs from one to the other.
        const std::string junk = randomSeq(150);
        reads.push_back(junk.substr(0, 30)); reads.push_back(junk.substr(0, 30)); reads.push_back(junk.substr(100, 30)); reads.push_back(rc(junk.substr(100, 30)));
        reads.push_back(junk);
        SequenceStore s2; load(reads, s2);
        KmerTable off2, on2; weakk::Stats ws;
        solid(s2, k, false, off2); solid(s2, k, true, on2, &ws);
        check(ws.adrift == 1 && same(off2, on2), "two islands that hang on each other only: dropped, the table is the same");
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "all passed", failures);
    return failures ? 1 : 0;
}
