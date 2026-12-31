// Whose is a deep sequence: a molecule of its own or a repeat of the chromosome (src/deep_own.h)?
//
// Made-up genome, reads with a random error rate and, on one plasmid, sites that are read wrongly in 6 % of the reads.
// 1. A plasmid at 20 copies with such sites is a molecule of its own and is thinned, to no less than the depth of one copy.
// 2. The same plasmid without them is left alone, and so is every read of the library then.
// 3. A mobile element with 12 copies, a tandem array in the chromosome and a plasmid that shares an element with the chromosome
//    are not molecules of their own.
// 4. An array inside a thinned plasmid stays as many times deeper than the rest as it was.
// 5. Reads of a chromosomal gene that resembles the thinned plasmid (one base in 30 differs) are all kept.
// 6. The answer does not depend on the number of threads.
#include "test_env.h"
#include "deep_own.h"

#include "graph.h"
#include "kmer.h"
#include "seqio.h"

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
std::mt19937 rng(17);
std::string dna(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
char other(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

constexpr int kLen = 150, kInsert = 350, kLong = 87;
struct Made { ts::SequenceStore reads; std::vector<int> from; };   // from: which molecule a pair was cut from
struct Molecule { std::string s; bool circle; double depth; double badEvery; };   // badEvery: a bad site every so many bases, 0 = none

void make(Made& m, const std::vector<Molecule>& mol) {
    testenv::Scratch templ("tesseract-deep-own");
    const char* tmp = mkdtemp(templ);
    check(tmp != nullptr, "temporary directory");
    const std::string r1 = std::string(tmp) + "/r1.fa", r2 = std::string(tmp) + "/r2.fa";
    std::ofstream a(r1), b(r2);
    size_t n = 0;
    for (size_t i = 0; i < mol.size(); ++i) {
        const std::string& s = mol[i].s;
        const std::string ring = mol[i].circle ? s + s.substr(0, kInsert) : s;
        const size_t starts = ring.size() - kInsert, pairs = static_cast<size_t>(mol[i].depth * static_cast<double>(s.size()) / (2 * kLen));
        for (size_t p = 0; p < pairs; ++p) {
            const size_t at = rng() % starts;
            std::string f = ring.substr(at, kInsert);
            for (size_t j = 0; j < f.size(); ++j) {
                const size_t place = (at + j) % s.size();
                const bool bad = mol[i].badEvery > 0 && place % static_cast<size_t>(mol[i].badEvery) == 7;
                if (bad && rng() % 1000 < 60) f[j] = other(f[j]);
                else if (rng() % 1000 < 2) f[j] = "ACGT"[rng() % 4];
            }
            if (rng() & 1) f = ts::reverseComplement(f);
            a << ">p" << n << "/1\n" << f.substr(0, kLen) << '\n';
            b << ">p" << n++ << "/2\n" << ts::reverseComplement(f.substr(kInsert - kLen)) << '\n';
            m.from.push_back(static_cast<int>(i));
        }
    }
    a.close(); b.close();
    ts::Library lib; lib.r1 = r1; lib.r2 = r2;
    std::string error;
    check(m.reads.load({lib}, 2, error), "load " + error);
    std::remove(r1.c_str()); std::remove(r2.c_str()); rmdir(tmp);
}

struct Asked { ts::KmerTable longWords, shortWords; ts::DeepPieces d; ts::GraphLimits g; };
void ask(Asked& q, const ts::SequenceStore& reads) {
    ts::KmerCounter c(kLong, 2), s(21, 2);
    c.count(reads, {}, 0); c.extractSolid(0, q.longWords);
    s.count(reads, {}, 0); s.extractSolid(0, q.shortWords);
    q.d = ts::findDeepPieces(q.longWords, c.stats().histogram, kLong, reads.maxReadLength());
    q.g.readLength = kLen;
    for (auto& m : q.d.list) if (m.own()) ts::chooseKeep(m, q.d.one, q.g, kLong);
}
const ts::DeepMolecule* at(const Asked& q, const std::string& s) {
    ts::Kmer w = 0;
    for (int i = 0; i < kLong; ++i) w = ts::pushBack(w, ts::baseCode(s[i]), kLong);
    const uint32_t p = q.d.piece.get(ts::canonical(w, kLong));
    return p ? &q.d.list[p - 1] : nullptr;
}
}  // namespace

int main() {
    const std::string element = dna(1300), unit = dna(400), gene = dna(900), shared = dna(1000);
    std::string like = gene;
    for (size_t i = 15; i < like.size(); i += 30) like[i] = other(like[i]);
    std::string chrom = dna(20000);
    for (int i = 0; i < 12; ++i) chrom += element + dna(6000);
    for (int i = 0; i < 9; ++i) chrom += unit;
    const std::string third = dna(20000), second = dna(8000);
    chrom += dna(8000) + like + second + shared + third;
    const std::string small = dna(60);
    std::string array;
    for (int i = 0; i < 5; ++i) array += small;                       // 5 x 60: shorter than two reads, longer than a word
    const std::string body = dna(2000), plasmid = gene + body + array;
    const std::string mixed = shared + dna(3000), quiet = dna(3000);

    {
        Made m;
        make(m, {{chrom, false, 40, 0}, {plasmid, true, 800, 37}, {mixed, true, 800, 37}, {quiet, true, 800, 0}});
        Asked q;
        ask(q, m.reads);
        check(std::fabs(q.d.one.mean - 40.0 * (kLen - kLong + 1) / kLen * std::pow(0.998, kLong)) < 2.5, "one copy is read " + std::to_string(q.d.one.mean) + " times");
        const ts::DeepMolecule *p = at(q, body.substr(500)), *e = at(q, element.substr(300)), *t = at(q, unit.substr(100)), *x = at(q, mixed.substr(2000)), *k = at(q, quiet.substr(1000));
        for (const auto& m : q.d.list) if (m.words > 60 && std::getenv("SHOW")) std::printf("words=%zu depth=%.0f shallow=%.0f exits=%zu flow=%.0f branches=%zu now=%.1f then=%.1f keep=%.3f\n", m.words, m.depth, m.shallow, m.exits, m.exitFlow, m.branches.size(), m.breaksNow, m.breaksThen, m.keep);
        check(p && p->own() && p->keep < 1, "a plasmid with bad sites is a molecule of its own and is thinned");
        check(p->keep * p->shallow >= q.d.one.mean * 0.999 && p->breaksThen + 1 <= p->breaksNow, "to no less than one copy, and to fewer breaks");
        check(e && !e->own(), "a mobile element is no molecule of its own");
        check(t && !t->own(), "a tandem array of the chromosome is none");
        check(x && !x->own(), "a plasmid that shares an element with the chromosome is not proven to be one");
        check(k && k->own() && k->keep >= 1, "a plasmid without trouble is left alone");

        std::vector<uint32_t> out, out3;
        std::vector<uint8_t> taken, taken3;
        const ts::DeepOwnStats s = ts::deepOwnSelect(m.reads, q.d, q.longWords, q.shortWords, 1, out, taken);
        ts::deepOwnSelect(m.reads, q.d, q.longWords, q.shortWords, 3, out3, taken3);
        check(out == out3 && taken == taken3, "one thread and three agree");
        std::vector<size_t> all(4), gone(4), mine(4);
        for (size_t i = 0; i < m.from.size(); ++i) { ++all[m.from[i]]; mine[m.from[i]] += taken[2 * i]; }
        for (const uint32_t r : out) if (!(r & 1)) ++gone[m.from[r / 2]];
        check(gone[0] == 0, "no read of the chromosome goes, " + std::to_string(gone[0]) + " did");
        check(gone[2] == 0 && gone[3] == 0, "none of the other plasmids");
        check(mine[1] * 1000 >= all[1] * 995, "the plasmid's reads are known, those with errors too: " + std::to_string(mine[1]) + " of " + std::to_string(all[1]));
        const double left = 1.0 - static_cast<double>(gone[1]) / static_cast<double>(all[1]);
        check(std::fabs(left - p->keep) < 0.02 && s.left == gone[1], "the share that stays is the share asked for");

        // the array against the body, before and after
        auto depth = [&](const std::string& part, const std::vector<uint8_t>& hidden) {
            ts::KmerTable want;
            ts::Kmer w = 0;
            for (size_t i = 0; i < part.size(); ++i) { w = ts::pushBack(w, ts::baseCode(part[i]), 21); if (i >= 20) want.put(ts::canonical(w, 21), 1); }
            double n = 0;
            for (size_t r = 0; r < m.reads.size(); ++r) if (!hidden[r]) ts::forEachKmer(m.reads, r, 21, [&](const ts::Kmer& y, uint32_t) { n += want.get(y); });
            return n / static_cast<double>(want.size());
        };
        std::vector<uint8_t> none(m.reads.size(), 0), hidden(m.reads.size(), 0);
        for (const uint32_t r : out) hidden[r] = 1;
        const double before = depth(array, none) / depth(body, none), after = depth(array, hidden) / depth(body, hidden);
        check(before > 3.5 && std::fabs(after / before - 1) < 0.2, "the array is " + std::to_string(before) + " and then " + std::to_string(after) + " times as deep as the rest");
    }
    {
        Made m;
        make(m, {{chrom, false, 40, 0}, {plasmid, true, 800, 0}});
        Asked q;
        ask(q, m.reads);
        std::vector<uint32_t> out;
        std::vector<uint8_t> taken;
        const ts::DeepOwnStats s = ts::deepOwnSelect(m.reads, q.d, q.longWords, q.shortWords, 2, out, taken);
        check(s.own >= 1 && s.thinned == 0 && out.empty(), "without bad sites nothing is touched");
    }
    {   // the counts that carry no peak: nothing is said
        check(!ts::fitOneCopy({0, 100, 50, 25, 12, 6, 3, 1, 0, 0}).ok(), "counts that only fall have no copy to measure");
        ts::KmerTable w;
        check(ts::findDeepPieces(w, {}, 21, 150).list.empty(), "an empty table has no pieces");
    }
    std::printf("test_deep_own: %d checks passed\n", checks);
    return 0;
}
