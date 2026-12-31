// The k-mer counter against a plain std::map: every count, the statistics and the reads-only
// histogram, for keys of one to four words, any number of threads and any number of shards.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "counter.h"
#include "seqio.h"
#include "test_env.h"
#include "util.h"

namespace {

int failures = 0;
int checks = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (ok) return;
    std::printf("  FAIL  %s\n", what.c_str());
    ++failures;
}

using Counts = std::map<ts::Kmer, uint64_t>;

// Reference: the k-mers taken from the text, with the string-based canonical form.
void addText(const std::string& s, int k, uint64_t weight, Counts& out, uint64_t& total) {
    for (size_t i = 0; i + static_cast<size_t>(k) <= s.size(); ++i) {
        bool ok = true;
        const ts::Kmer km = ts::stringToKmer(s.substr(i, static_cast<size_t>(k)), k, ok);
        if (!ok) continue;
        uint64_t& c = out[ts::canonical(km, k)];
        c = std::min<uint64_t>(c + weight, 0xFFFFFFFFull);
        total += weight;
    }
}

std::vector<uint64_t> histogramOf(const Counts& m) {
    std::vector<uint64_t> h(100001, 0);
    for (const auto& e : m) ++h[std::min<uint64_t>(e.second, 100000)];
    while (!h.empty() && h.back() == 0) h.pop_back();
    return h;
}

bool same(const ts::KmerTable& t, const Counts& m, uint32_t cutoff) {
    size_t n = 0;
    for (const auto& e : m) {
        const uint64_t want = e.second >= cutoff ? e.second : 0;
        if (t.get(e.first) != want) return false;
        n += want != 0;
    }
    return t.size() == n;
}

ts::SequenceStore storeOf(const std::vector<std::string>& reads, const std::string& path) {
    {
        std::ofstream o(path);
        for (size_t i = 0; i < reads.size(); ++i) o << ">r" << i << "\n" << reads[i] << "\n";
    }
    ts::SequenceStore store;
    ts::Library lib;
    lib.r1 = path;
    ts::QualityTrim qt;
    qt.enabled = false;
    store.setQualityTrim(qt);
    std::string err;
    if (!store.load({lib}, 1, err)) { std::printf("load: %s\n", err.c_str()); std::exit(2); }
    return store;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    testenv::Scratch tmpl("tess_counter_memory");
    const char* dir = mkdtemp(tmpl);
    if (!dir) return 2;
    const std::string path = std::string(dir) + "/reads.fa";

    std::mt19937 rng(20);
    auto base = [&]() { return "ACGT"[rng() & 3]; };
    std::string genome(6000, 'A');
    for (char& c : genome) c = base();
    std::vector<std::string> reads;
    for (int i = 0; i < 2500; ++i) {
        const size_t len = 15 + rng() % 236;          // some shorter than k
        std::string r = genome.substr(rng() % (genome.size() - len), len);
        if (rng() & 1) {
            std::reverse(r.begin(), r.end());
            for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
        }
        for (char& c : r) {
            const unsigned x = rng() % 1000;
            if (x < 4) c = base();
            else if (x == 4) c = 'N';
        }
        reads.push_back(r);
    }
    reads.push_back(std::string(250, 'A'));           // one k-mer many times over
    reads.push_back(std::string(250, 'T'));
    const ts::SequenceStore store = storeOf(reads, path);
    std::string novel(400, 'A');
    for (char& c : novel) c = base();
    const std::vector<std::string> extra = {genome.substr(100, 1500), novel, genome.substr(50, 20),
                                            genome.substr(3000, 300) + "N" + genome.substr(3301, 300)};

    for (int k : {21, 32, 33, 55, 64, 65, 77, 96, 97, 99, 127, 128}) {
        Counts readsOnly;
        uint64_t readsTotal = 0;
        for (const std::string& r : reads) addText(r, k, 1, readsOnly, readsTotal);
        for (uint32_t weight : {0u, 4u, 0xFFFFFFF0u}) {
            Counts all = readsOnly;
            uint64_t total = readsTotal;
            if (weight) for (const std::string& s : extra) addText(s, k, weight, all, total);
            for (int threads : {1, 3, 40}) {
                for (size_t shards : {size_t{0}, size_t{1}, size_t{701}}) {
                    const std::string tag = "k=" + std::to_string(k) + " weight=" + std::to_string(weight) +
                                            " T=" + std::to_string(threads) + " shards=" + std::to_string(shards);
                    ts::KmerCounter c(k, threads);
                    c.setShards(shards);
                    c.setReadsOnlyHistogram(weight != 0);
                    if (threads == 3) c.setRunBudget(20000);     // several passes over the reads
                    c.count(store, extra, weight);
                    check(!shards || c.shardCount() == shards, tag + ": shards used");
                    check(c.stats().totalKmers == total, tag + ": total");
                    check(c.stats().distinctKmers == all.size(), tag + ": distinct");
                    if (weight) check(c.stats().readsOnlyHistogram == histogramOf(readsOnly), tag + ": reads-only histogram");
                    size_t seen = 0, wrong = 0;
                    for (size_t s = 0; s < c.shardCount(); ++s) {
                        c.forEachInShard(s, [&](const ts::Kmer& km, uint32_t n) {
                            const auto it = all.find(km);
                            ++seen;
                            wrong += it == all.end() || it->second != n;
                        });
                    }
                    check(seen == all.size() && wrong == 0, tag + ": counts before extraction");
                    ts::KmerTable t;
                    const uint32_t cutoff = shards == 1 ? 1 : shards ? 3 : 2;
                    size_t miscounted = 0;                 // the index countOf() asks
                    if (threads == 3) for (const auto& e : all) miscounted += c.countOf(e.first) != e.second;
                    check(miscounted == 0 && c.countOf(ts::Kmer()) == (all.count(ts::Kmer()) ? all.at(ts::Kmer()) : 0), tag + ": countOf");
                    c.setTableByReference(threads != 1);
                    c.extractSolid(cutoff, t);
                    check(same(t, all, cutoff), tag + ": solid table");
                    if (threads != 1 && shards == 0) {     // words that stand in no read, and words taken out again
                        Counts held;
                        for (const auto& e : all) if (e.second >= cutoff) held[e.first] = static_cast<uint32_t>(e.second);
                        std::vector<ts::Kmer> words;
                        for (const auto& e : held) words.push_back(e.first);
                        for (size_t i = 0; i < words.size(); i += 3) { t.erase(words[i]); held.erase(words[i]); }
                        for (int i = 0; i < 3000; ++i) {
                            ts::Kmer x;
                            for (int j = 0; j < k; ++j) x = ts::pushBack(x, static_cast<int>(rng() & 3), k);
                            x = ts::canonical(x, k);
                            t.put(x, 7);
                            held[x] = 7;
                        }
                        for (size_t i = 0; i < words.size(); i += 6) { t.put(words[i], 9); held[words[i]] = 9; }
                        ts::KmerTable copy = t;
                        size_t met = 0, bad = 0;
                        copy.forEach([&](const ts::Kmer& x, uint32_t n) { const auto it = held.find(x); ++met; bad += it == held.end() || it->second != n; });
                        check(same(copy, held, 1) && met == held.size() && bad == 0, tag + ": table changed by hand");
                        for (size_t i = 0; i < copy.capacity(); ++i) bad += copy.countAt(i) != 0 && copy.slotOf(copy.keyAt(i)) != i;
                        check(bad == 0, tag + ": places");
                    }
                    check(c.stats().histogram == histogramOf(all), tag + ": histogram");
                }
            }
        }
        // Two calls add up, whatever the first one planned.
        Counts twice = readsOnly;
        uint64_t total = 0;
        for (const std::string& r : reads) addText(r, k, 1, twice, total);
        for (const std::string& s : extra) addText(s, k, 5, twice, total);
        ts::KmerCounter c(k, 4);
        c.setShards(3);
        c.count(store, {}, 0);
        c.count(store, extra, 5);
        check(c.stats().distinctKmers == twice.size() && c.stats().totalKmers == total, "second count: statistics");
        ts::KmerTable t;
        c.extractSolid(1, t);
        check(same(t, twice, 1), "second count: k=" + std::to_string(k));
    }

    // Texts beside the reads (mate_words.h): counted as reads, in every pass, and read from the letters that are kept, by the
    // counter and by the table, when the counter is gone.
    std::vector<std::string> pieces;
    for (int i = 0; i < 700; ++i) {
        std::string p(static_cast<size_t>(20 + rng() % 190), 'A');
        if (i % 3 == 0) for (char& c : p) c = base();
        else p = genome.substr(rng() % (genome.size() - p.size()), p.size());
        pieces.push_back(p);
        if (i % 5 == 0) pieces.push_back(p);
    }
    auto textsOf = [&](size_t from, size_t to) {
        std::vector<uint32_t> lengths;
        for (size_t i = from; i < to; ++i) lengths.push_back(static_cast<uint32_t>(pieces[i].size()));
        ts::SequenceStore s;
        s.makeRoom(lengths);
        for (size_t i = from; i < to; ++i) {
            std::vector<int8_t> t;
            for (char c : pieces[i]) t.push_back(static_cast<int8_t>(ts::baseCode(c)));
            s.put(i - from, t);
        }
        return s;
    };
    for (int k : {21, 32, 33, 64, 65, 99, 128}) {
        Counts alone;
        uint64_t aloneTotal = 0;
        for (const std::string& r : reads) addText(r, k, 1, alone, aloneTotal);
        for (const std::string& p : pieces) addText(p, k, 1, alone, aloneTotal);
        for (uint32_t weight : {0u, 4u}) {
            Counts all = alone;
            uint64_t total = aloneTotal;
            if (weight) for (const std::string& s : extra) addText(s, k, weight, all, total);
            for (int threads : {1, 3}) {
                for (bool passes : {false, true}) {          // 7 shards, one pass for each
                    for (bool inTwo : {false, true}) {       // the texts in two calls of count(), the reads in the first
                        const std::string tag = "texts: k=" + std::to_string(k) + " weight=" + std::to_string(weight) + " T=" + std::to_string(threads) +
                                                " passes=" + std::to_string(passes) + " calls=" + std::to_string(1 + inTwo);
                        ts::KmerTable t;
                        {
                            ts::KmerCounter c(k, threads);
                            c.setShards(7);
                            if (passes) c.setRunBudget(1);
                            c.setReadsOnlyHistogram(weight != 0 && !inTwo);
                            c.setMolecules(textsOf(0, inTwo ? pieces.size() / 2 : pieces.size()));
                            c.count(store, extra, weight);
                            if (inTwo) {
                                c.setMolecules(textsOf(pieces.size() / 2, pieces.size()));
                                c.count(store, {}, 0);
                            }
                            Counts want = all;
                            uint64_t wantTotal = total;
                            if (inTwo) for (const std::string& r : reads) addText(r, k, 1, want, wantTotal);
                            check(inTwo || c.stats().totalKmers == total, tag + ": total");
                            if (weight && !inTwo) check(c.stats().readsOnlyHistogram == histogramOf(alone), tag + ": reads-only histogram has the texts");
                            size_t miscounted = 0;
                            for (const auto& e : want) miscounted += c.countOf(e.first) != e.second;
                            check(miscounted == 0 && c.stats().distinctKmers == want.size(), tag + ": countOf");
                            c.setTableByReference(true);
                            c.extractSolid(1, t);
                        }
                        Counts want = all;
                        uint64_t wantTotal = 0;
                        if (inTwo) for (const std::string& r : reads) addText(r, k, 1, want, wantTotal);
                        check(same(t, want, 1), tag + ": table");
                    }
                }
            }
        }
    }

    {   // a memory limit already exceeded stops the count and says so
        ts::KmerCounter c(21, 4);
        c.setMemoryLimit(1 << 20);
        c.count(store, {}, 0);
        check(c.exceededMemory(), "limit below the resident size is reported");
        ts::KmerCounter d(21, 4);
        d.setMemoryLimit(ts::util::currentMemoryBytes() + (256LL << 20));
        d.count(store, {}, 0);
        check(!d.exceededMemory(), "limit above the need is not");
    }
    {   // random reads, almost every k-mer seen once: the counter stays near its 8 bytes per k-mer
        std::vector<std::string> noise(60000, std::string(150, 'A'));
        for (std::string& r : noise) for (char& c : r) c = base();
        const ts::SequenceStore big = storeOf(noise, path);
        const long long before = ts::util::currentMemoryBytes();
        ts::KmerCounter c(21, 2);
        c.setMemoryLimit(before + (160LL << 20));   // a table of whole k-mers needs over 300 MiB here
        c.count(big, {}, 0);
        const long long used = ts::util::currentMemoryBytes() - before;
        std::printf("  %llu k-mers held in %.0f MiB\n", static_cast<unsigned long long>(c.stats().distinctKmers),
                    static_cast<double>(used) / 1048576.0);
        check(!c.exceededMemory() && c.stats().distinctKmers > 7000000, "random reads are counted within a tight limit");
        check(used < (96LL << 20), "and held compactly");
    }

    std::remove(path.c_str());
    rmdir(dir);
    std::printf("test_counter_memory: %s (%d checks, %d failures)\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
