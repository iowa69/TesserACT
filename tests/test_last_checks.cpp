// The tables of the last steps in --meta (TESSERACT_LEAN): the choice of the short pieces, the check of the contig ends and the self-check answer the same as
// before, take less memory, and the self-check counts fewer words, or none, where there is no memory for all, and never ends a run.
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <new>
#include <random>
#include <regex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <unistd.h>

#include "test_env.h"
#include "p2_emitb.h"
#include "short_pieces.h"
#include "steady_sort.h"
#include "util.h"

namespace {
std::atomic<long long> inUse{0}, most{0};                // of everything that is taken with new
constexpr std::size_t kHead = 16;
void* take(std::size_t n) {
    char* p = static_cast<char*>(std::malloc(n + kHead));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const long long now = inUse += static_cast<long long>(n);
    for (long long m = most; now > m && !most.compare_exchange_weak(m, now);) {}
    return p + kHead;
}
void give(void* p) noexcept {
    if (!p) return;
    char* q = static_cast<char*>(p) - kHead;
    inUse -= static_cast<long long>(*reinterpret_cast<std::size_t*>(q));
    std::free(q);
}
}  // namespace
void* operator new(std::size_t n) { return take(n); }
void* operator new[](std::size_t n) { return take(n); }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }

using namespace ts;
using namespace ts::p2;
using std::string;
using std::vector;

namespace {

int checks = 0, failed = 0;
void check(bool ok, const string& what) { ++checks; if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); } }
std::mt19937_64 rng(20261230);
string dna(size_t n) { string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
void lean(bool on) { setenv("TESSERACT_LEAN", on ? "1" : "0", 1); }
template <class Fn> long long peakOf(Fn&& fn) { const long long before = inUse; most = before; fn(); return most - before; }

void fixedTable() {
    for (int round = 0; round < 40; ++round) {
        const size_t n = round < 3 ? static_cast<size_t>(round) : 1 + rng() % 5000;
        const int threads = 3;
        vector<uint64_t> keys, asked;
        for (size_t i = 0; i < n; ++i) keys.push_back(i && rng() % 4 == 0 ? keys[rng() % i] : rng() & kKMask);
        for (size_t i = 0; i < 3 * n + 5; ++i) asked.push_back(n && rng() % 2 ? keys[rng() % n] : rng() & kKMask);
        FixedCountTable a, b;
        b.expect(n);
        for (const uint64_t k : keys) a.addKey(k);
        secondlayer::parallel(n, threads, [&](size_t i) { b.addKey(keys[i]); });
        a.freeze(round % 2 == 0);
        b.freeze(round % 2 == 0, threads);
        for (int again = 0; again < 2; ++again) {
            secondlayer::parallel(asked.size(), threads, [&](size_t i) { a.hit(asked[i]); b.hit(asked[i]); });
            for (const uint64_t k : keys) { a.hitSerial(k); b.hitSerial(k); }
            bool same = a.size() == b.size();
            for (const uint64_t k : asked) same = same && a.contains(k) == b.contains(k) && a.count(k) == b.count(k);
            check(same, "a table that expects its keys answers like one that gathers them");
            if (again == 0) { a.resetCounts(); b.resetCounts(); }
        }
    }
    FixedCountTable full;
    full.expect(4);
    bool thrown = false;
    try { for (uint64_t k = 0; k < 100; ++k) full.addKey(k); } catch (const std::length_error&) { thrown = true; }
    check(thrown, "more keys than were said: an error, and no search without end");
}

using Words = std::map<uint64_t, std::pair<uint32_t, uint16_t>>;
Words wordsOf(const ShardedCountTable& t) { Words w; t.forEach([&](uint64_t k, uint32_t r, uint16_t a) { w[k] = {r, a}; }); return w; }

void give(ShardedCountTable& t, const vector<uint64_t>& keys, bool reads) {          // by three threads
    secondlayer::parallel(6, 3, [&](size_t part) {
        vector<vector<uint64_t>> by(ShardedCountTable::kShards);
        for (size_t i = part; i < keys.size(); i += 6) by[ShardedCountTable::shardOf(keys[i])].push_back(keys[i]);
        for (size_t s = 0; s < by.size(); ++s)
            for (size_t i = 0; i < by[s].size(); i += 100) {
                const size_t n = std::min<size_t>(100, by[s].size() - i);
                if (reads) t.addReadBatch(s, by[s].data() + i, n); else t.addAssemblyBatch(s, by[s].data() + i, n);
            }
    });
}

void sampledTable() {
    vector<uint64_t> of;                                  // one word in eight, as the callers give them
    while (of.size() < 300000) { const uint64_t k = rng() & kKMask; if (sqaSampled(k, 8)) of.push_back(k); }
    vector<uint64_t> reads, copies;
    for (size_t i = 0; i < 900000; ++i) reads.push_back(of[rng() % of.size()]);
    for (size_t i = 0; i < 200000; ++i) copies.push_back(of[rng() % 100000]);
    ShardedCountTable plain, small;
    small.keepSmall();
    for (ShardedCountTable* t : {&plain, &small}) { give(*t, copies, false); give(*t, reads, true); }
    const Words all = wordsOf(plain);
    check(all == wordsOf(small) && plain.distinct() == small.distinct() && small.sample() == 8 && !small.gaveUp(), "the small table holds the same words with the same counts");
    bool same = true;
    for (size_t i = 0; i < 20000; ++i) { const uint64_t k = i % 2 ? of[i] : rng() & kKMask; same = same && plain.readCount(k) == small.readCount(k); }
    check(same, "... and tells them");
    const double each = static_cast<double>(small.memoryBytes()) / static_cast<double>(small.distinct());
    check(each <= ShardedCountTable::kMostBytes, "... in 20 bytes a word at most: " + std::to_string(each));

    // counts beyond what a place holds, and those beyond every count
    const uint64_t deep = of[1], many = of[2];
    vector<uint64_t> same1(1000, deep), same2(1000, many);
    for (ShardedCountTable* t : {&plain, &small}) {
        for (int i = 0; i < 4300; ++i) t->addReadBatch(ShardedCountTable::shardOf(deep), same1.data(), same1.size());
        for (int i = 0; i < 3; ++i) t->addAssemblyBatch(ShardedCountTable::shardOf(many), same2.data(), same2.size());
    }
    Words a = wordsOf(plain), b = wordsOf(small);
    check(a == b && b[deep].first > 4300000 && b[many].second >= 3000, "counts beyond what a place holds");
    for (ShardedCountTable* t : {&plain, &small}) for (int i = 0; i < 70; ++i) t->addAssemblyBatch(ShardedCountTable::shardOf(many), same2.data(), same2.size());
    a = wordsOf(plain); b = wordsOf(small);
    check(a == b && b[many].second == 65535, "and the most that is ever told");
    vector<uint64_t> fresh;                               // the table grows with them in it
    while (fresh.size() < 200000) { const uint64_t k = rng() & kKMask; if (sqaSampled(k, 8)) fresh.push_back(k); }
    give(plain, fresh, true);
    give(small, fresh, true);
    check(wordsOf(plain) == wordsOf(small), "they stay when the table grows");

    // no room for all: one in 16, 32 or 64, each counted from the beginning
    const size_t held = all.size();
    for (const uint64_t want : {16, 32, 64}) {
        std::map<uint64_t, size_t> distinct;
        for (const auto& w : all) for (uint64_t s = 8; s <= 64; s *= 2) distinct[s] += sqaSampled(w.first, s);
        for (const size_t room : {distinct[want], distinct[want / 2] - 1}) {      // the least and the largest that ask for it
            ShardedCountTable t;
            t.keepSmall(room);
            give(t, copies, false);
            give(t, reads, true);
            Words left;
            for (const auto& w : all) if (sqaSampled(w.first, want)) left.insert(w);
            check(t.sample() == want && !t.gaveUp() && wordsOf(t) == left && t.distinct() == left.size(), "room for " + std::to_string(room) + " of " + std::to_string(held) + " words: one in " + std::to_string(want));
        }
    }
    ShardedCountTable none;
    none.keepSmall(100);
    give(none, copies, false);
    give(none, reads, true);
    check(none.gaveUp() && none.distinct() == 0 && none.memoryBytes() < 100000 && none.readCount(of[0]) == 0 && wordsOf(none).empty(), "no room for one in 64 either: given up, and nothing is kept");
}

void shortPieces() {
    for (int round = 0; round < 60; ++round) {
        vector<string> records, pieces;
        for (size_t i = 0; i < 1 + rng() % 5; ++i) records.push_back(dna(rng() % 3000));
        vector<char> skip;
        for (size_t i = 0; i < rng() % 40; ++i) {
            const string& r = records[rng() % records.size()];
            const size_t n = rng() % 220;
            string p = rng() % 3 == 0 || r.size() <= n ? dna(n) : r.substr(rng() % (r.size() - n), n);
            if (!pieces.empty() && rng() % 4 == 0) p = pieces[rng() % pieces.size()] + dna(rng() % 40);
            if (!p.empty() && rng() % 3 == 0) p[rng() % p.size()] = "ACGTNacgt"[rng() % 9];
            if (rng() % 3 == 0) p = p2::reverseComplement(p);
            pieces.push_back(p);
            if (round % 2) skip.push_back(rng() % 5 == 0);
        }
        lean(false);
        const vector<size_t> before = shortpieces::missing(records, pieces, skip, 3);
        lean(true);
        check(before == shortpieces::missing(records, pieces, skip, 3), "the same short pieces");
    }
    vector<string> records{dna(400000)}, pieces;
    size_t words = 0;
    while (words < 2200000) { pieces.push_back(dna(200)); words += 170; }          // more than a power of two of places holds at half its length
    lean(true);
    vector<size_t> chosen;
    const long long peak = peakOf([&] { chosen = shortpieces::missing(records, pieces, {}, 3); });
    const double each = static_cast<double>(peak - (4 << 20)) / static_cast<double>(words);       // but for the filter and the lists of the pieces
    check(chosen.size() == pieces.size() && each <= 19, "the choice of the short pieces takes " + std::to_string(each) + " bytes a word");
}

string textOf(const string& path) { std::ifstream f(path, std::ios::binary); std::stringstream s; s << f.rdbuf(); return s.str(); }

void wholeChecks(const string& dir) {
    // many short records, as a sample of many organisms has them, with reads over their ends, errors in the reads, and a deep piece that no record has
    vector<string> records, names;
    vector<double> covs;
    string r1, r2;
    size_t n = 0;
    const auto turned = [](const string& s) { return p2::reverseComplement(s); };
    const auto readsOf = [&](const string& g, size_t depth) {
        for (size_t i = 0; i < depth * g.size() / 200; ++i) {
            const size_t wide = 280 + rng() % 40;
            if (g.size() <= wide) continue;
            const string f = g.substr(rng() % (g.size() - wide), wide);
            string a = f.substr(0, 100), b = turned(f.substr(wide - 100));
            for (string* s : {&a, &b}) if (rng() % 2) (*s)[rng() % 100] = "ACGT"[rng() % 4];
            if (rng() % 2) a.swap(b);
            r1 += "@r" + std::to_string(n) + "/1\n" + a + "\n+\n" + string(100, 'I') + "\n";
            r2 += "@r" + std::to_string(n++) + "/2\n" + b + "\n+\n" + string(100, 'I') + "\n";
        }
    };
    for (size_t i = 0; i < 2500; ++i) {
        const string g = dna(700 + rng() % 600);
        readsOf(g, 8 + 8 * (rng() % 2));
        records.push_back(g.substr(rng() % 60, g.size() - 60 - rng() % 60));
        names.push_back("NODE_" + std::to_string(i + 1));
        covs.push_back(10);
    }
    for (size_t i = 0; i < 300; ++i) { records.push_back(dna(200)); names.push_back("NODE_" + std::to_string(2501 + i)); covs.push_back(2); }
    readsOf(dna(5000), 400);
    std::ofstream(dir + "/1.fq", std::ios::binary) << r1;
    std::ofstream(dir + "/2.fq", std::ios::binary) << r2;
    Library lib;
    lib.r1 = dir + "/1.fq";
    lib.r2 = dir + "/2.fq";
    SequenceStore store;
    QualityTrim trim;
    trim.enabled = false;
    store.setQualityTrim(trim);
    string err;
    check(store.load({lib}, 3, err), "the reads are loaded " + err);

    struct Out { string json, ends; vector<string> files, written; bool replaced = false; long long peak = 0; SelfQaResult qa; };
    const auto run = [&](const string& name) {
        Out o;
        EmitBRecords in;
        in.outDir = dir + "/" + name;
        std::filesystem::remove_all(in.outDir);
        std::filesystem::create_directories(in.outDir);
        in.seqs = &records;
        in.names = &names;
        in.covs = covs;
        in.shortPieces = {records[0].substr(0, 150), dna(120)};
        in.reads = &store;
        in.insert.mean = 300;
        in.insert.stddev = 12;
        in.insert.maxPlausible = 400;
        in.insert.usable = true;
        in.threads = 3;
        in.libraries = {lib};
        in.stretches = {records[1].substr(0, 280), records[2].substr(0, 280)};
        vector<size_t> tips;
        in.stretchTips = &tips;
        EmitBState st;
        st.opt.ends = st.opt.lowercase = st.opt.selfQa = true;
        o.peak = peakOf([&] { o.replaced = runEmitBRecords(in, st, o.written); });
        o.json = std::regex_replace(p2BlockJson(st), std::regex("\"(seconds|finish_seconds|table_bytes)\": [0-9.]+"), "");
        for (const char* f : {"ends.tsv", "p2_self_qa.tsv", "p2_self_qa.contigs.tsv", "p2_self_qa.missing_hi.tsv", "p2_self_qa.absent.bed"}) o.files.push_back(textOf(in.outDir + "/" + f));
        for (const size_t t : tips) o.ends += std::to_string(t) + " ";
        for (const string& e : st.edits) o.ends += e + "\n";
        o.qa = st.sqa;
        return o;
    };
    rng.seed(5);
    lean(false);
    const Out before = run("plain");
    rng.seed(5);
    lean(true);
    const Out after = run("lean");
    check(before.replaced && before.qa.ran && before.qa.alarm && before.files[0].size() > 100000 && !before.ends.empty(), "the checks have found something");
    check(before.json == after.json && before.files == after.files && before.written == after.written && before.ends == after.ends && after.replaced, "all that the last checks write is the same");
    std::printf("the last checks: %.1f MB, before %.1f MB\n", static_cast<double>(after.peak) / 1048576, static_cast<double>(before.peak) / 1048576);
    check(static_cast<double>(after.peak) < 0.7 * static_cast<double>(before.peak), "... and they take less: " + std::to_string(after.peak) + " of " + std::to_string(before.peak));

    // Less and less memory: the ends are the same, the self-check counts fewer words, and then none.
    size_t thinned = 0, without = 0, whole = 0;
    for (long long room = 166; room > 100 && !without; room -= 4) {
        util::allowMemory(util::currentMemoryBytes() + room * 1048576);
        const Out o = run("little");
        util::allowMemory(0);
        check(o.files[0] == before.files[0] && o.written == before.written && o.ends == before.ends, "with little memory the ends are the same");
        if (!o.qa.ran) {
            ++without;
            check(o.qa.error == "not enough memory" && o.files[1].empty() && o.json.find("\"self_qa_run\": 0") != string::npos, "the self-check is left out, and it is said");
        } else if (o.qa.sample == kSqaSample) {
            ++whole;
            check(o.json == before.json && o.files == before.files, "room enough: all of it");
        } else {
            ++thinned;
            const double part = static_cast<double>(o.qa.asmPos) * static_cast<double>(o.qa.sample) / (static_cast<double>(before.qa.asmPos) * 8);
            check(o.qa.alarm && part > 0.9 && part < 1.1 && o.json.find("\"sample\": " + std::to_string(o.qa.sample)) != string::npos && o.json.find("1 in " + std::to_string(o.qa.sample) + ";") != string::npos,
                  "one word in " + std::to_string(o.qa.sample) + ": the same finding, and it is said");
        }
    }
    std::printf("with less and less memory: %zu whole, %zu thinner, %zu without\n", whole, thinned, without);
    check(whole > 0 && thinned > 0 && without == 1, "all three were seen");
    bool said = false;
    for (const auto& l : util::stepsLeftOut()) said = said || l.first == "self-check";
    check(said, "report.json lists it among the steps left out");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const string dir = (std::filesystem::temp_directory_path() / ("tesseract-last-checks-" + std::to_string(getpid()))).string();
    std::filesystem::create_directories(dir);
    fixedTable();
    sampledTable();
    shortPieces();
    wholeChecks(dir);
    std::filesystem::remove_all(dir);
    std::printf("test_last_checks: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
