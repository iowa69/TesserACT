// TESSERACT_COPY_BASES: places the raw pairs on the finished records and hands them to the walk of copy_bases.h.
// A pair keeps all its places, near-equal ones included: the two-letter columns of a repeat are made of just those reads.
#include "copy_bases.h"
#include "worker_pool.h"

#include <zlib.h>

#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <utility>

#include "counters.h"
#include "envflags.h"
#include "memory_plan.h"
#include "reads_place.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"
#include "util.h"
#include "word_places.h"

namespace ts {
namespace copybases {
namespace {

constexpr int kSeed = 23, kStep = 6;             // every kStep-th word of a read looks for places
constexpr int kGood = 20;                        // quality of a letter that counts
constexpr double kMostMisses = 0.10;             // of the good letters of a read
constexpr int kLeastRead = 40;
constexpr int kStrangers = 2;                    // letters of a pair outside the two-letter columns that differ from the record
constexpr size_t kInsertPairs = 200000;
constexpr int kLongest = 3000;                   // insert

int code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; }

struct Read { std::string seq, qual; };          // along the record it is placed on, once placed
struct Pair { Read mate[2]; size_t number = 0, worker = 0; };       // number: in the order of the files; worker: which of the threads has it
Read turned(const Read& r) {
    Read t{std::string(r.seq.rbegin(), r.seq.rend()), std::string(r.qual.rbegin(), r.qual.rend())};
    for (char& c : t.seq) { const int b = code(c); c = b < 0 ? 'N' : "TGCA"[b]; }
    return t;
}

class File {
public:
    explicit File(const std::string& path) : g_(gzopen(path.c_str(), "rb")) { if (g_) gzbuffer(g_, 1u << 20); }
    ~File() { if (g_) gzclose(g_); }
    File(const File&) = delete;
    File& operator=(const File&) = delete;
    bool open() const { return g_ != nullptr; }
    // What the loader takes: blank lines between records, FASTA (its letters count as Q20, as in one_place.cpp) and lower case.
    bool next(Read& r) {
        while (head_.empty()) if (!line(head_)) return false;
        if (head_[0] == '>') {
            r.seq.clear();
            for (head_.clear(); line(head_) && (head_.empty() || head_[0] != '>'); head_.clear()) r.seq += head_;
            r.qual.assign(r.seq.size(), '5');
        } else {
            const bool whole = line(r.seq) && line(plus_) && line(r.qual) && r.seq.size() == r.qual.size();
            head_.clear();
            if (!whole) return false;
        }
        for (char& c : r.seq) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        return true;
    }

private:
    bool line(std::string& out) {
        out.clear();
        char buffer[4096];
        while (gzgets(g_, buffer, sizeof(buffer))) {
            out += buffer;
            if (out.back() != '\n') continue;
            while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) out.pop_back();
            return true;
        }
        return !out.empty();
    }
    gzFile g_;
    std::string head_, plus_;
};

struct Place { int piece = -1, start = 0, misses = 0; bool reverse = false; };
struct Placed { Place mate[2]; int misses() const { return mate[0].misses + mate[1].misses; } int piece() const { return mate[mate[0].piece < 0].piece; } };

class Library {                                  // the gap-free pieces of the records, and the pairs on them
public:
    Library(const std::vector<std::string>& records, const std::vector<certainty::Library>& files, int threads)
        : files_(files), threads_(std::max(1, threads)) {
        for (size_t r = 0; r < records.size(); ++r)
            for (size_t i = 0; i < records[r].size();) {
                size_t e = i;
                while (e < records[r].size() && code(records[r][e]) >= 0) ++e;
                if (e - i >= static_cast<size_t>(kSeed)) { text.push_back(records[r].substr(i, e - i)); home.push_back({r, i}); }
                i = e + 1;
            }
        size_t total = 0;
        for (const std::string& t : text) { first.push_back(total); total += t.size() + 1; }
        first.push_back(total);
        words_.reset(new WordPlaces(text, kSeed, threads_));
    }

    // Calls fn(pair, places of the pair) for the first `most` pairs. False when a file cannot be read. `touched`: of every pair, the turns in
    // which it is wanted as bits; one that is not wanted in this `turn` is passed over.
    bool each(size_t most, const std::function<void(const Pair&, const std::vector<Placed>&)>& fn, size_t* pairs = nullptr,
              const std::vector<uint64_t>* touched = nullptr, uint64_t turn = 0) const {
        std::mutex m;
        size_t file = 0, seen = 0, held = 0;           // held: pairs taken so far of a library that is in memory
        struct Taken { const certainty::HeldPairs* from = nullptr; size_t block = 0; };
        std::unique_ptr<File> one, two;
        bool good = true;
        auto fill = [&](std::vector<Pair>& batch, Taken& taken) {   // under the lock
            size_t n = 0;
            taken = Taken();
            while (n < batch.size() && good && seen < most) {
                if (!one) {
                    while (file < files_.size() && files_[file].r2.empty() && !files_[file].interleaved) ++file;   // single reads span nothing
                    if (file == files_.size()) break;
                    if (const certainty::HeldPairs* all = files_[file].packed()) {
                        if (n > 0) break;                                  // a block at a time, written out without the lock
                        if (held == all->pairs()) { ++file; held = 0; continue; }
                        taken = {all, held / certainty::HeldPairs::kBlock};
                        n = std::min(certainty::HeldPairs::kBlock, all->pairs() - held);
                        held += n;
                        n = std::min(n, most - seen);
                        seen += n;
                        break;
                    }
                    one.reset(new File(files_[file].r1));
                    if (!files_[file].interleaved) two.reset(new File(files_[file].r2));
                    if (!one->open() || (two && !two->open())) { good = false; break; }
                }
                if (one->next(batch[n].mate[0]) && (two ? *two : *one).next(batch[n].mate[1])) { ++n; ++seen; }
                else { one.reset(); two.reset(); ++file; }
            }
            return n;
        };
        WorkerPool pool;
        std::atomic<bool> memory{true};
        for (int t = 0; t < threads_; ++t) pool.emplace_back([&, t] {
            try {
                std::vector<Pair> batch(certainty::HeldPairs::kBlock);
                Taken taken;
                std::vector<Place> a, b;
                std::vector<Placed> places;
                for (size_t n, begin;;) {
                    { std::lock_guard<std::mutex> l(m); n = fill(batch, taken); begin = seen - n; }
                    if (!n) return;
                    if (taken.from) {
                        size_t i = 0;
                        taken.from->each(taken.block, n, [&](size_t mate, const char* letters, size_t length) {
                            Read& r = batch[i].mate[mate];
                            r.seq.assign(letters, length);
                            r.qual.assign(letters + length + 1, length);
                            i += mate;
                        });
                    }
                    for (size_t i = 0; i < n; ++i) {
                        if (touched && !((*touched)[begin + i] & turn)) continue;
                        batch[i].number = begin + i;
                        batch[i].worker = static_cast<size_t>(t);
                        find(batch[i].mate[0], a);
                        find(batch[i].mate[1], b);
                        match(batch[i], a, b, places);
                        if (!places.empty()) fn(batch[i], places);
                    }
                }
            } catch (const std::bad_alloc&) { memory = false; }
        });
        for (auto& t : pool) t.join();
        if (!memory) throw std::bad_alloc();
        if (pairs) *pairs = seen;
        return good;
    }

    bool learnInsert() {
        std::mutex m;
        low = -1; high = kLongest;
        if (!each(kInsertPairs, [&](const Pair& pair, const std::vector<Placed>& places) {
                if (places.size() != 1 || places[0].mate[0].piece < 0 || places[0].mate[1].piece < 0) return;
                const int d = insert(pair, places[0].mate[0], places[0].mate[1]);
                std::lock_guard<std::mutex> l(m);
                inserts.push_back(d);
            }) || inserts.size() < 1000) return false;
        ::steady::sort(inserts.begin(), inserts.end());
        low = inserts[inserts.size() / 500];
        high = inserts[inserts.size() - 1 - inserts.size() / 500];
        return true;
    }

    // Good letters of a placed pair, by position; where the mates overlap and differ there is none.
    void letters(const Pair& pair, const Placed& p, std::vector<Letter>& out) const {
        out.clear();
        for (int k = 0; k < 2; ++k) {
            const Place& at = p.mate[k];
            if (at.piece < 0) continue;
            const Read& raw = pair.mate[k];
            const int n = static_cast<int>(raw.seq.size()), length = static_cast<int>(text[static_cast<size_t>(at.piece)].size());
            for (int i = std::max(0, -at.start); i < n && at.start + i < length; ++i) {
                const size_t q = static_cast<size_t>(at.reverse ? n - 1 - i : i);
                const int b = code(raw.seq[q]);
                if (b >= 0 && raw.qual[q] - 33 >= kGood) out.push_back({at.start + i, static_cast<uint8_t>(at.reverse ? 3 - b : b), at.reverse});
            }
        }
        ::steady::sort(out.begin(), out.end(), [](const Letter& a, const Letter& b) { return a.position != b.position ? a.position < b.position : a.reverse < b.reverse; });
        size_t w = 0;
        for (size_t i = 0; i < out.size();) {
            const bool twice = i + 1 < out.size() && out[i + 1].position == out[i].position;
            if (!twice || out[i].base == out[i + 1].base) out[w++] = out[i];
            i += twice ? 2 : 1;
        }
        out.resize(w);
    }

    std::vector<std::string> text;
    std::vector<std::pair<size_t, size_t>> home;   // record and offset of each piece
    std::vector<size_t> first;                     // of each piece in a common count of positions
    std::vector<int> inserts;
    int low = 0, high = 0;

private:
    void find(const Read& read, std::vector<Place>& out) const {
        out.clear();
        const int n = static_cast<int>(read.seq.size());
        if (n < kLeastRead) return;
        std::vector<std::pair<int64_t, int>> starts;   // in the common count, and the piece
        struct Asked { uint64_t word, turnedHere; int from; };
        thread_local std::vector<Asked> asked;
        for (int side = 0; side < 2; ++side) {
            const Read r = side ? turned(read) : read;
            starts.clear();
            asked.clear();
            uint64_t w = 0, back = 0;
            for (int i = 0, valid = 0; i < n; ++i) {
                const int b = code(r.seq[static_cast<size_t>(i)]);
                if (b < 0) { valid = 0; continue; }
                WordPlaces::push(w, back, b, kSeed);
                const int from = i + 1 - kSeed;
                if (++valid < kSeed || (from % kStep && i != n - 1)) continue;
                asked.push_back({std::min(w, back), w <= back ? 0u : 1u, from});
            }
            for (int stage = 0; stage < 2; ++stage) for (const Asked& a : asked) words_->ahead(a.word, stage);
            for (const Asked& a : asked)
                for (auto [it, end] = words_->find(a.word); it != end; ++it) {
                    const uint64_t where = *it;
                    if ((where & 1) != a.turnedHere) continue;    // it stands there on the other strand
                    const size_t piece = static_cast<size_t>(where >> 33);
                    starts.push_back({static_cast<int64_t>(first[piece] + ((where >> 1) & 0xFFFFFFFFu)) - a.from, static_cast<int>(piece)});
                }
            ::steady::sort(starts.begin(), starts.end());
            starts.erase(std::unique(starts.begin(), starts.end()), starts.end());
            for (const auto& s : starts) {
                const std::string& t = text[static_cast<size_t>(s.second)];
                const int start = static_cast<int>(s.first - static_cast<int64_t>(first[static_cast<size_t>(s.second)]));
                const int limit = static_cast<int>(kMostMisses * n) + 1;
                int misses = 0, on = 0;
                for (int i = std::max(0, -start); i < n && start + i < static_cast<int>(t.size()) && misses <= limit; ++i) {
                    const char c = r.seq[static_cast<size_t>(i)];
                    if (code(c) < 0) continue;
                    ++on;
                    misses += c != t[static_cast<size_t>(start + i)] && r.qual[static_cast<size_t>(i)] - 33 >= kGood;
                }
                if (misses > limit || on < kLeastRead || misses > kMostMisses * on + 1) continue;
                Place p;
                p.piece = s.second; p.start = start; p.misses = misses; p.reverse = side == 1;
                out.push_back(p);
            }
        }
    }
    static int insert(const Pair& pair, const Place& a, const Place& b) {
        const Place &f = a.reverse ? b : a, &r = a.reverse ? a : b;
        return r.start + static_cast<int>(pair.mate[a.reverse ? 0 : 1].seq.size()) - f.start;
    }
    // Both mates in order and at a possible distance; if they fit nowhere, one mate whose partner must have left the piece.
    void match(const Pair& pair, const std::vector<Place>& a, const std::vector<Place>& b, std::vector<Placed>& out) const {
        out.clear();
        if (low < 0) {                             // the inserts are being learned
            if (a.size() == 1 && b.size() == 1 && a[0].piece == b[0].piece && a[0].reverse != b[0].reverse) {
                const int d = insert(pair, a[0], b[0]);
                if (d > 0 && d < high) out.push_back({{a[0], b[0]}});
            }
            return;
        }
        for (const Place& x : a) for (const Place& y : b) {
            if (x.piece != y.piece || x.reverse == y.reverse) continue;
            const int d = insert(pair, x, y);
            const Place &f = x.reverse ? y : x, &r = x.reverse ? x : y;
            if (d >= low && d <= high && r.start >= f.start - 5) out.push_back({{x, y}});
        }
        if (!out.empty()) return;
        auto alone = [&](const Place& p, int k) {
            const int length = static_cast<int>(text[static_cast<size_t>(p.piece)].size());
            if (!p.reverse ? p.start + high > length : p.start + static_cast<int>(pair.mate[k].seq.size()) - high < 0) {
                Placed x;
                x.mate[k] = p;
                out.push_back(x);
            }
        };
        for (const Place& p : a) alone(p, 0);
        for (const Place& p : b) alone(p, 1);
    }

    std::vector<certainty::Library> files_;
    int threads_;
    std::unique_ptr<const WordPlaces> words_;      // of the pieces
};

// In a tandem repeat one mate stands still and the other has several places beside it: such a pair is tied to the flank,
// but not to one of the repeat's units.
bool slips(const Placed& p, const std::vector<Placed>& all) {
    auto same = [](const Place& a, const Place& b) { return a.piece == b.piece && a.start == b.start && a.reverse == b.reverse; };
    for (const Placed& q : all) if (q.piece() == p.piece() && same(p.mate[0], q.mate[0]) != same(p.mate[1], q.mate[1])) return true;
    return false;
}

// The placements over the pieces from .. to - 1 until all are found: 32 bytes for one and 4 for each of its letters, where a Fragment
// takes three times that. Several threads may add.
class Placements {
public:
    static constexpr int kMostBytes = 36;        // for a letter
    Placements(size_t from, size_t to) : from_(from), to_(to), shards_(kShards) {}

    void add(size_t piece, const Fragment& f, const std::vector<Column>& columns) {
        thread_local std::vector<uint32_t> x;    // piece, the stretches of the mates, number of letters, letters: column << 3 | base << 1 | strand
        x.assign({static_cast<uint32_t>(piece), static_cast<uint32_t>(f.from[0]), static_cast<uint32_t>(f.to[0]), static_cast<uint32_t>(f.from[1]), static_cast<uint32_t>(f.to[1]),
                  static_cast<uint32_t>(f.letters.size())});
        auto c = columns.begin();
        for (const Letter& l : f.letters) {
            c = std::lower_bound(c, columns.end(), l.position, [](const Column& a, int32_t p) { return a.position < p; });
            x.push_back(static_cast<uint32_t>(c - columns.begin()) << 3 | static_cast<uint32_t>(l.base) << 1 | (l.reverse ? 1u : 0u));
        }
        Shard& s = shards_[(piece - from_) % kShards];
        std::lock_guard<std::mutex> l(s.lock);
        if (s.blocks.empty() || s.blocks.back().size() + x.size() > s.blocks.back().capacity()) { s.blocks.emplace_back(); s.blocks.back().reserve(std::max(kBlock, x.size())); }
        s.blocks.back().insert(s.blocks.back().end(), x.begin(), x.end());
    }
    void group(int threads) {                    // once, when all have been added: before of()
        secondlayer::parallel(kShards, threads, [&](size_t i) {
            Shard& s = shards_[i];
            s.begin.assign((to_ - from_) / kShards + 3, 0);
            each(s, [&](const uint32_t* x) { ++s.begin[(*x - from_) / kShards + 2]; });
            for (size_t p = 1; p < s.begin.size(); ++p) s.begin[p] += s.begin[p - 1];
            s.list.resize(s.begin.back());
            each(s, [&](const uint32_t* x) { s.list[s.begin[(*x - from_) / kShards + 1]++] = x; });
        });
    }
    // Those of a piece, in no order that means anything.
    std::vector<Fragment> of(size_t piece, const std::vector<Column>& columns) const {
        const Shard& s = shards_[(piece - from_) % kShards];
        const size_t p = (piece - from_) / kShards;
        std::vector<Fragment> out(s.begin[p + 1] - s.begin[p]);
        for (size_t i = 0; i < out.size(); ++i) {
            const uint32_t* x = s.list[s.begin[p] + i];
            for (int k = 0; k < 2; ++k) { out[i].from[k] = static_cast<int32_t>(x[1 + 2 * k]); out[i].to[k] = static_cast<int32_t>(x[2 + 2 * k]); }
            out[i].letters.reserve(x[5]);
            for (uint32_t l = 0; l < x[5]; ++l) out[i].letters.push_back({columns[x[6 + l] >> 3].position, static_cast<uint8_t>(x[6 + l] >> 1 & 3), (x[6 + l] & 1) != 0});
        }
        return out;
    }

private:
    static constexpr size_t kShards = 64, kBlock = 1u << 18;
    struct Shard {
        std::mutex lock;
        std::vector<std::vector<uint32_t>> blocks;
        std::vector<const uint32_t*> list;       // the placements by piece ...
        std::vector<size_t> begin;               // ... and where those of each piece begin
    };
    template <class Fn> static void each(const Shard& s, const Fn& fn) {
        for (const auto& b : s.blocks) for (size_t i = 0; i < b.size(); i += 6 + b[i + 5]) fn(&b[i]);
    }
    size_t from_, to_;
    std::vector<Shard> shards_;
};
size_t placementRoom = 0;                        // bytes for the placements held at a time (holdPlacements); 0 = half a GB, or more where the run has needed more before

double median(std::vector<int> v) {
    if (v.empty()) return 0;
    std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(v.size() / 2), v.end());
    return v[v.size() / 2];
}

}  // namespace

int mode() { return static_cast<int>(env::integer("TESSERACT_COPY_BASES", 0)); }
void holdPlacements(size_t bytes) { placementRoom = bytes; }

Stats run(std::vector<std::string>& records, const std::vector<certainty::Library>& libraries, int threads, bool act,
          std::vector<Change>& changes) {
    const auto begun = std::chrono::steady_clock::now();
    readsplace::again(libraries, memplan::Work::Copies, "the letters of copies");
    Stats s;
    changes.clear();
    auto done = [&](const char* idle) {
        s.idle = idle;
        s.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
        return s;
    };
    util::giveBackMemory();
    size_t total = 0;
    for (const std::string& r : records) total += r.size() + 1;
    if (total >= UINT32_MAX) return done("records too long");
    Library lib(records, libraries, threads);
    if (!lib.learnInsert()) return done("no usable pairs");
    s.insertLow = lib.low; s.insertHigh = lib.high;
    const size_t pieces = lib.text.size(), positions = lib.first.back();

    // Letters over each position, pairs whose best places include it, and those with this best place only. And of each pair with a place the
    // positions from the first to the last that its letters cover: only the pairs over a column are placed again.
    Counters letterCount(4 * positions), bestCount(positions), onlyCount(positions);
    struct Covers { uint32_t pair, from, to; };
    std::vector<std::vector<Covers>> covers(static_cast<size_t>(std::max(1, threads)));
    const util::Timer pass;
    if (!lib.each(SIZE_MAX, [&](const Pair& pair, const std::vector<Placed>& places) {
            thread_local std::vector<Letter> seen;
            int least = INT32_MAX, bests = 0;
            for (const Placed& p : places) least = std::min(least, p.misses());
            for (const Placed& p : places) bests += p.misses() == least;
            Covers here{static_cast<uint32_t>(pair.number), UINT32_MAX, 0};
            for (const Placed& p : places) {
                lib.letters(pair, p, seen);
                const size_t from = lib.first[static_cast<size_t>(p.piece())];
                if (!seen.empty()) {
                    here.from = std::min(here.from, static_cast<uint32_t>(from + static_cast<size_t>(seen.front().position)));
                    here.to = std::max(here.to, static_cast<uint32_t>(from + static_cast<size_t>(seen.back().position) + 1));
                }
                for (const Letter& l : seen) {
                    const size_t at = from + static_cast<size_t>(l.position);
                    letterCount.add(4 * at + l.base);
                    if (p.misses() != least) continue;
                    bestCount.add(at);
                    if (bests == 1) onlyCount.add(at);
                }
            }
            if (here.from < here.to) covers[pair.worker].push_back(here);
        }, &s.pairs)) return done("reads unreadable");
    const double passSeconds = pass.elapsed();
    if (s.pairs > UINT32_MAX) return done("too many pairs");

    constexpr int kMost = 60000;
    auto letter = [&](size_t at, size_t b) { return std::min(static_cast<int>(letterCount[4 * at + b]), kMost); };
    auto best = [&](size_t at) { return std::min(static_cast<int>(bestCount[at]), kMost); };
    auto only = [&](size_t at) { return std::min(static_cast<int>(onlyCount[at]), kMost); };
    auto written = [&](size_t p, size_t i) { return static_cast<uint8_t>(code(lib.text[p][i])); };
    auto own = [&](size_t at) { return best(at) > 0 && only(at) >= 0.95 * best(at); };
    std::vector<std::vector<Column>> columns(pieces);
    std::vector<uint8_t> two(positions, 0);
    std::vector<int> all;
    std::vector<double> depth(pieces, 0);
    std::vector<std::vector<int>> depths(pieces);
    secondlayer::parallel(pieces, threads, [&](size_t p) {
        std::vector<int>& here = depths[p];
        for (size_t i = 0, at = lib.first[p]; i < lib.text[p].size(); ++i, ++at) {
            const uint8_t w = written(p, i);
            int other = 0;
            for (uint8_t b = 0; b < 4; ++b) if (b != w) other = std::max(other, letter(at, b));
            if (other >= 3 && other >= 0.06 * (letter(at, w) + other)) { two[at] = 1; columns[p].push_back({static_cast<int32_t>(i), w}); }
            if (i % 10 == 0 && own(at)) here.push_back(only(at));
        }
        if (here.size() >= 100) depth[p] = median(here);
    });
    for (const auto& here : depths) all.insert(all.end(), here.begin(), here.end());
    s.depth = median(all);
    if (s.depth < 5) return done("depth below 5");
    for (double& d : depth) if (d == 0) d = s.depth;

    // Sequence held once: placed uniquely, at the depth of one copy, in runs long enough. Near an end or a gap the
    // other copies may lie beyond it, unseen, so a run must be longer there.
    std::vector<std::vector<int32_t>> unique(pieces);   // of the pieces with columns: unique letters before each position
    std::vector<int32_t> uniqueIn(pieces, 0);
    std::vector<double> relative;
    double held = 0, bases = 0;
    std::vector<std::vector<double>> relatives(pieces);
    secondlayer::parallel(pieces, threads, [&](size_t p) {
        const int n = static_cast<int>(lib.text[p].size());
        std::vector<char> u(static_cast<size_t>(n), 0);
        for (int i = 0; i < n; ++i) {
            const size_t at = lib.first[p] + static_cast<size_t>(i);
            u[static_cast<size_t>(i)] = own(at) && best(at) >= 0.25 * depth[p] && best(at) <= 1.6 * depth[p];
        }
        for (int i = 0; i < n;) {
            if (!u[static_cast<size_t>(i)]) { ++i; continue; }
            int e = i;
            for (int j = i, gap = 0; j < n && gap <= 10; ++j) { if (u[static_cast<size_t>(j)]) { gap = 0; e = j + 1; } else ++gap; }
            if (e - i < (i < lib.high || e > n - lib.high ? 1000 : 200)) std::fill(u.begin() + i, u.begin() + e, 0);
            i = e;
        }
        uniqueIn[p] = static_cast<int32_t>(std::count(u.begin(), u.end(), 1));
        if (!columns[p].empty()) unique[p].assign(static_cast<size_t>(n) + 1, 0);
        for (int i = 0; i < n && !columns[p].empty(); ++i) unique[p][static_cast<size_t>(i) + 1] = unique[p][static_cast<size_t>(i)] + u[static_cast<size_t>(i)];
        for (int i = 0; i < n; i += 300) if (u[static_cast<size_t>(i)]) relatives[p].push_back(best(lib.first[p] + static_cast<size_t>(i)) / depth[p]);
    });
    for (size_t p = 0; p < pieces; ++p) {
        relative.insert(relative.end(), relatives[p].begin(), relatives[p].end());
        held += uniqueIn[p]; bases += static_cast<double>(lib.text[p].size());
    }
    s.unique = bases > 0 ? held / bases : 0;
    if (relative.size() < 100) return done("too little unique sequence");

    Law law;
    ::steady::sort(relative.begin(), relative.end());
    {
        const size_t a = relative.size() / 50, b = relative.size() - a;
        double mean = 0, variance = 0;
        for (size_t i = a; i < b; ++i) mean += relative[i] / static_cast<double>(b - a);
        for (size_t i = a; i < b; ++i) variance += (relative[i] - mean) * (relative[i] - mean) / static_cast<double>(b - a);
        const double spread = variance / (mean * mean) - 1 / s.depth;   // without the counting part
        law.shape = s.shape = spread <= 0.02 ? 50 : std::max(2.0, 1 / spread);
    }
    {
        const size_t most = static_cast<size_t>(lib.high);
        int read = 0;
        std::vector<int> lengths;
        std::mutex m;
        lib.each(20000, [&](const Pair& pair, const std::vector<Placed>&) { std::lock_guard<std::mutex> l(m); lengths.push_back(static_cast<int>(pair.mate[0].seq.size())); });
        read = static_cast<int>(median(lengths));
        law.share.assign(most + 1, 0);
        for (size_t q = 1; q < 100; ++q) {       // a site at offset o of a fragment is read when it lies in a mate
            const int d = lib.inserts[lib.inserts.size() * q / 100];
            for (int o = 0; o < d && o <= lib.high; ++o) if (o < read || o >= d - read) law.share[static_cast<size_t>(o)] += 1;
        }
        for (size_t i = most; i-- > 0;) law.share[i] += law.share[i + 1];
        const double whole = law.share[0];
        for (double& x : law.share) x *= 0.8 / whole;   // some good letters are missing, some pairs find no place
    }

    // The placements over the columns are kept for as many pieces at a time as there is room for, and the reads are gone through once for each
    // such stretch turn[i] .. turn[i + 1]. A placement has a letter at one column at least, so the letters there say how many can come. The
    // first time the pairs over a column are placed again and marked with the turns that need them.
    std::vector<size_t> turn{0};
    {
        double room = static_cast<double>(placementRoom ? placementRoom : util::roomBelowPeak(size_t{1} << 29)), held = 0, whole = 0, largest = 0;
        std::vector<double> bytes(pieces, 0);
        for (size_t p = 0; p < pieces; ++p) {
            for (const Column& c : columns[p]) for (size_t b = 0; b < 4; ++b) bytes[p] += letter(lib.first[p] + static_cast<size_t>(c.position), b) * Placements::kMostBytes;
            whole += bytes[p];
            largest = std::max(largest, bytes[p]);
        }
        const bool lean = !placementRoom && memplan::lean();
        if (lean) room = memplan::roomInTurns(room, whole, largest);
        for (size_t p = 0; p < pieces; ++p) {
            if (held + bytes[p] > room && held > 0) { turn.push_back(p); held = 0; }
            held += bytes[p];
        }
        if (held > 0) turn.push_back(pieces);
        std::fprintf(stderr, "[memory] copies: %zu turn%s, room for placements %.0f MB, free %.0f MB\n", turn.size() - 1, turn.size() == 2 ? "" : "s", room / 1048576.0,
                     static_cast<double>(util::freeMemoryBytes()) / 1048576.0);
        const std::string slow = memplan::manyTurns("the look at the letters of copies", turn.size() - 1, turn.size() - 1, passSeconds, whole, room, static_cast<double>(util::freeMemoryBytes()));
        if (lean && !slow.empty()) std::fprintf(stderr, "%s\n", slow.c_str());
        letterCount.clear();
        bestCount.clear();
        onlyCount.clear();
    }
    std::vector<std::vector<Verdict>> verdicts(pieces);
    const size_t turns = turn.size() - 1, together = (turns + 63) / 64;        // turns that share a bit
    std::vector<uint64_t> touched(s.pairs, 0);
    {
        std::vector<uint32_t> at;                  // all columns, ascending
        for (size_t p = 0; p < pieces; ++p) for (const Column& c : columns[p]) at.push_back(static_cast<uint32_t>(lib.first[p] + static_cast<size_t>(c.position)));
        secondlayer::parallel(covers.size(), threads, [&](size_t t) {
            for (const Covers& c : covers[t]) {
                const auto next = std::lower_bound(at.begin(), at.end(), c.from);
                if (next != at.end() && *next < c.to) touched[c.pair] = 1;
            }
            std::vector<Covers>().swap(covers[t]);
        });
    }
    const auto bitOf = [&](size_t piece) { return uint64_t{1} << (static_cast<size_t>(std::upper_bound(turn.begin(), turn.end(), piece) - turn.begin()) - 1) / together; };
    for (size_t i = 0; i < turns; ++i) {
        Placements kept(turn[i], turn[i + 1]);
        if (!lib.each(SIZE_MAX, [&](const Pair& pair, const std::vector<Placed>& places) {
                thread_local std::vector<Letter> seen;
                thread_local Fragment f;
                for (const Placed& p : places) {
                    const size_t piece = static_cast<size_t>(p.piece());
                    if (columns[piece].empty()) continue;
                    if (i == 0) touched[pair.number] |= bitOf(piece);
                    if (piece < turn[i] || piece >= turn[i + 1] || slips(p, places)) continue;
                    lib.letters(pair, p, seen);
                    f.letters.clear();
                    int strangers = 0;
                    for (const Letter& l : seen) {
                        if (two[lib.first[piece] + static_cast<size_t>(l.position)]) f.letters.push_back(l);
                        else strangers += l.base != written(piece, static_cast<size_t>(l.position));
                    }
                    if (f.letters.empty() || strangers > kStrangers) continue;
                    for (int k = 0; k < 2; ++k) {
                        f.from[k] = f.to[k] = 0;
                        if (p.mate[k].piece < 0) continue;
                        f.from[k] = std::max(0, p.mate[k].start);
                        f.to[k] = std::min(static_cast<int>(lib.text[piece].size()), p.mate[k].start + static_cast<int>(pair.mate[k].seq.size()));
                    }
                    kept.add(piece, f, columns[piece]);
                }
            }, nullptr, &touched, i > 0 ? bitOf(turn[i]) : 1)) return done("reads unreadable");
        kept.group(threads);
        secondlayer::parallel(turn[i + 1] - turn[i], threads, [&](size_t q) {
            const size_t p = turn[i] + q;
            if (!columns[p].empty()) verdicts[p] = judge(columns[p], kept.of(p, columns[p]), unique[p], depth[p], law);
        });
    }
    for (size_t p = 0; p < pieces; ++p)
        for (size_t j = 0; j < columns[p].size(); ++j) {
            const Verdict& v = verdicts[p][j];
            ++s.columns;
            ++(v.state == 'R' ? s.stands : v.state == 'X' ? s.clashes : v.state == '?' ? s.open : s.refuted);
            if (v.state != 'N') continue;
            Change c;
            c.record = lib.home[p].first;
            c.position = lib.home[p].second + static_cast<size_t>(columns[p][j].position);
            c.from = "ACGT"[columns[p][j].written];
            c.to = "ACGT"[v.letter];
            c.why = v;
            if (act) records[c.record][c.position] = c.to;
            changes.push_back(c);
        }
    return done("");
}

void log(const Stats& s, const std::vector<Change>& changes, bool act) {
    for (const Change& c : changes) {
        const Finding& f = c.why.left.odds < c.why.right.odds ? c.why.left : c.why.right;
        std::fprintf(stderr, "[copy-bases] %s record=%zu position=%zu %c>%c log10_odds=%.1f for_written=%d for_new=%d span=%d expected=%.1f other_side=%.1f written_from_elsewhere=%d/%d\n",
                     act ? "write" : "would-write", c.record, c.position, c.from, c.to, -f.odds, f.written, f.against, f.span, f.expected,
                     -std::max(c.why.left.odds, c.why.right.odds), c.why.away, c.why.away + c.why.home);
    }
    std::fprintf(stderr, "[copy-bases] pairs=%zu insert=%d-%d depth=%.0f shape=%.1f unique=%.3f two_letter_columns=%zu stands=%zu open=%zu clash=%zu refuted=%zu changed=%zu seconds=%.1f%s%s\n",
                 s.pairs, s.insertLow, s.insertHigh, s.depth, s.shape, s.unique, s.columns, s.stands, s.open, s.clashes, s.refuted, act ? changes.size() : 0, s.seconds,
                 s.idle.empty() ? "" : " idle=", s.idle.c_str());
}

}  // namespace copybases
}  // namespace ts
