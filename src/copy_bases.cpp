// TESSERACT_COPY_BASES: places the raw pairs on the finished records and hands them to the walk of copy_bases.h.
// A pair keeps all its places, near-equal ones included: the two-letter columns of a repeat are made of just those reads.
#include "copy_bases.h"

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

#include "envflags.h"
#include "steady_sort.h"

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
uint32_t bucket(uint64_t word) { return static_cast<uint32_t>((word * 0x9E3779B97F4A7C15ull) >> 42); }

struct Read { std::string seq, qual; };          // along the record it is placed on, once placed
struct Pair { Read mate[2]; };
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
    bool next(Read& r) { std::string skip; return line(skip) && line(r.seq) && line(skip) && line(r.qual) && r.seq.size() == r.qual.size(); }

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
        words_.reserve(total);
        for (size_t p = 0; p < text.size(); ++p) {
            uint64_t w = 0;
            for (size_t i = 0; i < text[p].size(); ++i) {
                w = (w << 2 | static_cast<uint64_t>(code(text[p][i]))) & kMask;
                if (i + 1 >= static_cast<size_t>(kSeed)) words_.push_back({w, static_cast<uint32_t>(first[p] + i + 1 - kSeed)});
            }
        }
        ::steady::sort(words_.begin(), words_.end(), [](const Word& a, const Word& b) {
            const uint32_t x = bucket(a.word), y = bucket(b.word);
            return x != y ? x < y : a.word != b.word ? a.word < b.word : a.at < b.at;
        });
        bucket_.assign((1u << 22) + 1, 0);
        for (const Word& w : words_) ++bucket_[bucket(w.word) + 1];
        for (size_t i = 1; i < bucket_.size(); ++i) bucket_[i] += bucket_[i - 1];
    }

    // Calls fn(pair, places of the pair) for the first `most` pairs. False when a file cannot be read.
    bool each(size_t most, const std::function<void(const Pair&, const std::vector<Placed>&)>& fn, size_t* pairs = nullptr) const {
        std::mutex m;
        size_t file = 0, seen = 0;
        std::unique_ptr<File> one, two;
        bool good = true;
        auto fill = [&](std::vector<Pair>& batch) {   // under the lock
            size_t n = 0;
            while (n < batch.size() && good && seen < most) {
                if (!one) {
                    while (file < files_.size() && files_[file].r2.empty() && !files_[file].interleaved) ++file;   // single reads span nothing
                    if (file == files_.size()) break;
                    one.reset(new File(files_[file].r1));
                    if (!files_[file].interleaved) two.reset(new File(files_[file].r2));
                    if (!one->open() || (two && !two->open())) { good = false; break; }
                }
                if (one->next(batch[n].mate[0]) && (two ? *two : *one).next(batch[n].mate[1])) { ++n; ++seen; }
                else { one.reset(); two.reset(); ++file; }
            }
            return n;
        };
        std::vector<std::thread> pool;
        std::atomic<bool> memory{true};
        for (int t = 0; t < threads_; ++t) pool.emplace_back([&] {
            try {
                std::vector<Pair> batch(2048);
                std::vector<Place> a, b;
                std::vector<Placed> places;
                for (size_t n;;) {
                    { std::lock_guard<std::mutex> l(m); n = fill(batch); }
                    if (!n) return;
                    for (size_t i = 0; i < n; ++i) {
                        find(batch[i].mate[0], a);
                        find(batch[i].mate[1], b);
                        match(batch[i], a, b, places);
                        if (!places.empty()) fn(batch[i], places);
                    }
                }
            } catch (const std::bad_alloc&) { memory = false; }
        });
        for (std::thread& t : pool) t.join();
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
    struct Word { uint64_t word; uint32_t at; };
    static constexpr uint64_t kMask = (1ull << (2 * kSeed)) - 1;

    void find(const Read& read, std::vector<Place>& out) const {
        out.clear();
        const int n = static_cast<int>(read.seq.size());
        if (n < kLeastRead) return;
        std::vector<std::pair<int64_t, int>> starts;   // in the common count, and the piece
        for (int side = 0; side < 2; ++side) {
            const Read r = side ? turned(read) : read;
            starts.clear();
            uint64_t w = 0;
            for (int i = 0, valid = 0; i < n; ++i) {
                const int b = code(r.seq[static_cast<size_t>(i)]);
                if (b < 0) { valid = 0; continue; }
                w = (w << 2 | static_cast<uint64_t>(b)) & kMask;
                const int from = i + 1 - kSeed;
                if (++valid < kSeed || (from % kStep && i != n - 1)) continue;
                const uint32_t h = bucket(w);
                const auto end = words_.begin() + bucket_[h + 1];
                for (auto it = std::lower_bound(words_.begin() + bucket_[h], end, w, [](const Word& x, uint64_t y) { return x.word < y; }); it != end && it->word == w; ++it)
                    starts.push_back({static_cast<int64_t>(it->at) - from, static_cast<int>(std::upper_bound(first.begin(), first.end(), it->at) - first.begin()) - 1});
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
    std::vector<Word> words_;
    std::vector<uint32_t> bucket_;
};

// In a tandem repeat one mate stands still and the other has several places beside it: such a pair is tied to the flank,
// but not to one of the repeat's units.
bool slips(const Placed& p, const std::vector<Placed>& all) {
    auto same = [](const Place& a, const Place& b) { return a.piece == b.piece && a.start == b.start && a.reverse == b.reverse; };
    for (const Placed& q : all) if (q.piece() == p.piece() && same(p.mate[0], q.mate[0]) != same(p.mate[1], q.mate[1])) return true;
    return false;
}

double median(std::vector<int> v) {
    if (v.empty()) return 0;
    std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(v.size() / 2), v.end());
    return v[v.size() / 2];
}
void count(std::atomic<uint16_t>& x) { if (x.load(std::memory_order_relaxed) < 60000) x.fetch_add(1, std::memory_order_relaxed); }

}  // namespace

int mode() { return static_cast<int>(env::integer("TESSERACT_COPY_BASES", 0)); }

Stats run(std::vector<std::string>& records, const std::vector<certainty::Library>& libraries, int threads, bool act,
          std::vector<Change>& changes) {
    const auto begun = std::chrono::steady_clock::now();
    Stats s;
    changes.clear();
    auto done = [&](const char* idle) {
        s.idle = idle;
        s.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
        return s;
    };
    size_t total = 0;
    for (const std::string& r : records) total += r.size() + 1;
    if (total >= UINT32_MAX) return done("records too long");
    Library lib(records, libraries, threads);
    if (!lib.learnInsert()) return done("no usable pairs");
    s.insertLow = lib.low; s.insertHigh = lib.high;
    const size_t pieces = lib.text.size(), positions = lib.first.back();

    // Letters over each position, pairs whose best places include it, and those with this best place only.
    std::vector<std::array<std::atomic<uint16_t>, 4>> letter(positions);
    std::vector<std::atomic<uint16_t>> best(positions), only(positions);
    if (!lib.each(SIZE_MAX, [&](const Pair& pair, const std::vector<Placed>& places) {
            thread_local std::vector<Letter> seen;
            int least = INT32_MAX, bests = 0;
            for (const Placed& p : places) least = std::min(least, p.misses());
            for (const Placed& p : places) bests += p.misses() == least;
            for (const Placed& p : places) {
                lib.letters(pair, p, seen);
                const size_t from = lib.first[static_cast<size_t>(p.piece())];
                for (const Letter& l : seen) {
                    const size_t at = from + static_cast<size_t>(l.position);
                    count(letter[at][l.base]);
                    if (p.misses() != least) continue;
                    count(best[at]);
                    if (bests == 1) count(only[at]);
                }
            }
        }, &s.pairs)) return done("reads unreadable");

    auto written = [&](size_t p, size_t i) { return static_cast<uint8_t>(code(lib.text[p][i])); };
    auto own = [&](size_t at) { return best[at] > 0 && only[at] >= 0.95 * best[at]; };
    std::vector<std::vector<Column>> columns(pieces);
    std::vector<uint8_t> two(positions, 0);
    std::vector<int> all;
    std::vector<double> depth(pieces, 0);
    for (size_t p = 0; p < pieces; ++p) {
        std::vector<int> here;
        for (size_t i = 0, at = lib.first[p]; i < lib.text[p].size(); ++i, ++at) {
            const uint8_t w = written(p, i);
            int other = 0;
            for (uint8_t b = 0; b < 4; ++b) if (b != w) other = std::max<int>(other, letter[at][b]);
            if (other >= 3 && other >= 0.06 * (letter[at][w] + other)) { two[at] = 1; columns[p].push_back({static_cast<int32_t>(i), w}); }
            if (i % 10 == 0 && own(at)) here.push_back(only[at]);
        }
        all.insert(all.end(), here.begin(), here.end());
        if (here.size() >= 100) depth[p] = median(here);
    }
    s.depth = median(all);
    if (s.depth < 5) return done("depth below 5");
    for (double& d : depth) if (d == 0) d = s.depth;

    // Sequence held once: placed uniquely, at the depth of one copy, in runs long enough. Near an end or a gap the
    // other copies may lie beyond it, unseen, so a run must be longer there.
    std::vector<std::vector<int32_t>> unique(pieces);
    std::vector<double> relative;
    double held = 0, bases = 0;
    for (size_t p = 0; p < pieces; ++p) {
        const int n = static_cast<int>(lib.text[p].size());
        std::vector<char> u(static_cast<size_t>(n), 0);
        for (int i = 0; i < n; ++i) {
            const size_t at = lib.first[p] + static_cast<size_t>(i);
            u[static_cast<size_t>(i)] = own(at) && best[at] >= 0.25 * depth[p] && best[at] <= 1.6 * depth[p];
        }
        for (int i = 0; i < n;) {
            if (!u[static_cast<size_t>(i)]) { ++i; continue; }
            int e = i;
            for (int j = i, gap = 0; j < n && gap <= 10; ++j) { if (u[static_cast<size_t>(j)]) { gap = 0; e = j + 1; } else ++gap; }
            if (e - i < (i < lib.high || e > n - lib.high ? 1000 : 200)) std::fill(u.begin() + i, u.begin() + e, 0);
            i = e;
        }
        unique[p].assign(static_cast<size_t>(n) + 1, 0);
        for (int i = 0; i < n; ++i) unique[p][static_cast<size_t>(i) + 1] = unique[p][static_cast<size_t>(i)] + u[static_cast<size_t>(i)];
        for (int i = 0; i < n; i += 300) if (u[static_cast<size_t>(i)]) relative.push_back(best[lib.first[p] + static_cast<size_t>(i)] / depth[p]);
        held += unique[p].back(); bases += n;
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

    std::vector<std::vector<Fragment>> fragments(pieces);
    std::vector<std::mutex> lock(64);
    if (!lib.each(SIZE_MAX, [&](const Pair& pair, const std::vector<Placed>& places) {
            thread_local std::vector<Letter> seen;
            for (const Placed& p : places) {
                const size_t piece = static_cast<size_t>(p.piece());
                if (columns[piece].empty() || slips(p, places)) continue;
                lib.letters(pair, p, seen);
                Fragment f;
                int strangers = 0;
                for (const Letter& l : seen) {
                    if (two[lib.first[piece] + static_cast<size_t>(l.position)]) f.letters.push_back(l);
                    else strangers += l.base != written(piece, static_cast<size_t>(l.position));
                }
                if (f.letters.empty() || strangers > kStrangers) continue;
                for (int k = 0; k < 2; ++k) if (p.mate[k].piece >= 0) {
                    f.from[k] = std::max(0, p.mate[k].start);
                    f.to[k] = std::min(static_cast<int>(lib.text[piece].size()), p.mate[k].start + static_cast<int>(pair.mate[k].seq.size()));
                }
                std::lock_guard<std::mutex> l(lock[piece % lock.size()]);
                fragments[piece].push_back(std::move(f));
            }
        })) return done("reads unreadable");

    std::vector<std::vector<Verdict>> verdicts(pieces);
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back([&] {
        for (size_t p; (p = next++) < pieces;) if (!columns[p].empty()) verdicts[p] = judge(columns[p], fragments[p], unique[p], depth[p], law);
    });
    for (std::thread& t : pool) t.join();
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
