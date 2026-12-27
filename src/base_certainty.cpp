#include "base_certainty.h"

#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <deque>
#include <memory>
#include <mutex>
#include <new>
#include <thread>

#include "envflags.h"
#include "kmer.h"
#include "steady_sort.h"

namespace ts {
namespace certainty {

namespace {

constexpr double kQualityWeight = 200;   // calls the claimed quality is worth against the observed ones
constexpr double kRateWeight = 1e4;      // columns the constant rates are worth
constexpr double kMoleculeWeight = 1e5;  // ... and the rarer copying errors
constexpr double kMostError = 0.75;      // a call without information
constexpr double kLevel[3] = {0.25, 0.5, 0.8};   // strengths of a strand event
constexpr double kOwn[4] = {0.05, 0.2, 0.5, 0.8};  // share of the written copy where a column holds two real bases
constexpr size_t kKnownColumns = 400000; // columns the strand events are learned from, at most ...
constexpr size_t kKnownCalls = 16000000; // ... and the calls held for them: 0.5 GB at most, whatever the depth
constexpr uint32_t kSureCalls = 6;       // good calls that agree by chance on a column of two bases once in 32
constexpr double kWeakWeight = 100;      // strands with weak calls the prior of weakSite is worth
constexpr double kNormalLimit = 2.33, kSpread = 1.4826;   // one in kWrongCost of a normal law; its deviation per median deviation
constexpr int kSeed = 21, kProbes = 16, kMostPlaces = 32, kMostCandidates = 24;
constexpr int kHit = 1, kMiss = 3, kSoftMiss = 1, kSoftQuality = 15;
constexpr int kLeastScore = 30;          // a stretch this good is not found by chance in a bacterial genome
constexpr int kClear = 4;                // one full disagreement (kHit + kMiss) separates the best place from the next
constexpr int kLeftOver = 8;             // unrelated bases agree this long once in 4^8: less is an end cut by chance
constexpr size_t kInsertSample = 40000;
constexpr double kLeastLearning = 1000;  // calls on agreeing columns below which nothing is judged

}  // namespace

Calibration::Calibration() {
    for (int q = 0; q <= kMaxQuality; ++q) error[static_cast<size_t>(q)] = std::min(kMostError, std::pow(10.0, -q / 10.0));
}

double shrink(double events, double trials, double prior, double weight) {
    return (events + prior * weight) / (trials + weight);
}

Evidence judge(std::vector<Observation> calls, const Calibration& c) {
    // States: true base t x hidden state h. h = 0: none; 1..18: strand d (2) x shown base (3 others) x
    // strength (3), weak calls only; 19..36: the same for all calls; 37..48: second base (3 others) x share
    // of the own copy (4).
    constexpr size_t kHidden = 1 + 18 + 18 + 12, kTwo = 37;
    Evidence out;
    ::steady::sort(calls.begin(), calls.end(), [](const Observation& a, const Observation& b) { return a.fragment < b.fragment; });
    std::array<double, 4 * kHidden> w;
    bool hasWeak[2] = {false, false};
    for (const Observation& o : calls) if (c.weak(o.quality)) hasWeak[o.strand & 1] = true;
    const double weakSite[2] = {hasWeak[0] ? c.weakSite : 0, hasWeak[1] ? c.weakSite : 0};
    const double none = std::max(0.0, 1.0 - weakSite[0] - weakSite[1] - 2 * c.strandSite - c.second);
    for (size_t t = 0; t < 4; ++t) {
        w[t * kHidden] = none;
        for (size_t h = 0; h < 18; ++h) {
            w[t * kHidden + 1 + h] = weakSite[h / 9] / 3.0 * c.level[h % 3];
            w[t * kHidden + 19 + h] = c.strandSite / 9.0;
        }
        for (size_t h = 0; h < 12; ++h) w[t * kHidden + kTwo + h] = c.second / 12.0;
    }
    auto finish = [&](const double* seen) {   // a molecule of base t may carry a copying error
        std::array<double, 4> v;
        const double all = seen[0] + seen[1] + seen[2] + seen[3];
        for (size_t t = 0; t < 4; ++t) v[t] = (1.0 - c.molecule) * seen[t] + c.molecule / 3.0 * (all - seen[t]);
        return v;
    };
    for (size_t i = 0; i < calls.size();) {
        size_t j = i;
        // like[m]: the calls given the molecule's base m; odd[k][d][x][l][m]: the same when the weak (k = 0) or
        // all (k = 1) calls of strand d show x.
        double like[4] = {1, 1, 1, 1};
        double odd[2][2][4][3][4];
        for (auto& k : odd) for (auto& a : k) for (auto& b : a) for (auto& l : b) for (double& m : l) m = 1;
        for (; j < calls.size() && calls[j].fragment == calls[i].fragment; ++j) {
            const Observation& o = calls[j];
            const double e = std::min(kMostError, c.error[std::min<size_t>(o.quality, kMaxQuality)]);
            const bool weak = c.weak(o.quality);
            for (size_t m = 0; m < 4; ++m) {
                const double p = m == o.base ? 1.0 - e : e / 3.0;
                like[m] *= p;
                for (size_t k = 0; k < 2; ++k) for (size_t d = 0; d < 2; ++d) for (size_t x = 0; x < 4; ++x) for (size_t l = 0; l < 3; ++l)
                    odd[k][d][x][l][m] *= d == o.strand && (weak || k == 1) ? kLevel[l] * (x == o.base) + (1.0 - kLevel[l]) * p : p;
            }
        }
        i = j;
        ++out.fragments;
        const auto plain = finish(like);
        std::array<double, 4> strand[2][2][4][3];
        for (size_t k = 0; k < 2; ++k) for (size_t d = 0; d < 2; ++d) for (size_t x = 0; x < 4; ++x) for (size_t l = 0; l < 3; ++l)
            strand[k][d][x][l] = finish(odd[k][d][x][l]);
        double top = 0;
        for (size_t t = 0; t < 4; ++t) {
            double* s = &w[t * kHidden];
            s[0] *= plain[t];
            for (size_t k = 0; k < 3; ++k) {
                const size_t other = (t + 1 + k) & 3;
                for (size_t l = 0; l < 3; ++l) {
                    for (size_t d = 0; d < 2; ++d) {
                        s[1 + 9 * d + 3 * k + l] *= strand[0][d][other][l][t];
                        s[19 + 9 * d + 3 * k + l] *= strand[1][d][other][l][t];
                    }
                }
                for (size_t l = 0; l < 4; ++l) s[kTwo + 4 * k + l] *= kOwn[l] * plain[t] + (1.0 - kOwn[l]) * plain[other];
            }
            for (size_t h = 0; h < kHidden; ++h) top = std::max(top, s[h]);
        }
        if (top <= 0) return Evidence();
        for (double& x : w) x /= top;
    }
    for (size_t t = 0; t < 4; ++t) {
        out.one[t] = out.two[t] = 0;
        for (size_t h = 0; h < kHidden; ++h) (h >= kTwo ? out.two : out.one)[t] += w[t * kHidden + h];
    }
    return out;
}

void learnStrands(const std::vector<KnownStrand>& known, Calibration& c) {
    // Expectation-maximisation, calls taken one by one (a strand rarely holds two calls of a molecule).
    // Likelihoods relative to "no event", per shown base and strength.
    struct Row { std::array<double, 9> weak, all; bool hasWeak, sure; };
    std::vector<Row> rows;
    double strands = 0, weakStrands = 0;
    for (const KnownStrand& k : known) {
        if (k.calls.empty()) continue;
        Row r;
        r.weak.fill(1);
        r.all.fill(1);
        r.hasWeak = false;
        r.sure = k.good >= kSureCalls;   // fewer good calls may agree although the column holds two bases
        if (!r.sure) r.all.fill(0);
        for (const Observation& o : k.calls) {
            const double e = std::min(kMostError, c.error[std::min<size_t>(o.quality, kMaxQuality)]);
            const double p = o.base == k.truth ? 1 - e : e / 3;
            const bool weak = c.weak(o.quality);
            r.hasWeak |= weak;
            for (size_t x = 0; x < 3; ++x) for (size_t l = 0; l < 3; ++l) {
                const double y = (kLevel[l] * (((k.truth + 1u + x) & 3u) == o.base) + (1 - kLevel[l]) * p) / p;
                if (weak) r.weak[3 * x + l] *= y;
                r.all[3 * x + l] *= y;
            }
        }
        strands += r.sure;
        weakStrands += r.hasWeak;
        rows.push_back(r);
    }
    const double startWeak = c.weakSite, startAll = c.strandSite;
    for (int round = 0; round < 30; ++round) {
        std::array<double, 3> level{{1, 1, 1}};   // one event each before any is seen
        double weak = 0, all = 0;
        for (const Row& r : rows) {
            double sw = 0, sa = 0;
            std::array<double, 3> by{{0, 0, 0}};
            for (size_t x = 0; x < 3; ++x) for (size_t l = 0; l < 3; ++l) {
                if (r.hasWeak) by[l] += c.weakSite / 3 * c.level[l] * r.weak[3 * x + l];
                sa += c.strandSite / 9 * r.all[3 * x + l];
            }
            for (double b : by) sw += b;
            const double total = 1 - (r.hasWeak ? c.weakSite : 0) - (r.sure ? c.strandSite : 0) + sw + sa;
            weak += sw / total;
            all += sa / total;
            for (size_t l = 0; l < 3; ++l) level[l] += by[l] / total;
        }
        const double sum = level[0] + level[1] + level[2];
        for (size_t l = 0; l < 3; ++l) c.level[l] = level[l] / sum;
        c.weakSite = shrink(weak, weakStrands, startWeak, kWeakWeight);
        c.strandSite = shrink(all, strands, startAll, kRateWeight);
    }
}

Decision decide(const Evidence& e, int written, double priorWrong) {
    Decision d;
    if (written < 0 || written > 3) return d;
    std::array<double, 4> p;
    double total = 0;
    for (size_t b = 0; b < 4; ++b) {
        const double before = static_cast<int>(b) == written ? 1.0 - priorWrong : priorWrong / 3.0;
        p[b] = before * e.of(b);
        total += p[b];
    }
    d.best = written;
    if (total <= 0) return d;
    for (size_t b = 0; b < 4; ++b) if (p[b] > p[static_cast<size_t>(d.best)]) d.best = static_cast<int>(b);
    for (size_t b = 0; b < 4; ++b) if (static_cast<int>(b) != written) d.wrong += p[b] / total;
    if (kWrongCost * d.wrong <= 1.0) return d;
    d.action = bothReal(e) ? Action::Mixed : d.wrong >= kMaskFrom && e.fragments >= kMaskFragments ? Action::Mask : Action::Doubt;
    return d;
}

bool bothReal(const Evidence& e) {
    double one = 0, two = 0;
    for (size_t b = 0; b < 4; ++b) { one += e.one[b]; two += e.two[b]; }
    return two > one;
}

double oddsAgainst(const Evidence& e, int written) {
    double others = 0;
    for (size_t b = 0; b < 4; ++b) if (static_cast<int>(b) != written) others += e.of(b) / 3.0;
    return others / std::max(e.of(static_cast<size_t>(written)), 1e-300);
}

double learnShare(const std::vector<double>& odds) {
    const double prior = 1.0 / (kWrongCost + 1.0);
    double w = prior;
    for (int round = 0; round < 1000; ++round) {
        double wrong = 0;
        for (double r : odds) wrong += w * r / (1.0 - w + w * r);
        const double next = shrink(wrong, static_cast<double>(odds.size()), prior, 1.0);
        const bool still = std::abs(next - w) < 1e-9;
        w = next;
        if (still) break;
    }
    return w;
}

int mode() { return static_cast<int>(env::integer("TESSERACT_BASE_CERTAINTY", 0)); }

size_t locate(const std::string& text, const std::string& record, size_t position, size_t from) {
    constexpr size_t kSide = 31;
    if (position >= record.size()) return std::string::npos;
    const size_t a = position > kSide ? position - kSide : 0;
    const std::string context = record.substr(a, position + kSide + 1 - a);
    if (position >= from && position - from < text.size()) {
        const size_t lo = std::max(a, from), hi = std::min(a + context.size(), from + text.size());
        if (text.compare(lo - from, hi - lo, record, lo, hi - lo) == 0) return position - from;
    }
    size_t found = std::string::npos, hits = 0;
    std::string turned(context.rbegin(), context.rend());
    for (char& c : turned) if (const int b = baseCode(c); b >= 0) c = codeBase(3 - b);
    // A text without the site may still hold another copy of its context: only words the record has once are searched.
    if (record.find(context) != a || record.find(context, a + 1) != std::string::npos || (turned != context && record.find(turned) != std::string::npos)) return found;
    for (size_t p = text.find(context); p != std::string::npos; p = text.find(context, p + 1)) { ++hits; found = p + position - a; }
    if (turned != context)
        for (size_t p = text.find(turned); p != std::string::npos; p = text.find(turned, p + 1)) { ++hits; found = p + context.size() - 1 - (position - a); }
    return hits == 1 ? found : std::string::npos;
}

const char* tableHeader() { return "contig\tposition\taction\tbest_guess\talternative\terror_probability\tfragments\tcalls_for_guess\tcalls_for_alternative"; }

size_t applyMask(std::string& text, const std::string& name, const std::vector<std::string>& records,
                 const std::vector<Site>& sites, size_t record, size_t from, std::vector<std::string>* rows) {
    std::vector<size_t> at;
    std::string upper = text;   // lower case marks weak bases; the records hold none
    for (char& c : upper) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
    // A plain cut of the record owns the sites inside it and no other: a repeat copy elsewhere is not this base.
    const bool plain = from <= records[record].size() && records[record].compare(from, upper.size(), upper) == 0;
    auto it = std::lower_bound(sites.begin(), sites.end(), record, [](const Site& s, size_t r) { return s.record < r; });
    for (; it != sites.end() && it->record == record; ++it) {
        if (it->action != Action::Mask && it->action != Action::Doubt && it->action != Action::Unseen) continue;
        if (it->action != Action::Mask && !rows) continue;
        if (plain && (it->position < from || it->position - from >= upper.size())) continue;
        const size_t p = locate(upper, records[record], it->position, from);
        if (p == std::string::npos) continue;
        // A sequence does not begin or end with N, nor does a contig beside a gap: the scaffold shows the letter that the contig shows.
        const bool mask = it->action == Action::Mask && p > 0 && p + 1 < text.size() && upper[p - 1] != 'N' && upper[p + 1] != 'N';
        if (mask) at.push_back(p);
        if (!rows) continue;
        char row[160];
        if (it->action == Action::Unseen) std::snprintf(row, sizeof(row), "\t%zu\tunseen\t%c\tNA\tNA\t0\t0\t0", p, it->written);
        else std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u", p, mask ? "masked" : "doubtful", it->written, it->best,
                           it->wrong, it->fragments, it->forWritten, it->forBest);
        rows->push_back(name + row);
    }
    for (size_t p : at) text[p] = 'N';
    return at.size();
}

void logStats(const Stats& s) {
    const auto& e = s.calibration.error;
    std::fprintf(stderr,
                 "[base-certainty] mode=%d pairs=%zu reads_placed=%zu by_mate=%zu ambiguous=%zu insert=%d-%d columns=%zu judged=%zu unseen=%zu "
                 "learned=%.0f error_q10=%.3g error_q20=%.3g error_q30=%.3g error_q36=%.3g molecule=%.3g weak_site=%.3g strand_site=%.3g second=%.3g "
                 "contested=%zu contested_wrong=%.3g masked=%zu doubtful=%zu mixed=%zu foreign=%zu expected_wrong_left=%.2f seconds=%.1f%s%s\n",
                 s.mode, s.pairs, s.placed, s.rescued, s.ambiguous, s.insertLow, s.insertHigh, s.columns, s.judged, s.unseen, s.learned,
                 e[10], e[20], e[30], e[36], s.calibration.molecule, s.calibration.weakSite, s.calibration.strandSite, s.calibration.second,
                 s.contestedColumns, s.contestedWrong, s.masked, s.doubtful, s.mixed, s.foreign, s.expectedWrong, s.seconds, s.idle.empty() ? "" : " idle=", s.idle.c_str());
}

namespace {

// ---- the read files, pair by pair ---------------------------------------------------------------

struct Read { std::string seq, qual; };   // qual empty: no qualities
struct Batch { size_t first = 0; std::vector<Read> reads; };   // two entries per pair; the second empty for single reads

class ReadFile {
public:
    explicit ReadFile(const std::string& path) : g_(path.empty() ? nullptr : gzopen(path.c_str(), "rb")) { if (g_) gzbuffer(g_, 1u << 20); }
    ~ReadFile() { if (g_) gzclose(g_); }
    ReadFile(const ReadFile&) = delete;
    ReadFile& operator=(const ReadFile&) = delete;
    bool open() const { return g_ != nullptr; }
    bool failed() const { int e = 0; if (g_) gzerror(g_, &e); return e != Z_OK && e != Z_STREAM_END; }
    bool next(Read& r) {
        r.seq.clear();
        r.qual.clear();
        while (head_.empty()) if (!line(head_)) return false;
        if (head_[0] == '>') {
            for (head_.clear(); line(head_) && (head_.empty() || head_[0] != '>'); head_.clear()) r.seq += head_;
            return true;
        }
        std::string plus;
        const bool whole = line(r.seq) && line(plus) && line(r.qual);
        head_.clear();
        if (r.qual.size() != r.seq.size()) r.qual.clear();
        return whole;
    }

private:
    bool line(std::string& out) {
        out.clear();
        for (;;) {
            if (at_ == end_) {
                const int n = gzread(g_, buf_, sizeof(buf_));
                if (n <= 0) return !out.empty();
                at_ = 0;
                end_ = static_cast<size_t>(n);
            }
            const char* s = buf_ + at_;
            const char* nl = static_cast<const char*>(memchr(s, '\n', end_ - at_));
            const size_t n = nl ? static_cast<size_t>(nl - s) : end_ - at_;
            out.append(s, n);
            at_ += n + (nl ? 1 : 0);
            if (nl) { if (!out.empty() && out.back() == '\r') out.pop_back(); return true; }
        }
    }
    gzFile g_;
    char buf_[1 << 16];
    size_t at_ = 0, end_ = 0;
    std::string head_;
};

// Calls fn(batch, worker) for every batch of the libraries; pairs are numbered through. `most` pairs at
// most (0 = all). False when a file cannot be read.
bool eachBatch(const std::vector<Library>& libraries, int threads, size_t most, const std::function<void(const Batch&, int)>& fn) {
    std::mutex m;
    std::condition_variable room, work;
    std::deque<std::unique_ptr<Batch>> queue;
    bool done = false, good = true;
    std::atomic<bool> memory{true};
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back([&, t] {
        for (;;) {
            std::unique_ptr<Batch> b;
            {
                std::unique_lock<std::mutex> l(m);
                work.wait(l, [&] { return done || !queue.empty(); });
                if (queue.empty()) return;
                b = std::move(queue.front());
                queue.pop_front();
            }
            room.notify_one();
            if (memory) try { fn(*b, t); } catch (const std::bad_alloc&) { memory = false; }
        }
    });
    size_t pair = 0;
    for (const Library& lib : libraries) {
        ReadFile a(lib.r1), b(lib.r2);
        if (!a.open() || (!lib.r2.empty() && !b.open())) { good = false; break; }
        bool more = true;
        while (more && (most == 0 || pair < most)) {
            std::unique_ptr<Batch> batch(new Batch);
            batch->first = pair;
            batch->reads.resize(2 * 2048);
            size_t n = 0;
            for (; n < 2048 && (most == 0 || pair + n < most); ++n) {
                if (!a.next(batch->reads[2 * n])) { more = false; break; }
                if ((b.open() || lib.interleaved) && !(lib.interleaved ? a : b).next(batch->reads[2 * n + 1])) { more = false; break; }
            }
            batch->reads.resize(2 * n);
            pair += n;
            if (n == 0) break;
            std::unique_lock<std::mutex> l(m);
            room.wait(l, [&] { return queue.size() < static_cast<size_t>(2 * threads + 2); });
            queue.push_back(std::move(batch));
            l.unlock();
            work.notify_one();
        }
        if (a.failed() || b.failed()) good = false;
    }
    { std::lock_guard<std::mutex> l(m); done = true; }
    work.notify_all();
    for (auto& th : pool) th.join();
    if (!memory) throw std::bad_alloc();
    return good;
}

// ---- placing reads on the records ----------------------------------------------------------------

struct Place {
    uint32_t record = UINT32_MAX;
    int32_t start = 0;            // record position of the read's first base along the record
    uint16_t lo = 0, hi = 0;      // the part of the read that belongs here, along the record
    int32_t score = 0;
    uint8_t reverse = 0;
    bool placed() const { return record != UINT32_MAX; }
};

struct Kept {                     // what the second pass needs to know of a read
    uint32_t record = UINT32_MAX;
    int32_t start = 0;
    uint16_t lo = 0, hi = 0;
    uint8_t reverse = 0;
};

class Index {
public:
    explicit Index(const std::vector<std::string>& records) : records_(records) {
        size_t total = 0;
        for (const auto& s : records) total += s.size();
        entries_.reserve(total);
        for (uint32_t c = 0; c < records.size(); ++c) {
            uint64_t f = 0, r = 0;
            int valid = 0;
            for (uint32_t p = 0; p < records[c].size(); ++p) {
                const int b = baseCode(records[c][p]);
                if (b < 0) { valid = 0; continue; }
                push(f, r, b);
                if (++valid >= kSeed) entries_.push_back({std::min(f, r), (static_cast<uint64_t>(c) << 33) |
                                                         (static_cast<uint64_t>(p + 1 - kSeed) << 1) | (f <= r ? 0u : 1u)});
            }
        }
        ::steady::sort(entries_.begin(), entries_.end(), [](const Entry& a, const Entry& b) {
            const uint64_t x = mix(a.word), y = mix(b.word);
            return x != y ? x < y : a.where < b.where; });
        first_.assign((1u << kBits) + 1, 0);
        for (const Entry& e : entries_) ++first_[(mix(e.word) >> (64 - kBits)) + 1];
        for (size_t i = 1; i < first_.size(); ++i) first_[i] += first_[i - 1];
    }

    // All places of a read within kClear of its best one, best first; `seq` as sequenced.
    void places(const Read& read, std::vector<Place>& out) const {
        out.clear();
        const int len = static_cast<int>(read.seq.size());
        if (len < kSeed || len > UINT16_MAX) return;
        struct Vote { uint64_t key; int n; };
        std::vector<Vote> votes;
        const int span = len - kSeed, probes = std::min(kProbes, span + 1);
        for (int i = 0; i < probes; ++i) {
            const int at = probes == 1 ? 0 : static_cast<int>(static_cast<long long>(span) * i / (probes - 1));
            uint64_t f = 0, r = 0;
            bool ok = true;
            for (int j = 0; j < kSeed && ok; ++j) {
                const int b = baseCode(read.seq[static_cast<size_t>(at + j)]);
                if (b < 0) ok = false; else push(f, r, b);
            }
            if (!ok) continue;
            const uint64_t word = std::min(f, r), h = mix(word);
            size_t e = first_[h >> (64 - kBits)];
            const size_t last = first_[(h >> (64 - kBits)) + 1];
            while (e < last && mix(entries_[e].word) < h) ++e;
            size_t end = e;
            while (end < last && entries_[end].word == word) ++end;
            if (end - e > static_cast<size_t>(kMostPlaces)) continue;
            for (; e < end; ++e) {
                const uint64_t where = entries_[e].where;
                const uint64_t reverse = (f <= r ? 0u : 1u) ^ (where & 1u);
                const long long up = static_cast<long long>((where >> 1) & 0xFFFFFFFFULL);
                const long long start = reverse ? up - (len - at - kSeed) : up - at;
                const uint64_t key = (where >> 33) << 34 | static_cast<uint64_t>(start + (1LL << 20)) << 1 | reverse;
                size_t q = 0;
                while (q < votes.size() && votes[q].key != key) ++q;
                if (q == votes.size()) votes.push_back({key, 1}); else ++votes[q].n;
            }
        }
        ::steady::sort(votes.begin(), votes.end(), [](const Vote& a, const Vote& b) { return a.n != b.n ? a.n > b.n : a.key < b.key; });
        if (votes.size() > static_cast<size_t>(kMostCandidates)) votes.resize(static_cast<size_t>(kMostCandidates));
        for (const Vote& v : votes) {
            Place p;
            p.record = static_cast<uint32_t>(v.key >> 34);
            p.start = static_cast<int32_t>(static_cast<long long>((v.key >> 1) & 0x1FFFFFFFFULL) - (1LL << 20));
            p.reverse = static_cast<uint8_t>(v.key & 1);
            stretch(read, p);
            if (p.score >= std::min(kLeastScore, len)) out.push_back(p);
        }
        ::steady::sort(out.begin(), out.end(), [](const Place& a, const Place& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.record != b.record) return a.record < b.record;
            return a.start != b.start ? a.start < b.start : a.reverse < b.reverse; });
        while (!out.empty() && out.back().score <= out.front().score - kClear) out.pop_back();
    }

private:
    struct Entry { uint64_t word, where; };   // record << 33 | position << 1 | strand
    static constexpr int kBits = 22;
    static uint64_t mix(uint64_t x) { return x * 0x9E3779B97F4A7C15ULL; }
    static void push(uint64_t& f, uint64_t& r, int b) {
        f = ((f << 2) | static_cast<uint64_t>(b)) & ((1ULL << (2 * kSeed)) - 1);
        r = (r >> 2) | (static_cast<uint64_t>(3 - b) << (2 * (kSeed - 1)));
    }
    void stretch(const Read& read, Place& p) const {   // best-scoring ungapped stretch
        const std::string& s = records_[p.record];
        const int len = static_cast<int>(read.seq.size());
        int sum = 0, from = 0;
        for (int i = 0; i < len; ++i) {
            const long long at = static_cast<long long>(p.start) + i;
            if (at < 0 || at >= static_cast<long long>(s.size())) continue;
            const size_t raw = static_cast<size_t>(p.reverse ? len - 1 - i : i);
            const int b = baseCode(read.seq[raw]), c = baseCode(s[static_cast<size_t>(at)]);
            if (b < 0 || c < 0) continue;
            const bool same = c == (p.reverse ? 3 - b : b);
            const bool soft = !read.qual.empty() && read.qual[raw] - 33 < kSoftQuality;
            if (sum == 0) from = i;
            sum += same ? kHit : soft ? -kSoftMiss : -kMiss;
            if (sum <= 0) sum = 0;
            else if (sum > p.score) { p.score = sum; p.lo = static_cast<uint16_t>(from); p.hi = static_cast<uint16_t>(i + 1); }
        }
    }
    const std::vector<std::string>& records_;
    std::vector<Entry> entries_;
    std::vector<uint32_t> first_;
};

int insertOf(const Place& a, int lenA, const Place& b, int lenB) {   // 0 when the mates do not face each other
    if (a.record != b.record || a.reverse == b.reverse) return 0;
    return std::max(0, a.reverse ? a.start + lenA - b.start : b.start + lenB - a.start);
}

uint32_t moleculeOf(uint64_t a, uint64_t b) {
    uint64_t x = (a * 0x9E3779B97F4A7C15ULL) ^ (b + 0x9E3779B97F4A7C15ULL + (a << 6));
    x ^= x >> 31; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 29;
    return static_cast<uint32_t>(x >> 32);
}

double logBinomialTail(uint32_t n, uint32_t k, double p) {   // log P(at least k of n)
    double tail = 0;
    for (uint32_t i = k; i <= n; ++i)
        tail += std::exp(std::lgamma(n + 1.0) - std::lgamma(i + 1.0) - std::lgamma(n - i + 1.0) + i * std::log(p) + (n - i) * std::log1p(-p));
    return std::log(std::max(tail, 1e-300));
}

Stats judgeRecords(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode, std::vector<Site>& sites) {
    Stats st;
    sites.clear();
    st.mode = mode;
    if (mode == 0) return st;
    const auto began = std::chrono::steady_clock::now();
    auto stop = [&](const char* why) {
        st.idle = why;
        st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
        return st;
    };
    threads = std::max(1, threads);
    std::vector<size_t> offset(records.size() + 1, 0);
    for (size_t c = 0; c < records.size(); ++c) offset[c + 1] = offset[c] + records[c].size();
    if (offset.back() == 0 || offset.back() > UINT32_MAX || libraries.empty()) return stop("no-input");
    const Index index(records);

    // Insert range: pairs whose mates each have one place, facing each other.
    std::vector<int> inserts;
    std::mutex guard;
    if (!eachBatch(libraries, threads, kInsertSample, [&](const Batch& b, int) {
            std::vector<Place> x, y;
            std::vector<int> mine;
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                index.places(b.reads[i], x);
                index.places(b.reads[i + 1], y);
                if (x.size() != 1 || y.size() != 1) continue;
                const int n = insertOf(x[0], static_cast<int>(b.reads[i].seq.size()), y[0], static_cast<int>(b.reads[i + 1].seq.size()));
                if (n > 0) mine.push_back(n);
            }
            std::lock_guard<std::mutex> l(guard);
            inserts.insert(inserts.end(), mine.begin(), mine.end());
        })) return stop("reads-not-readable");
    if (inserts.size() >= 100) {
        ::steady::sort(inserts.begin(), inserts.end());
        const size_t cut = static_cast<size_t>(static_cast<double>(inserts.size()) / (2.0 * kWrongCost));
        st.insertLow = inserts[cut];
        st.insertHigh = inserts[inserts.size() - 1 - cut];
    }

    // Pass 1: one place per read, or none. tally[8 * column + 4 * strand + base]
    std::vector<uint16_t> tally(offset.back() * 8, 0);
    std::vector<Kept> kept;
    std::vector<std::vector<std::pair<size_t, std::vector<Kept>>>> parts(static_cast<size_t>(threads));
    std::vector<std::array<size_t, 3>> n(static_cast<size_t>(threads), {{0, 0, 0}});
    auto bump = [](uint16_t& x) { if (__atomic_load_n(&x, __ATOMIC_RELAXED) < 60000) __atomic_fetch_add(&x, uint16_t(1), __ATOMIC_RELAXED); };
    auto eachCall = [&](const Read& read, const auto& p, const auto& fn) {   // fn(column, base, quality, strand)
        const int len = static_cast<int>(read.seq.size());
        for (int i = p.lo; i < p.hi; ++i) {
            const size_t raw = static_cast<size_t>(p.reverse ? len - 1 - i : i);
            const int b = baseCode(read.seq[raw]);
            if (b < 0) continue;
            const int q = read.qual.empty() ? 20 : std::max(0, std::min(kMaxQuality, read.qual[raw] - 33));
            fn(offset[p.record] + static_cast<size_t>(p.start + i), static_cast<size_t>(p.reverse ? 3 - b : b), q, static_cast<size_t>(p.reverse));
        }
    };
    if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
            auto& mine = n[static_cast<size_t>(t)];
            std::vector<Kept> out(b.reads.size());
            std::vector<Place> at[2];
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                const int len[2] = {static_cast<int>(b.reads[i].seq.size()), static_cast<int>(b.reads[i + 1].seq.size())};
                for (size_t m = 0; m < 2; ++m) index.places(b.reads[i + m], at[m]);
                for (size_t m = 0; m < 2; ++m) {
                    if (at[m].size() < 2 || at[1 - m].size() != 1) continue;
                    size_t fits = 0, which = 0;   // the mate knows its place: only one of these faces it
                    for (size_t j = 0; j < at[m].size(); ++j) {
                        const int d = insertOf(at[m][j], len[m], at[1 - m][0], len[1 - m]);
                        if (d > 0 && d >= st.insertLow && d <= st.insertHigh) { ++fits; which = j; }
                    }
                    if (fits == 1) { at[m][0] = at[m][which]; at[m].resize(1); ++mine[1]; }
                }
                for (size_t m = 0; m < 2; ++m) {
                    if (at[m].size() == 1) {
                        const Place& p = at[m][0];
                        out[i + m].record = p.record; out[i + m].start = p.start; out[i + m].lo = p.lo; out[i + m].hi = p.hi; out[i + m].reverse = p.reverse;
                        ++mine[0];
                        eachCall(b.reads[i + m], p, [&](size_t col, size_t base, int, size_t d) { bump(tally[col * 8 + 4 * d + base]); });
                    } else if (at[m].size() > 1) ++mine[2];
                }
            }
            parts[static_cast<size_t>(t)].push_back({b.first, std::move(out)});
        })) return stop("reads-not-readable");
    for (const auto& p : parts) for (const auto& b : p) st.pairs = std::max(st.pairs, b.first + b.second.size() / 2);
    kept.resize(2 * st.pairs);
    for (auto& p : parts) { for (auto& b : p) std::copy(b.second.begin(), b.second.end(), kept.begin() + static_cast<long>(2 * b.first)); p.clear(); p.shrink_to_fit(); }
    for (const auto& x : n) { st.placed += x[0]; st.rescued += x[1]; st.ambiguous += x[2]; }

    // Columns that need a judgement: not confirmed by four calls from both strands and hardly contradicted.
    std::vector<uint32_t> slot(offset.back(), UINT32_MAX);
    std::vector<uint32_t> asked;
    for (size_t c = 0; c < records.size(); ++c) for (size_t p = 0; p < records[c].size(); ++p) {
        const int w = baseCode(records[c][p]);
        if (w < 0) continue;
        const size_t col = offset[c] + p;
        ++st.columns;
        uint32_t all = 0;
        for (size_t b = 0; b < 8; ++b) all += tally[col * 8 + b];
        const uint32_t f = tally[col * 8 + static_cast<size_t>(w)], r = tally[col * 8 + 4 + static_cast<size_t>(w)];
        if (f > 0 && r > 0 && f + r >= 4 && (all == f + r || (all - f - r) * 4 <= f + r)) continue;
        slot[col] = static_cast<uint32_t>(asked.size());
        asked.push_back(static_cast<uint32_t>(col));
    }

    // Columns with three calls or more on each strand teach how strands fail; a fixed spread over the records.
    std::vector<uint32_t> known;
    {
        auto deep = [&](size_t col) {
            for (size_t d = 0; d < 2; ++d) if (tally[col * 8 + 4 * d] + tally[col * 8 + 4 * d + 1] + tally[col * 8 + 4 * d + 2] + tally[col * 8 + 4 * d + 3] < 3) return false;
            return true; };
        size_t all = 0, held = 0;
        for (size_t col = 0; col < offset.back(); ++col) if (deep(col)) { ++all; for (size_t b = 0; b < 8; ++b) held += tally[col * 8 + b]; }
        const size_t step = std::max(all / kKnownColumns, held / kKnownCalls) + 1;
        all = 0;
        for (size_t col = 0; col < offset.back(); ++col) if (deep(col) && all++ % step == 0) known.push_back(static_cast<uint32_t>(col));
    }
    const size_t judgedColumns = asked.size();
    for (uint32_t col : known) if (slot[col] == UINT32_MAX) { slot[col] = static_cast<uint32_t>(asked.size()); asked.push_back(col); }

    // Pass 2: the worth of a call, from columns where all other calls agree; and every call at the asked columns.
    struct Learn {
        std::array<double, kMaxQuality + 1> seen{}, wrong{};
        double both = 0, bothWrong = 0;
        std::vector<std::pair<uint32_t, Observation>> calls;
    };
    std::vector<Learn> learn(static_cast<size_t>(threads));
    // The base all others agree on when `mine` calls of `base` are taken away, or -1. Four others at least.
    auto others = [&](size_t col, size_t base, uint32_t mine) {
        int agreed = -1;
        uint32_t count = 0;
        for (size_t b = 0; b < 4; ++b) {
            uint32_t x = static_cast<uint32_t>(tally[col * 8 + b]) + tally[col * 8 + 4 + b];
            if (b == base) x -= std::min(x, mine);
            if (x == 0) continue;
            if (agreed >= 0) return -1;
            agreed = static_cast<int>(b);
            count = x;
        }
        return count >= 4 ? agreed : -1;
    };
    if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
            Learn& me = learn[static_cast<size_t>(t)];
            std::vector<int8_t> first;
            std::vector<Place> several;
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                const Kept& x = kept[2 * b.first + i];
                const Kept& y = kept[2 * b.first + i + 1];
                const bool two = x.record != UINT32_MAX && y.record != UINT32_MAX;
                auto front = [&](const Kept& k, size_t len) {   // where the molecule begins, with its direction
                    return (offset[k.record] + (1u << 20) + static_cast<uint64_t>(static_cast<int64_t>(k.start) + (k.reverse ? static_cast<int64_t>(len) : 0))) << 1 | k.reverse; };
                const uint32_t molecule = two ? moleculeOf(front(x, b.reads[i].seq.size()), front(y, b.reads[i + 1].seq.size()))
                    : x.record != UINT32_MAX ? moleculeOf(front(x, b.reads[i].seq.size()), ~static_cast<uint64_t>(b.reads[i].seq.size()))
                    : y.record != UINT32_MAX ? moleculeOf(front(y, b.reads[i + 1].seq.size()), ~static_cast<uint64_t>(b.reads[i + 1].seq.size()))
                                             : moleculeOf(~static_cast<uint64_t>(b.first + i / 2), 1);
                size_t firstAt = 0;
                first.clear();
                for (size_t m = 0; m < 2; ++m) {
                    const Kept& k = m ? y : x;
                    const Read& read = b.reads[i + m];
                    if (k.record == UINT32_MAX) {
                        if (read.seq.empty() || asked.empty()) continue;
                        index.places(read, several);
                        for (const Place& p : several) eachCall(read, p, [&](size_t col, size_t base, int q, size_t d) {
                            if (slot[col] >= judgedColumns || static_cast<int>(base) != baseCode(records[p.record][col - offset[p.record]])) return;
                            Observation o; o.aside = true; o.fragment = molecule; o.base = static_cast<uint8_t>(base); o.quality = static_cast<uint8_t>(q); o.strand = static_cast<uint8_t>(d);
                            me.calls.push_back({slot[col], o}); });
                        continue;
                    }
                    if (m == 0 && two && y.record == k.record) { firstAt = offset[k.record] + static_cast<size_t>(std::max(0, k.start + k.lo)); first.assign(k.hi - k.lo + 1u, -1); }
                    // Contradictions of this read by calls that count, and whether part of it is left over.
                    const std::string& text = records[k.record];
                    const int len = static_cast<int>(read.seq.size());
                    const int before = std::max(0, -k.start), behind = std::max(0, static_cast<int>(k.start + static_cast<int64_t>(len) - static_cast<int64_t>(text.size())));
                    const bool partly = k.lo - before >= kLeftOver || len - behind - k.hi >= kLeftOver;
                    int against = 0;
                    eachCall(read, k, [&](size_t col, size_t base, int q, size_t) {
                        const int w = baseCode(text[col - offset[k.record]]);
                        against += w >= 0 && w != static_cast<int>(base) && q >= kSoftQuality; });
                    eachCall(read, k, [&](size_t col, size_t base, int q, size_t d) {
                        const bool here = q >= kSoftQuality && static_cast<int>(base) != baseCode(text[col - offset[k.record]]);
                        const bool aside = partly || against - here > 0;
                        if (slot[col] != UINT32_MAX && (!aside || slot[col] < judgedColumns) && (!aside || static_cast<int>(base) == baseCode(text[col - offset[k.record]]))) {
                            Observation o; o.aside = aside; o.fragment = molecule; o.base = static_cast<uint8_t>(base); o.quality = static_cast<uint8_t>(q); o.strand = static_cast<uint8_t>(d);
                            me.calls.push_back({slot[col], o});
                        }
                        const int truth = others(col, base, 1);
                        if (truth >= 0) { ++me.seen[static_cast<size_t>(q)]; me.wrong[static_cast<size_t>(q)] += truth != static_cast<int>(base); }
                        if (m == 0) { if (col >= firstAt && col - firstAt < first.size()) first[col - firstAt] = static_cast<int8_t>(q >= 20 ? base : 4); }
                        else if (q >= 20 && col >= firstAt && col - firstAt < first.size() && first[col - firstAt] == static_cast<int8_t>(base)) {
                            const int agreed = others(col, base, 2);
                            if (agreed >= 0) { ++me.both; me.bothWrong += agreed != static_cast<int>(base); }
                        }
                    });
                }
            }
        })) return stop("reads-not-readable");
    kept.clear(); kept.shrink_to_fit();

    Calibration& cal = st.calibration;
    double wrong = 0, both = 0, bothWrong = 0;
    for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {
        double s = 0, w = 0;
        for (const Learn& l : learn) { s += l.seen[q]; w += l.wrong[q]; }
        st.learned += s;
        wrong += w;
        cal.error[q] = std::min(kMostError, shrink(w, s, cal.error[q], kQualityWeight));
    }
    for (const Learn& l : learn) { both += l.both; bothWrong += l.bothWrong; }
    if (st.learned < kLeastLearning) return stop("too-few-agreeing-columns");
    cal.usable = true;
    cal.molecule = shrink(bothWrong, both, cal.molecule, kMoleculeWeight);
    const double mean = std::max(1e-6, wrong / st.learned);
    // Columns with a second base beyond reading errors, on both strands.
    double open = 0, twoBases = 0;
    const double limit = -std::log(static_cast<double>(st.columns));
    for (size_t col = 0; col < offset.back(); ++col) {
        const uint16_t* q = &tally[col * 8];
        uint32_t d[2] = {0, 0}, sum[4];
        for (size_t b = 0; b < 4; ++b) { d[0] += q[b]; d[1] += q[4 + b]; sum[b] = static_cast<uint32_t>(q[b]) + q[4 + b]; }
        if (d[0] < 4 || d[1] < 4) continue;
        ++open;
        size_t top = 0;
        for (size_t b = 1; b < 4; ++b) if (sum[b] > sum[top]) top = b;
        size_t next = top == 0 ? 1 : 0;
        for (size_t b = 0; b < 4; ++b) if (b != top && sum[b] > sum[next]) next = b;
        if (q[next] > 0 && q[4 + next] > 0 && sum[next] * 5 >= d[0] + d[1] && logBinomialTail(d[0] + d[1], sum[next], mean) < limit) ++twoBases;
    }
    cal.second = shrink(twoBases, open, cal.second, kRateWeight);

    // The judgement. Each worker takes its own columns; the order of the calls does not matter.
    std::vector<uint32_t> begin(asked.size() + 1, 0);
    for (const Learn& l : learn) for (const auto& x : l.calls) ++begin[x.first + 1];
    for (size_t i = 1; i < begin.size(); ++i) begin[i] += begin[i - 1];
    std::vector<Observation> calls(begin.back());
    {
        std::vector<uint32_t> at(begin.begin(), begin.end() - 1);
        for (Learn& l : learn) { for (const auto& x : l.calls) calls[at[x.first]++] = x.second; l.calls.clear(); l.calls.shrink_to_fit(); }
    }
    {
        std::vector<KnownStrand> strands;
        for (uint32_t col : known) {
            const size_t i = slot[col];
            for (uint8_t d = 0; d < 2; ++d) {   // strand d is read against the good calls of the other one
                int truth = -1;
                size_t good = 0;
                bool agreed = true;
                KnownStrand k;
                for (uint32_t x = begin[i]; x < begin[i + 1]; ++x) {
                    const Observation& o = calls[x];
                    if (o.aside) continue;
                    if (o.strand == d) { k.calls.push_back(o); continue; }
                    if (cal.weak(o.quality)) continue;
                    if (truth >= 0 && truth != o.base) agreed = false;
                    truth = o.base;
                    ++good;
                }
                if (good < 3 || !agreed || k.calls.empty()) continue;
                k.truth = static_cast<uint8_t>(truth);
                k.good = static_cast<uint32_t>(good);
                ::steady::sort(k.calls.begin(), k.calls.end(), [](const Observation& a, const Observation& b) {
                    return a.base != b.base ? a.base < b.base : a.quality < b.quality; });
                strands.push_back(std::move(k));
            }
        }
        learnStrands(strands, cal);
    }
    asked.resize(judgedColumns);             // the columns only learned from are not judged
    std::vector<Evidence> evidence(asked.size());
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back([&, t] {
        for (size_t i = static_cast<size_t>(t); i < asked.size(); i += static_cast<size_t>(threads)) {
            std::vector<Observation> here(calls.begin() + begin[i], calls.begin() + begin[i + 1]);
            // Products of rounded numbers depend on their order: one order whatever the threads did.
            ::steady::sort(here.begin(), here.end(), [](const Observation& a, const Observation& b) {
                if (a.fragment != b.fragment) return a.fragment < b.fragment;
                if (a.base != b.base) return a.base < b.base;
                return a.quality != b.quality ? a.quality < b.quality : a.strand < b.strand; });
            evidence[i] = judge(std::move(here), cal);
        }
    });
    for (auto& th : pool) th.join();

    std::vector<uint32_t> recordOf(asked.size());
    std::vector<double> odds(asked.size(), 0), argued;
    for (size_t i = 0, c = 0; i < asked.size(); ++i) {
        while (asked[i] >= offset[c + 1]) ++c;
        recordOf[i] = static_cast<uint32_t>(c);
        if (evidence[i].fragments == 0) {
            ++st.unseen;
            Site s;
            s.record = c; s.position = asked[i] - offset[c]; s.written = records[c][s.position]; s.action = Action::Unseen;
            sites.push_back(s);
            continue;
        }
        odds[i] = oddsAgainst(evidence[i], baseCode(records[c][asked[i] - offset[c]]));
        if (contested(odds[i]) && !bothReal(evidence[i])) argued.push_back(odds[i]);
    }
    st.contestedColumns = argued.size();
    st.contestedWrong = learnShare(argued);
    // How many calls a column of record c may hold by its own depth: a wrong base is contradicted by the depth of
    // its place, more comes from a copy that the records do not hold. Median and spread of the record's columns,
    // the spread never below that of counting; the limit is passed by chance once in kWrongCost.
    std::vector<double> most(records.size(), -1);
    auto depthLimit = [&](size_t c) {
        if (most[c] >= 0) return most[c];
        std::vector<uint32_t> d;
        for (size_t col = offset[c]; col < offset[c + 1]; ++col) { uint32_t n = 0; for (size_t b = 0; b < 8; ++b) n += tally[col * 8 + b]; d.push_back(n); }
        const auto middle = d.begin() + static_cast<long>(d.size() / 2);
        std::nth_element(d.begin(), middle, d.end());
        const uint32_t median = *middle;
        for (uint32_t& x : d) x = x > median ? x - median : median - x;
        std::nth_element(d.begin(), middle, d.end());
        return most[c] = median + kNormalLimit * std::max(kSpread * *middle, std::sqrt(static_cast<double>(median)));
    };
    for (size_t i = 0; i < asked.size(); ++i) {
        if (!contested(odds[i])) continue;
        const Evidence& e = evidence[i];
        Site s;
        s.record = recordOf[i];
        s.position = asked[i] - offset[s.record];
        s.written = records[s.record][s.position];
        const int w = baseCode(s.written);
        Decision d = decide(e, w, st.contestedWrong);
        if (d.action == Action::Mask || d.action == Action::Doubt) {
            uint32_t against = 0;
            for (size_t b = 0; b < 8; ++b) if (static_cast<int>(b & 3) != w) against += tally[static_cast<size_t>(asked[i]) * 8 + b];
            if (against > depthLimit(s.record)) { d.action = Action::Mixed; ++st.foreign; }
        }
        if (d.action == Action::Keep) { st.expectedWrong += d.wrong; continue; }
        // A sequence does not begin or end with N, and an N beside a gap would lengthen the gap.
        const std::string& text = records[s.record];
        if (d.action == Action::Mask && (s.position == 0 || s.position + 1 == text.size() || baseCode(text[s.position - 1]) < 0 || baseCode(text[s.position + 1]) < 0)) d.action = Action::Doubt;
        s.action = d.action;
        s.wrong = d.wrong;
        s.best = codeBase(d.best);
        s.fragments = static_cast<uint32_t>(e.fragments);
        for (uint32_t x = begin[i]; x < begin[i + 1]; ++x) { s.forWritten += calls[x].base == w; s.forBest += calls[x].base == d.best; }
        sites.push_back(s);
    }
    ::steady::sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.record != b.record ? a.record < b.record : a.position < b.position; });
    st.judged = asked.size();
    for (const Site& s : sites) {
        if (s.action == Action::Mask) ++st.masked;
        else if (s.action == Action::Mixed) ++st.mixed;
        else if (s.action == Action::Doubt) { ++st.doubtful; st.expectedWrong += s.wrong; }
    }
    st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return st;
}

}  // namespace

Stats run(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode, std::vector<Site>& sites) {
    try {
        return judgeRecords(records, libraries, threads, mode, sites);
    } catch (const std::bad_alloc&) {   // the assembly is finished: it is written as it is
        sites.clear();
        Stats st;
        st.mode = mode;
        st.idle = "out-of-memory";
        return st;
    }
}

}  // namespace certainty
}  // namespace ts
