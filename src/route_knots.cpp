// See route_knots.h.
#include "route_knots.h"
#include "worker_pool.h"

#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <thread>
#include <unordered_map>
#include <utility>

#include "util.h"
#include "steady_sort.h"
#include "word_places.h"

namespace ts {
namespace knots {

namespace {

int code(char c) { return c == 'A' || c == 'a' ? 0 : c == 'C' || c == 'c' ? 1 : c == 'G' || c == 'g' ? 2 : c == 'T' || c == 't' ? 3 : 4; }
uint64_t mix(uint64_t x) {
    x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29;
    return x;
}
uint32_t unitigOf(uint64_t o) { return static_cast<uint32_t>(o >> 1); }
std::string nameOf(uint64_t o) { return std::to_string(unitigOf(o)) + ((o & 1) ? "-" : "+"); }
std::string namesOf(const Walk& w) {
    std::string s;
    for (const uint64_t o : w) s += (s.empty() ? "" : ",") + nameOf(o);
    return s.empty() ? std::string("-") : s;
}
Walk turned(const Walk& w) {
    Walk v(w.rbegin(), w.rend());
    for (uint64_t& o : v) o ^= 1;
    return v;
}

// fn(i) for i in [0, n), on `threads` threads. What fn writes must depend on i alone.
template <class Fn>
void parallel(size_t n, int threads, Fn fn) {
    std::atomic<size_t> next{0};
    std::exception_ptr failed;
    std::mutex m;
    auto work = [&] {
        try {
            for (size_t i; (i = next.fetch_add(1)) < n;) fn(i);
        } catch (...) {
            std::lock_guard<std::mutex> l(m);
            if (!failed) failed = std::current_exception();
            next = n;
        }
    };
    WorkerPool pool;
    for (int t = 1; t < threads && static_cast<size_t>(t) < n; ++t) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
    if (failed) std::rethrow_exception(failed);
}

// ---- the read files, pair by pair, as sequenced -------------------------------------------------------------

class ReadFile {
public:
    explicit ReadFile(const std::string& path) : g_(path.empty() ? nullptr : gzopen(path.c_str(), "rb")) { if (g_) gzbuffer(g_, 1u << 20); }
    ~ReadFile() { if (g_) gzclose(g_); }
    ReadFile(const ReadFile&) = delete;
    ReadFile& operator=(const ReadFile&) = delete;
    bool open() const { return g_ != nullptr; }
    bool failed() const { int e = 0; if (g_) gzerror(g_, &e); return e != Z_OK && e != Z_STREAM_END; }
    bool next(std::string& seq) {
        seq.clear();
        while (head_.empty()) if (!line(head_)) return false;
        if (head_[0] == '>') {
            for (head_.clear(); line(head_) && (head_.empty() || head_[0] != '>'); head_.clear()) seq += head_;
        } else {
            const bool whole = line(seq) && line(skip_) && line(skip_);
            head_.clear();
            if (!whole) return false;
        }
        for (char& c : seq) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        return true;
    }

private:
    bool line(std::string& out) {
        out.clear();
        for (;;) {
            if (at_ == end_) {
                const int got = g_ ? gzread(g_, buf_, sizeof(buf_)) : 0;
                if (got <= 0) return !out.empty();
                at_ = 0;
                end_ = static_cast<size_t>(got);
            }
            const char* nl = static_cast<const char*>(std::memchr(buf_ + at_, '\n', end_ - at_));
            const size_t stop = nl ? static_cast<size_t>(nl - buf_) : end_;
            out.append(buf_ + at_, stop - at_);
            at_ = nl ? stop + 1 : stop;
            if (nl) {
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            }
        }
    }
    gzFile g_;
    char buf_[1 << 16];
    size_t at_ = 0, end_ = 0;
    std::string head_, skip_;
};

// ---- which reads touch which knot --------------------------------------------------------------------------

// Words of 21 on the pieces of a knot and on the last kReach bases of its ends.
class Touch {
public:
    static constexpr int kWord = 21;
    void add(const std::string& s, int knot) {
        for (size_t i = 0; i + kWord <= s.size(); ++i) {
            uint64_t k = 0;
            if (pack(s, i, k)) v_.push_back({k, knot});
        }
    }
    void done() {
        ::steady::sort(v_.begin(), v_.end(), [](const Seed& a, const Seed& b) { return a.first != b.first ? a.first < b.first : a.second < b.second; });
        v_.erase(std::unique(v_.begin(), v_.end()), v_.end());
        v_.shrink_to_fit();
        head_.assign((size_t(1) << kBits) + 1, 0);
        for (const Seed& s : v_) ++head_[bucket(s.first) + 1];
        for (size_t i = 1; i < head_.size(); ++i) head_[i] += head_[i - 1];
    }
    // The knots that five words spread over the read name.
    void find(const std::string& read, std::vector<int>& hit) const {
        const int n = static_cast<int>(read.size()) - kWord;
        for (int j = 0, last = -1; j < 5 && n >= 0; ++j) {
            const int at = n * j / 4;
            if (at == last) continue;
            last = at;
            uint64_t k = 0;
            if (!pack(read, static_cast<size_t>(at), k)) continue;
            for (uint32_t i = head_[bucket(k)]; i < head_[bucket(k) + 1]; ++i) if (v_[i].first == k) hit.push_back(v_[i].second);
        }
    }

private:
    using Seed = std::pair<uint64_t, int>;
    static constexpr int kBits = 20;
    static size_t bucket(uint64_t k) { return static_cast<size_t>(k >> (2 * kWord - kBits)); }        // sorted by word: buckets are runs
    static bool pack(const std::string& s, size_t at, uint64_t& k) {
        uint64_t a = 0, b = 0;
        for (int i = 0; i < kWord; ++i) {
            const int c = code(s[at + static_cast<size_t>(i)]);
            if (c > 3) return false;
            a = a << 2 | static_cast<uint64_t>(c);
            b |= static_cast<uint64_t>(3 - c) << (2 * i);
        }
        k = std::min(a, b);
        return true;
    }
    std::vector<Seed> v_;
    std::vector<uint32_t> head_;
};

// The pairs of one knot, one read behind the other: four letters in a byte, or as it is if it holds others than A, C, G and T.
struct Bag {
    std::string text;
    std::vector<uint32_t> reads;          // letters << 1 | 1 if written as it is
    void add(const Pair& p) {
        for (const std::string* s : {&p.a, &p.b}) {
            const bool plain = s->find_first_not_of("ACGT") == std::string::npos;
            reads.push_back(static_cast<uint32_t>(s->size() << 1 | (plain ? 0 : 1)));
            if (!plain) { text += *s; continue; }
            for (size_t i = 0; i < s->size(); i += 4) {
                int four = 0;
                for (size_t j = i; j < std::min(s->size(), i + 4); ++j) four |= code((*s)[j]) << (2 * (j - i));
                text += static_cast<char>(four);
            }
        }
    }
    size_t size() const { return reads.size() / 2; }
    std::vector<Pair> pairs() const {
        std::vector<Pair> out(size());
        size_t at = 0;
        for (size_t i = 0; i < reads.size(); ++i) {
            std::string& to = i % 2 ? out[i / 2].b : out[i / 2].a;
            const size_t n = reads[i] >> 1;
            if (reads[i] & 1) { to.assign(text, at, n); at += n; continue; }
            to.resize(n);
            for (size_t j = 0; j < n; ++j) to[j] = "ACGT"[static_cast<unsigned char>(text[at + j / 4]) >> (2 * (j % 4)) & 3];
            at += (n + 3) / 4;
        }
        return out;
    }
};

// ---- where else a read could be at home ---------------------------------------------------------------------

// Words of 25 of the whole graph. best(): the fewest mismatches with which the read lies, whole, on one unitig.
class Whole {
public:
    static constexpr int kWord = 25;
    static constexpr int kNowhere = 1000;
    Whole(const UnitigGraph& g, int threads) {
        for (const Unitig& u : g.nodes) if (!u.deleted) text_.push_back(&u.seq);
        words_ = WordPlaces(text_, kWord, threads);
    }
    int best(const std::string& read) const {
        const int n = static_cast<int>(read.size());
        if (n < kWord) return kNowhere;
        std::vector<uint8_t> s[2];
        for (const char c : read) s[0].push_back(static_cast<uint8_t>(code(c)));
        for (size_t i = s[0].size(); i-- > 0;) s[1].push_back(s[0][i] > 3 ? uint8_t(4) : static_cast<uint8_t>(3 - s[0][i]));
        int top = kNowhere;
        for (const auto& r : s)
            for (int j = 0; j < 5; ++j) {
                const int at = (n - kWord) * j / 4;
                uint64_t k = 0, back = 0;
                bool clean = true;
                for (int i = 0; i < kWord && clean; ++i) { clean = r[static_cast<size_t>(at + i)] < 4; if (clean) WordPlaces::push(k, back, r[static_cast<size_t>(at + i)], kWord); }
                if (!clean) continue;
                int seen = 0;
                for (auto [i, end] = words_.find(std::min(k, back)); i != end && seen < 200; ++i) {
                    const uint64_t where = *i;
                    if ((where & 1) != (k <= back ? 0u : 1u)) continue;            // it stands there on the other strand
                    ++seen;
                    const std::string& u = *text_[where >> 33];
                    const long from = static_cast<long>((where >> 1) & 0xFFFFFFFFull) - at;
                    if (from < 0 || from + n > static_cast<long>(u.size())) continue;
                    int x = 0;
                    for (int q = 0; q < n && x < top; ++q) x += code(u[static_cast<size_t>(from + q)]) != r[static_cast<size_t>(q)];
                    top = std::min(top, x);
                }
                if (top == 0) return 0;
            }
        return top;
    }

private:
    std::vector<const std::string*> text_;
    WordPlaces words_;
};

double drawOf(const Pair& p) {              // in [0, 1), from the first bases of both reads: copies of one molecule share it
    uint64_t x = 1469598103934665603ull;
    for (size_t i = 0; i < 12; ++i)
        for (const std::string* s : {&p.a, &p.b}) x = (x ^ static_cast<uint64_t>(i < s->size() ? (*s)[i] : 0)) * 1099511628211ull;
    return static_cast<double>(mix(mix(x) + 5) >> 11) * (1.0 / 9007199254740992.0);
}

}  // namespace

// ---- the knots --------------------------------------------------------------------------------------------------

int Place::inner() const {
    return static_cast<int>(std::count_if(knot.pieces.begin(), knot.pieces.end(), [](const Piece& p) { return !p.end; }));
}

std::vector<Place> findKnots(const UnitigGraph& g, double* baseOut) {
    const uint32_t n = static_cast<uint32_t>(g.nodes.size());
    // The genome's depth: the median over the bases of the long unitigs.
    std::vector<std::pair<double, double>> d;
    double all = 0, sum = 0, base = 0;
    for (const Unitig& u : g.nodes)
        if (!u.deleted && u.seq.size() >= kBaseLength) { d.push_back({u.coverage, static_cast<double>(u.seq.size())}); all += static_cast<double>(u.seq.size()); }
    ::steady::sort(d.begin(), d.end());
    for (const auto& x : d) { sum += x.second; if (sum >= all / 2) { base = x.first; break; } }
    if (baseOut) *baseOut = base;
    if (!(base > 0)) return {};
    std::vector<char> end(n, 0);
    for (uint32_t u = 0; u < n; ++u) end[u] = !g.nodes[u].deleted && g.nodes[u].seq.size() >= kEndLength && g.nodes[u].coverage <= kEndDepth * base;

    // Ends of unitigs that a link ties together belong to one knot; a short or repeated unitig ties its own two
    // ends, a long single-copy one does not. Side o = the end by which a walk leaves the oriented unitig o.
    std::vector<uint32_t> up(2 * static_cast<size_t>(n));
    std::iota(up.begin(), up.end(), 0u);
    auto find = [&](uint32_t x) { while (up[x] != x) x = up[x] = up[up[x]]; return x; };
    auto next = [&](uint32_t o, size_t i) {
        const ts::Link& l = g.exits(o >> 1, static_cast<int>(o & 1))[i];
        return l.to << 1 | static_cast<uint32_t>(UnitigGraph::enterOrient(l));
    };
    auto steps = [&](uint32_t o) { return g.nodes[o >> 1].deleted ? size_t(0) : g.exits(o >> 1, static_cast<int>(o & 1)).size(); };
    auto live = [&](uint32_t o) {
        for (size_t i = 0; i < steps(o); ++i) if (!g.nodes[next(o, i) >> 1].deleted) return true;
        return false;
    };
    for (uint32_t o = 0; o < 2 * n; ++o)
        for (size_t i = 0; i < steps(o); ++i) if (!g.nodes[next(o, i) >> 1].deleted) up[find(o)] = find(next(o, i) ^ 1);
    for (uint32_t u = 0; u < n; ++u) if (!end[u]) up[find(2 * u)] = find(2 * u + 1);
    struct Group { std::vector<uint32_t> exits, inner; };
    std::map<uint32_t, Group> groups;
    for (uint32_t o = 0; o < 2 * n; ++o) {
        if (g.nodes[o >> 1].deleted) continue;
        if (end[o >> 1]) { if (live(o)) groups[find(o)].exits.push_back(o); }
        else if (!(o & 1)) groups[find(o)].inner.push_back(o >> 1);
    }
    std::vector<const Group*> order;
    for (const auto& e : groups) if (e.second.exits.size() >= 2) order.push_back(&e.second);
    ::steady::sort(order.begin(), order.end(), [](const Group* a, const Group* b) {
        return a->inner.size() != b->inner.size() ? a->inner.size() < b->inner.size() : a->exits < b->exits;
    });

    std::vector<Place> out;
    const int overlap = g.k() - 1;
    for (const Group* q : order) {
        Place p;
        std::map<uint32_t, int> id;
        auto add = [&](uint32_t u) {
            if (!id.emplace(u, static_cast<int>(p.unitig.size())).second) return;
            p.unitig.push_back(u);
            Piece x;
            x.seq = g.nodes[u].seq;
            x.depth = g.nodes[u].coverage;
            x.end = end[u] != 0;
            p.knot.pieces.push_back(std::move(x));
        };
        for (const uint32_t o : q->exits) add(o >> 1);
        for (const uint32_t u : q->inner) add(u);
        std::set<uint32_t> sides(q->exits.begin(), q->exits.end());
        for (const uint32_t u : q->inner) { sides.insert(2 * u); sides.insert(2 * u + 1); }
        for (const uint32_t o : sides)
            for (size_t i = 0; i < steps(o); ++i) {
                const uint32_t t = next(o, i);
                if (sides.count(t ^ 1)) p.knot.links.push_back({2 * id[o >> 1] + static_cast<int>(o & 1), 2 * id[t >> 1] + static_cast<int>(t & 1), overlap});
            }
        for (const uint32_t o : q->exits) p.knot.exits.push_back(2 * id[o >> 1] + static_cast<int>(o & 1));
        out.push_back(std::move(p));
    }
    return out;
}

// ---- the questions ------------------------------------------------------------------------------------------------

Result run(const Input& in, Solver& solver) {
    Result r;
    const UnitigGraph& g = *in.graph;
    r.places = findKnots(g, &r.base);
    std::vector<ts::Library> files;
    for (const ts::Library& l : in.libraries) if (l.interleaved || !l.r2.empty()) files.push_back(l);
    size_t wanted = 0;
    for (Place& p : r.places) {
        if (p.inner() > in.maxPieces) p.skip = "more than " + std::to_string(in.maxPieces) + " pieces";
        wanted += p.skip.empty();
    }
    if (files.empty()) r.idle = "no read pairs";
    else if (!(r.base > 0)) r.idle = "no long unitig";
    else if (!wanted) r.idle = "no knot to ask about";

    // One pass over the read files: a sample to learn from, and for every knot the pairs that touch it.
    Library lib;
    lib.word = g.k();
    lib.threads = in.threads;
    std::vector<Bag> bags(r.places.size());
    if (r.idle.empty()) {
        util::Timer t;
        Touch touch;
        for (size_t k = 0; k < r.places.size(); ++k) {
            const Place& p = r.places[k];
            if (!p.skip.empty()) continue;
            for (const Piece& x : p.knot.pieces) if (!x.end) touch.add(x.seq, static_cast<int>(k));
            for (const Side e : p.knot.exits) {
                const std::string& s = p.knot.pieces[static_cast<size_t>(e / 2)].seq;       // both strands have the same words
                touch.add(s.size() <= kReach ? s : (e & 1) ? s.substr(0, kReach) : s.substr(s.size() - kReach), static_cast<int>(k));
            }
        }
        touch.done();
        const double share = in.pairs > kSample ? kSample / in.pairs : 1;
        // Some ten thousand pairs at a time: the two files are read side by side, the pairs looked at by all threads and put
        // away in their order.
        constexpr size_t kSome = 1 << 15, kBlock = 512;
        std::vector<Pair> some(kSome);
        struct Looked { std::vector<std::pair<uint32_t, int>> touches; std::vector<char> drawn; };       // pair of the block, knot
        std::vector<Looked> looked(kSome / kBlock);
        for (const ts::Library& l : files) {
            ReadFile a(l.r1), b(l.interleaved ? std::string() : l.r2);
            if (!a.open() || (!l.interleaved && !b.open())) { r.idle = "a read file cannot be opened"; break; }
            bool failed = false;
            for (bool more = true; more;) {
                size_t n = 0;
                failed = a.failed() || b.failed();
                if (l.interleaved) {
                    while (n < kSome && a.next(some[n].a) && a.next(some[n].b)) ++n;
                    failed = a.failed();
                } else {
                    // How many reads each file gave, and after how many it was first seen to be broken.
                    size_t got[2] = {0, 0}, broken[2] = {kSome + 1, kSome + 1};
                    parallel(2, in.threads, [&](size_t f) {
                        ReadFile& file = f ? b : a;
                        for (bool ok = true; ok && got[f] < kSome; got[f] += ok) {
                            ok = file.next(f ? some[got[f]].b : some[got[f]].a);
                            if (broken[f] > kSome && file.failed()) broken[f] = got[f];
                        }
                    });
                    n = std::min(got[0], got[1]);
                    failed = failed || broken[0] <= n || broken[1] < n + (got[0] > n);     // what lies behind the last pair is not asked for
                }
                more = n == kSome;
                parallel((n + kBlock - 1) / kBlock, in.threads, [&](size_t q) {
                    Looked& x = looked[q];
                    x.touches.clear();
                    x.drawn.assign(kBlock, 0);
                    std::vector<int> hit;
                    for (size_t i = q * kBlock; i < std::min(n, (q + 1) * kBlock); ++i) {
                        const Pair& p = some[i];
                        x.drawn[i - q * kBlock] = share >= 1 || drawOf(p) < share;
                        hit.clear();
                        touch.find(p.a, hit);
                        touch.find(p.b, hit);
                        ::steady::sort(hit.begin(), hit.end());
                        hit.erase(std::unique(hit.begin(), hit.end()), hit.end());
                        for (const int k : hit) x.touches.push_back({static_cast<uint32_t>(i), k});
                    }
                });
                r.pairs += n;
                for (size_t q = 0; q * kBlock < n; ++q) {
                    for (size_t i = q * kBlock; i < std::min(n, (q + 1) * kBlock); ++i) if (looked[q].drawn[i - q * kBlock]) lib.pairs.push_back(some[i]);
                    for (const auto& t : looked[q].touches) {
                        Place& p = r.places[static_cast<size_t>(t.second)];
                        Bag& bag = bags[static_cast<size_t>(t.second)];
                        if (!p.skip.empty()) continue;
                        if (bag.size() >= kMaxPairs) { p.skip = "too many pairs"; bag = Bag(); continue; }
                        bag.add(some[t.first]);
                    }
                }
            }
            if (failed) { r.idle = "a read file cannot be read to its end"; break; }
        }
        r.sampled = lib.pairs.size();
        lib.kept = r.pairs ? static_cast<double>(r.sampled) / static_cast<double>(r.pairs) : 1;
        r.readSeconds = t.elapsed();
        if (r.idle.empty() && !r.sampled) r.idle = "no read pairs";
    }
    if (r.idle.empty()) {
        util::Timer t;
        for (const Unitig& u : g.nodes)
            if (!u.deleted && u.seq.size() >= kEndLength && u.coverage <= kEndDepth * r.base && u.coverage > kSingleDepth * r.base) lib.single.push_back(u.seq);
        if (!solver.learn(std::move(lib), r.library)) r.idle = "the solver cannot judge this library";
        r.learnSeconds = t.elapsed();
    }
    lib = Library();

    std::vector<std::vector<Answer>> answers(r.places.size());
    if (r.idle.empty()) {
        util::Timer t;
        const Whole whole(g, in.threads);
        std::vector<size_t> order;                     // the heavy ones first, so that no thread is left with one at the end
        for (size_t k = 0; k < r.places.size(); ++k) if (r.places[k].skip.empty()) order.push_back(k);
        auto weight = [&](size_t k) { return static_cast<double>(r.places[k].inner()) * static_cast<double>(r.places[k].knot.exits.size()); };
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return weight(a) > weight(b); });
        parallel(order.size(), in.threads, [&](size_t i) {
            const size_t k = order[i];
            Knot q = r.places[k].knot;
            q.pairs = bags[k].pairs();
            bags[k] = Bag();
            q.elsewhere = [&whole](const std::string& read) { return whole.best(read); };
            answers[k] = solver.solve(std::move(q));
        });
        r.solveSeconds = t.elapsed();
    }

    // Both ends of a join are asked. Only what both say counts.
    for (size_t k = 0; k < r.places.size(); ++k) {
        const Place& p = r.places[k];
        auto out = [&](const std::vector<Side>& w) {
            Walk v;
            for (const Side s : w) v.push_back(static_cast<uint64_t>(p.unitig[static_cast<size_t>(s / 2)]) << 1 | static_cast<uint64_t>(s & 1));
            return v;
        };
        std::vector<Row> rows;
        for (size_t i = 0; i < p.knot.exits.size(); ++i) {
            Row x;
            x.knot = static_cast<int>(k);
            x.from = out({p.knot.exits[i]})[0];
            if (i < answers[k].size()) {
                x.answer = std::move(answers[k][i]);
                x.walk = out(x.answer.walk);
                x.second = out(x.answer.second);
            }
            x.verdict = !r.idle.empty() || !p.skip.empty() ? "not_asked" : "open";
            rows.push_back(std::move(x));
        }
        // The other exits of the knot saw the same pairs. One that leads into an end of the walk with more than the
        // probability the walk leaves for everything else contradicts it.
        auto claimed = [&](uint64_t a, uint64_t b) {
            std::pair<double, uint64_t> most{0, 0};
            for (const Row& z : rows) {
                if (z.from == a || z.from == b) continue;
                auto count = [&](const Walk& w, double p) {
                    if (w.size() > 1 && ((w.back() ^ 1) == a || (w.back() ^ 1) == b)) most = std::max(most, std::make_pair(p, z.from));
                };
                count(z.walk, z.answer.p);
                count(z.second, z.answer.p2);
            }
            return most;
        };
        for (Row& x : rows) {
            if (x.walk.size() < 2 || x.walk.front() != x.from || !(x.answer.p >= kSure)) continue;
            x.verdict = "one_side";
            const Walk back = turned(x.walk);
            for (const Row& y : rows)
                if (&y != &x && y.from == back.front() && y.walk == back && y.answer.p >= kSure) {
                    const auto other = claimed(x.from, back.front());
                    if (other.first > 1 - kSure) {
                        char b[80];
                        std::snprintf(b, sizeof b, "%s claims one of the ends with p=%.4f", nameOf(other.second).c_str(), other.first);
                        x.verdict = "contradicted";
                        x.answer.why = b;
                        continue;
                    }
                    x.verdict = "agreed";
                    if (x.walk < back) r.walks.push_back(x.walk);
                }
        }
        for (Row& x : rows) r.rows.push_back(std::move(x));
    }
    return r;
}

// ---- the answers in the resolver's chains --------------------------------------------------------------------------

Installed install(const std::vector<Walk>& walks, const std::vector<char>& seed, std::vector<Walk>& chains) {
    Installed out;
    constexpr size_t kNone = static_cast<size_t>(-1);
    std::vector<size_t> owner(seed.size(), kNone);
    for (size_t c = 0; c < chains.size(); ++c) for (const uint64_t o : chains[c]) owner[unitigOf(o)] = c;
    for (const Walk& w : walks) {
        auto refuse = [&](const char* why) { out.what.push_back(why); };
        if (w.size() < 2 || !seed[unitigOf(w.front())] || !seed[unitigOf(w.back())]) { refuse("an end is no single copy for the resolver"); continue; }
        const size_t a = owner[unitigOf(w.front())], b = owner[unitigOf(w.back())];
        if (a == kNone || b == kNone) { refuse("an end is taken"); continue; }
        if (a == b) { refuse("closes a ring"); continue; }
        Walk x = chains[a], y = chains[b];
        if (x.back() != w.front()) x = turned(x);
        if (y.front() != w.back()) y = turned(y);
        if (x.back() != w.front() || y.front() != w.back()) { refuse("an end is taken"); continue; }
        // A short unitig that is a chain of its own is taken in. One that is inside another walk already is there twice.
        for (size_t i = 1; i + 1 < w.size(); ++i) {
            const size_t c = owner[unitigOf(w[i])];
            if (c != kNone && c != a && c != b && chains[c].size() == 1) { chains[c].clear(); owner[unitigOf(w[i])] = kNone; }
        }
        x.insert(x.end(), w.begin() + 1, w.end() - 1);
        x.insert(x.end(), y.begin(), y.end());
        for (const uint64_t o : y) owner[unitigOf(o)] = a;
        chains[a] = std::move(x);
        chains[b].clear();
        for (size_t i = 0; i < w.size(); ++i) {
            const uint32_t u = unitigOf(w[i]);
            if (!seed[u]) continue;
            const uint64_t enters = static_cast<uint64_t>(u) << 1 | (w[i] & 1), leaves = enters ^ 1;
            if (i > 0) out.fixed.push_back(enters);
            if (i + 1 < w.size()) out.fixed.push_back(leaves);
        }
        ++out.laid;
        out.what.push_back("laid");
    }
    ::steady::sort(out.fixed.begin(), out.fixed.end());
    out.fixed.erase(std::unique(out.fixed.begin(), out.fixed.end()), out.fixed.end());
    return out;
}

// ---- the log ---------------------------------------------------------------------------------------------------------

namespace {
long lengthOf(const UnitigGraph& g, const Walk& w) {        // bases between the two ends; negative where they overlap
    const long overlap = g.k() - 1;
    long n = -overlap;
    for (size_t i = 1; i + 1 < w.size(); ++i) n += static_cast<long>(g.nodes[unitigOf(w[i])].seq.size()) - overlap;
    return n;
}
}  // namespace

void compare(Result& r, const UnitigGraph& g, const std::vector<Path>& paths) {
    std::vector<char> end(g.nodes.size(), 0);
    for (const Place& p : r.places) for (size_t i = 0; i < p.unitig.size(); ++i) if (p.knot.pieces[i].end) end[p.unitig[i]] = 1;
    std::unordered_map<uint32_t, std::vector<std::pair<size_t, size_t>>> at;
    for (size_t p = 0; p < paths.size(); ++p)
        for (size_t i = 0; i < paths[p].unitigs->size(); ++i) if (end[unitigOf((*paths[p].unitigs)[i])]) at[unitigOf((*paths[p].unitigs)[i])].push_back({p, i});
    for (Row& x : r.rows) {
        x.engine = "absent";
        const auto it = at.find(unitigOf(x.from));
        if (it == at.end()) continue;
        x.engine = "open";
        for (const auto& hit : it->second) {
            const Walk& w = *paths[hit.first].unitigs;
            const std::vector<int>& gaps = *paths[hit.first].gaps;
            const bool on = w[hit.second] == x.from;
            Walk way{x.from};
            size_t i = hit.second;
            bool gap = false;
            while (on ? i + 1 < w.size() : i > 0) {
                gap = gap || (on ? gaps[i + 1] : gaps[i]) > 0;
                i = on ? i + 1 : i - 1;
                way.push_back(on ? w[i] : w[i] ^ 1);
                if (end[unitigOf(w[i])]) break;
            }
            if (way.size() < 2) continue;
            if (!end[unitigOf(way.back())]) { x.engine = gap ? "open_after_gap" : "open_after:" + namesOf(Walk(way.begin() + 1, way.end())); continue; }
            if (gap) x.engine = "gap_to:" + nameOf(way.back());
            else if (way == x.walk) x.engine = "same";
            else if (!x.walk.empty() && way.back() == x.walk.back())
                x.engine = "other_way:" + std::to_string(lengthOf(g, way) - lengthOf(g, x.walk)) + ":" + namesOf(way);
            else x.engine = "other_end:" + namesOf(way);
            break;
        }
    }
}

void log(const Result& r, const UnitigGraph& g, int mode) {
    std::map<std::string, size_t> verdicts, engine;
    size_t asked = 0;
    for (const Place& p : r.places) asked += r.idle.empty() && p.skip.empty();
    std::fprintf(stderr, "[route-solver] mode=%d k=%d knots=%zu asked=%zu base_depth=%.1f pairs=%zu sample=%zu read=%.1fs learn=%.1fs solve=%.1fs%s%s\n", mode, g.k(), r.places.size(),
                 asked, r.base, r.pairs, r.sampled, r.readSeconds, r.learnSeconds, r.solveSeconds, r.idle.empty() ? "" : " idle=", r.idle.c_str());
    if (!r.library.empty()) std::fprintf(stderr, "[route-solver-library] %s\n", r.library.c_str());
    // One knot is asked by one thread: the dearest one says how long the step takes at least. An exit at the limit stays open.
    std::vector<double> work(r.places.size(), 0);
    size_t cut = 0;
    for (const Row& x : r.rows) { work[static_cast<size_t>(x.knot)] += x.answer.work; cut += x.answer.why.compare(0, 10, "work limit") == 0; }
    if (asked) {
        const size_t top = static_cast<size_t>(std::max_element(work.begin(), work.end()) - work.begin());
        const Place& p = r.places[top];
        size_t bases = 0, longest = 0;
        for (const Piece& x : p.knot.pieces) if (!x.end) { bases += x.seq.size(); longest = std::max(longest, x.seq.size()); }
        std::fprintf(stderr, "[route-solver-work] all=%.1f exits_left_open_at_the_limit=%zu dearest_knot=%zu work=%.1f pieces=%d exits=%zu bases_inside=%zu longest_inside=%zu\n",
                     std::accumulate(work.begin(), work.end(), 0.0), cut, top, work[top], p.inner(), p.knot.exits.size(), bases, longest);
    }
    for (const Row& x : r.rows) {
        const Place& p = r.places[static_cast<size_t>(x.knot)];
        ++verdicts[x.verdict];
        // A laid walk is no opinion of the resolver: "laid", not "same".
        const std::string did = x.engine.empty() ? "-" : mode == 1 && x.verdict == "agreed" && x.engine == "same" ? "laid" : x.engine;
        const std::string kind = did.substr(0, did.find(':'));
        if (x.verdict == "agreed") ++engine[kind];
        std::map<uint64_t, int> turns;
        int most = 1;
        for (const uint64_t o : x.walk) most = std::max(most, ++turns[o]);
        std::fprintf(stderr, "[route-solver-exit] knot=%d pieces=%d exits=%zu from=%s to=%s verdict=%s p=%.5f p2=%.5f len=%ld turns=%d engine=%s walk=%s second=%s why=\"%s\" %s\n",
                     x.knot, p.inner(), p.knot.exits.size(), nameOf(x.from).c_str(), x.walk.empty() ? "-" : nameOf(x.walk.back()).c_str(), x.verdict.c_str(), x.answer.p,
                     x.answer.p2, x.walk.size() > 1 ? lengthOf(g, x.walk) : 0, most, did.c_str(), namesOf(x.walk).c_str(),
                     namesOf(x.second).c_str(), p.skip.empty() ? x.answer.why.c_str() : p.skip.c_str(), x.answer.more.c_str());
    }
    std::string text;
    for (const auto& v : verdicts) text += " " + v.first + "=" + std::to_string(v.second);
    text += " walks=" + std::to_string(r.walks.size()) + " engine_at_agreed_exits:";
    for (const auto& v : engine) text += " " + v.first + "=" + std::to_string(v.second);
    std::fprintf(stderr, "[route-solver-result] mode=%d k=%d exits=%zu%s\n", mode, g.k(), r.rows.size(), text.c_str());
}

// ---- the step from one k to the next -------------------------------------------------------------------------------

std::vector<Road> roads(const Result& r, const UnitigGraph& g, size_t flank) {
    std::vector<Road> out;
    const size_t overlap = static_cast<size_t>(g.k() - 1);
    for (const Walk& w : r.walks) {
        auto text = [&](uint64_t o) { return (o & 1) ? reverseComplement(g.nodes[unitigOf(o)].seq) : g.nodes[unitigOf(o)].seq; };
        Road x;
        x.k = g.k();
        x.from = nameOf(w.front());
        x.to = nameOf(w.back());
        const std::string a = text(w.front()), b = text(w.back());
        x.text = a.substr(a.size() - std::min(a.size(), std::max(flank, overlap)));
        for (size_t i = 1; i + 1 < w.size(); ++i) x.text += text(w[i]).substr(overlap);
        x.text += b.substr(overlap, flank > overlap ? flank - overlap : 0);
        x.copies = r.base > 0 ? std::min(g.nodes[unitigOf(w.front())].coverage, g.nodes[unitigOf(w.back())].coverage) / r.base : 1;
        x.length = lengthOf(g, w);
        out.push_back(std::move(x));
    }
    return out;
}

void logRoads(const std::vector<Road>& roads, const std::vector<std::string>& seqs) {
    size_t held = 0;
    for (const Road& x : roads) {
        const std::string back = reverseComplement(x.text);
        bool in = false;
        for (const std::string& s : seqs) in = in || s.find(x.text) != std::string::npos || s.find(back) != std::string::npos;
        held += in;
        std::fprintf(stderr, "[route-solver-road] k=%d from=%s to=%s len=%ld copies=%.2f in_sequences=%d text=%s\n", x.k, x.from.c_str(), x.to.c_str(), x.length, x.copies, in ? 1 : 0, x.text.c_str());
    }
    std::fprintf(stderr, "[route-solver-roads] roads=%zu in_sequences=%zu\n", roads.size(), held);
}

}  // namespace knots
}  // namespace ts
