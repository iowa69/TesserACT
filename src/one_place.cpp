#include "one_place.h"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <exception>
#include <future>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <new>
#include <set>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>

#include "envflags.h"
#include "head_letters.h"
#include "memory_plan.h"
#include "read_ahead.h"
#include "reads_place.h"
#include "resolve.h"
#include "rule_count.h"
#include "util.h"
#include "shares.h"
#include "steady_sort.h"
#include "texts_away.h"
#include "word_places.h"
#include "program.h"

namespace ts {
namespace oneplace {

int mode() { return static_cast<int>(env::integer("TESSERACT_ONE_PLACE", 0)); }

const char* roadName(Road r) {
    return r == Road::Graph ? "graph" : r == Road::Scrap ? "graph*" : r == Road::Overlap ? "overlap" : r == Road::Ends ? "ends" : "read";
}

Graph fromUnitigs(const UnitigGraph& g) {
    Graph G;
    G.overlap = std::max(0, g.k() - 1);
    std::vector<int> number(g.nodes.size(), -1);
    for (size_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted) continue;
        number[u] = static_cast<int>(G.seq.size());
        G.seq.push_back(g.nodes[u].seq);
        G.depth.push_back(g.nodes[u].coverage);
    }
    G.out.resize(2 * G.seq.size());
    auto add = [&](int from, int to) {
        std::vector<int>& o = G.out[from];
        if (std::find(o.begin(), o.end(), to) == o.end()) o.push_back(to);
    };
    // Leaving through end 1 is reading forward, entering at end 0 too (graph.h). Both strands of every link.
    for (size_t u = 0; u < g.nodes.size(); ++u) {
        if (number[u] < 0) continue;
        for (int e = 0; e < 2; ++e)
            for (const Link& l : g.nodes[u].ends[e]) {
                if (l.to >= number.size() || number[l.to] < 0) continue;
                const int a = 2 * number[u] + (e == 1 ? 0 : 1), b = 2 * number[l.to] + (l.toEnd == 0 ? 0 : 1);
                add(a, b);
                add(b ^ 1, a ^ 1);
            }
    }
    return G;
}

namespace {

constexpr int kWord = 31;            // word of the index over the contigs
constexpr int kMaxReach = 1500;      // no molecule is asked to reach further
constexpr int kMaxInsert = 4000;
constexpr double kSide = 4.5;        // log10 weight a molecule must bring on EACH side of a join: about eight good bases, chance 1 in 30,000
constexpr double kAnchor = 9.0;      // log10 weight that fixes a whole mate on one side
constexpr double kManyCopies = 1.6;  // from this multiple of the usual depth on, a piece stands in more than one place
constexpr long kMinProper = 1000;    // fewer pairs inside contigs teach no rates
constexpr double kThinnest = 0.3;   // copies per chromosome of the thinnest real plasmids
constexpr int kLeastTwin = 20;       // a stretch resembles another by this score (+1, -3): once in a million by chance
constexpr char kNoQuality = '5';     // FASTA reads: every base counts as Q20

int code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; }
char complement(char c) { return c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N'; }
std::string turned(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[s.size() - 1 - i] = complement(s[i]);
    return r;
}

// Every word of k bases whose start is a multiple of `step`: fn(start, word, its reverse complement).
template <class Fn>
void words(const std::string& s, int k, int step, Fn fn) {
    const uint64_t mask = (1ull << (2 * k)) - 1;
    uint64_t a = 0, b = 0;
    int run = 0;
    for (int i = 0; i < static_cast<int>(s.size()); ++i) {
        const int c = code(s[i]);
        if (c < 0) { run = 0; a = b = 0; continue; }
        a = ((a << 2) | static_cast<uint64_t>(c)) & mask;
        b = (b >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (k - 1)));
        if (++run >= k && (i - k + 1) % step == 0) fn(i - k + 1, a, b);
    }
}

using shares::inParts;
using shares::parallel;

struct Place {                       // read r of a molecule (rev: its reverse complement) lies on `contig`
    int8_t r;
    bool rev;
    int contig;
    int d;                           // position of its first base; may be negative
    int words;                       // words that say so
    int lo, hi;                      // the first and the last of them on the contig
};
struct Molecule {
    std::string s[2], q[2];
    std::vector<Place> at;
};
// The molecules in memory, one after the other in blocks. A letter and its quality are one byte (5 * quality + letter) where that says both
// exactly, as it does for A, C, G, T and N with qualities up to 50, and a place takes 15 bytes; a molecule with anything else is kept as it is.
class Molecules {
public:
    size_t size() const { return at_.size(); }
    void add(const Molecule& m) {
        const bool plain = fits(m);
        const size_t letters = m.s[0].size() + m.s[1].size(), bytes = 13 + (plain ? letters + 15 * m.at.size() : 2 * letters + sizeof(Place) * m.at.size());
        if (blocks_.empty() || used_ + bytes > room_) {
            room_ = std::max(bytes, kBlock);
            blocks_.emplace_back(new uint8_t[room_]);
            used_ = 0;
        }
        at_.push_back(static_cast<uint64_t>(blocks_.size() - 1) << 32 | used_);
        uint8_t* o = blocks_.back().get() + used_;
        used_ += bytes;
        *o++ = plain;
        put(o, static_cast<uint32_t>(m.s[0].size()));
        put(o, static_cast<uint32_t>(m.s[1].size()));
        put(o, static_cast<uint32_t>(m.at.size()));
        for (int r = 0; r < 2; ++r) {
            const std::string &s = m.s[r], &q = m.q[r];
            if (plain) for (size_t i = 0; i < s.size(); ++i) *o++ = static_cast<uint8_t>((q[i] - 33) * 5 + (s[i] == 'N' ? 4 : code(s[i])));
            else { std::memcpy(o, s.data(), s.size()); std::memcpy(o + s.size(), q.data(), s.size()); o += 2 * s.size(); }
        }
        for (const Place& z : m.at) {
            if (!plain) { put(o, z); continue; }
            *o++ = static_cast<uint8_t>(z.r << 1 | (z.rev ? 1 : 0));
            put(o, z.contig);
            put(o, z.d);
            put(o, static_cast<uint16_t>(z.words));
            put(o, static_cast<uint16_t>(z.lo - z.d));
            put(o, static_cast<uint16_t>(z.hi - z.d));
        }
    }
    void get(size_t id, Molecule& m) const {
        const uint8_t* o = blocks_[at_[id] >> 32].get() + (at_[id] & 0xFFFFFFFFu);
        const bool plain = *o++ != 0;
        uint32_t n[3];
        for (uint32_t& x : n) take(o, x);
        for (int r = 0; r < 2; ++r) {
            std::string &s = m.s[r], &q = m.q[r];
            s.resize(n[r]);
            q.resize(n[r]);
            if (plain) for (size_t i = 0; i < n[r]; ++i, ++o) { s[i] = "ACGTN"[*o % 5]; q[i] = static_cast<char>(33 + *o / 5); }
            else { std::memcpy(&s[0], o, n[r]); std::memcpy(&q[0], o + n[r], n[r]); o += 2 * size_t{n[r]}; }
        }
        m.at.resize(n[2]);
        for (Place& z : m.at) {
            if (!plain) { take(o, z); continue; }
            uint16_t words, lo, hi;
            z.r = static_cast<int8_t>(*o >> 1);
            z.rev = *o++ & 1;
            take(o, z.contig);
            take(o, z.d);
            take(o, words);
            take(o, lo);
            take(o, hi);
            z.words = words;
            z.lo = z.d + lo;
            z.hi = z.d + hi;
        }
    }

private:
    static constexpr size_t kBlock = size_t{1} << 22;
    template <class T> static void put(uint8_t*& o, const T& x) { std::memcpy(o, &x, sizeof(T)); o += sizeof(T); }
    template <class T> static void take(const uint8_t*& o, T& x) { std::memcpy(&x, o, sizeof(T)); o += sizeof(T); }
    static bool fits(const Molecule& m) {
        for (int r = 0; r < 2; ++r) for (size_t i = 0; i < m.s[r].size(); ++i) if ((code(m.s[r][i]) < 0 && m.s[r][i] != 'N') || m.q[r][i] < 33 || m.q[r][i] > 83) return false;
        const auto small = [](int x) { return x >= 0 && x <= UINT16_MAX; };
        for (const Place& z : m.at) if (!small(z.words) || !small(z.lo - z.d) || !small(z.hi - z.d)) return false;
        return true;
    }
    std::vector<std::unique_ptr<uint8_t[]>> blocks_;
    std::vector<uint64_t> at_;       // block and place in it
    size_t used_ = 0, room_ = 0;
};
struct Seeds {                       // where the two reads of a pair lie
    bool plain = false;              // both in one place, facing each other in one contig
    std::vector<Place> a, b;
};
struct Candidate {
    int x, y, gap;
    std::string mid;                 // the bases between, gap > 0
    Road road;
    bool graph() const { return road == Road::Graph || road == Road::Scrap; }
};
struct Evidence {
    int reads = 0, pairs = 0, contrary = 0, leftOnly = 0, rightOnly = 0, unsure = 0, spelled = 0;
    double expect = 0, expectReads = 0, fit = 0;
    double peekX = 0, peekY = 0;     // reads that pass an end by a few bases only
    std::string H, plain;            // the text around the join, see Join::junction and Join::plain
    std::vector<size_t> unknown;     // see Join::unknown
    int xU = 0, yU = 0;              // where X alone ends in it, and where Y alone begins
    bool agree = false;              // the two ends themselves say every word of the junction
    int differ = 0;                  // letters in which the two ends disagree where they are said to overlap
};
struct Row { Candidate c; Evidence e; double lengthOdds = 1e9, shown = 0; Proof proof; std::vector<std::string> rivals; };

using ShortWords = std::unordered_multimap<uint32_t, int>;
constexpr int kShort = 14;
ShortWords shortWords(const std::string& H) {
    ShortWords w;
    words(H, kShort, 1, [&](int p, uint64_t a, uint64_t) { w.insert({static_cast<uint32_t>(a), p}); });
    return w;
}
struct Fixed {                       // a molecule with one mate fixed in a single-copy flank
    std::string s, q;                // that mate
    std::string mt, mq;              // the other one, as it reads along the version
    bool rev, left;
    int d;                           // left flank: start of the fixed mate; right flank: from its start to the end of the version
};
struct Sight { double own; std::vector<std::array<double, 2>> at; };   // the fixed mate; every place of the other: bases, chance of the distance

class Solver {
public:
    Solver(const std::vector<std::string>& contigs, Graph graph, int threads);
    Seeds seed(const Pair& p) const;
    void add(const Pair& p, const Seeds& s);
    std::vector<Join> solve(const std::vector<char>& finished, const std::vector<double>& depths);
    Rates rate;

private:
    // ---- contigs and the index of their words
    int n = 0, threads = 1;
    long total = 0, readBases = 0;
    std::vector<std::string> C, R;                 // both strands
    WordPlaces index;
    const std::string& text(int o) const { return (o & 1) ? R[o >> 1] : C[o >> 1]; }
    int len(int o) const { return static_cast<int>(C[o >> 1].size()); }
    std::vector<size_t> sizes() const { std::vector<size_t> v; for (const std::string& c : C) v.push_back(c.size()); return v; }
    static uint64_t mix(uint64_t x) {
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ull;
        x ^= x >> 27; x *= 0x94d049bb133111ebull;
        return x ^ (x >> 31);
    }
    void place(const std::string& s, int r, int step, std::vector<Place>& out) const;

    // ---- what the reads teach
    std::vector<std::vector<float>> depth;         // per 100 bases
    std::vector<std::vector<int>> over;            // pairs across every 1000th base
    std::vector<double> copies;                    // of every contig, by depth
    std::vector<long> inserts;
    std::vector<double> pdf, beyond;               // of the insert length; chance of this length or more
    Molecules kept;                                // near a contig end
    std::vector<std::vector<int>> atEnd;           // by oriented contig: molecules near its end
    float good[64], bad[64];
    long contrarySeen = 0, contraryBad = 0;
    struct Stray { int p1, d1, p2, d2; };
    std::vector<Stray> strays;                     // mates deep inside two contigs
    float weigh(char c, char q, char h) const {    // log10 of: this call if the genome has h, against a random base
        if (code(c) < 0 || code(h) < 0) return 0.f;
        const int k = std::min(63, std::max(0, static_cast<int>(q) - 33));
        return c == h ? good[k] : bad[k];
    }
    void cover(const std::vector<Place>& v, const std::string& s, int step);
    void keep(const Molecule& m);
    void sampleContrary(const Pair& p, const Place& z);
    void turn(const Place& z, const Molecule& f, int o, bool& rev, int& d) const {   // the placement as it reads along oriented contig o
        if (o & 1) { rev = !z.rev; d = len(o) - (z.d + static_cast<int>(f.s[z.r].size())); }
        else { rev = z.rev; d = z.d; }
    }

    // ---- the graph
    Graph G;
    std::vector<std::string> back;                 // its segments, reverse complement
    const std::string& segment(int o) const { return (o & 1) ? back[o >> 1] : G.seq[o >> 1]; }
    std::vector<char> segMany, segTaken, segScrap; // stands in several places; lies in a contig already; in a left-over scrap only
    std::vector<std::vector<std::pair<int, int>>> startsAt;   // by oriented segment: contigs that start in it, and where
    std::vector<std::pair<int, int>> begin;        // by oriented contig: segment and position of its start
    std::vector<char> dead, repeatContig;          // by oriented contig: no link leads on; by contig: hardly a base of its own
    std::vector<std::vector<char>> single;         // per base of a contig: it belongs to this one place
    void segmentCopies();
    void landmarks();

    // ---- the court
    void learnLengths();
    void learnRelatives(const std::vector<Candidate>& cand, const std::vector<Row>& pick);
    std::vector<Candidate> candidates() const;
    void fromReads(std::vector<Candidate>& out) const;
    void fromGraph(std::vector<Candidate>& out) const;
    Evidence judge(const Candidate& c) const;
    bool settle(std::vector<Row>& v, Row& best) const;
    void weighRoads(std::vector<Row>& v) const;
    double weightAt(const Molecule& f, const Place& z) const;
    double firm(const Molecule& f, const Place& z, int from, int to) const;
    Sight see(const Fixed& m, const std::string& H, const ShortWords& w, std::vector<int>* where = nullptr) const;
    std::vector<Fixed> witnesses(int x, int y, int deep, int tx, int ty) const;
    int lastStart(int x, int deep, int tx) const;
    std::vector<double> fits(const std::vector<Fixed>& M, const std::vector<std::string>& H, const std::vector<ShortWords>& w, int last) const;
    std::vector<int> bridges(int x, int y) const;
    int distance(int x, int y, const std::vector<int>& parts, int gap) const;
    double foreignBelow(int contig) const;
    void prove(Row& r) const;
    std::vector<std::pair<int, double>> places(const Fixed& m, const std::string& H, const ShortWords& w) const;
    std::vector<double> matching(const std::vector<Row>& v, const std::vector<double>& w, const std::vector<double>& freeW) const;
    double twinOdds(int ov) const {                // two unrelated ends of this genome that share ov bases or more
        double L = 0;
        for (int o = ov; o <= 400; ++o) L += o < 31 ? rate.twinShort : rate.twin;
        return L / (static_cast<double>(total) * static_cast<double>(total));
    }
};

Solver::Solver(const std::vector<std::string>& contigs, Graph graph, int nThreads)
    : n(static_cast<int>(contigs.size())), threads(std::max(1, nThreads)), C(contigs), G(std::move(graph)) {
    R.resize(n);
    for (int i = 0; i < n; ++i) {
        R[i] = turned(C[i]);
        total += static_cast<long>(C[i].size());
        depth.emplace_back(C[i].size() / 100 + 1, 0.f);
        over.emplace_back(C[i].size() / 1000 + 2, 0);
    }
    std::vector<std::string> plain;                // small letters are in no word here
    for (int i = 0; i < n; ++i)
        if (std::any_of(C[i].begin(), C[i].end(), [](char c) { return c >= 'a' && c <= 'z'; })) { plain = C; break; }
    for (std::string& s : plain) for (char& c : s) if (c >= 'a' && c <= 'z') c = 'N';
    index = WordPlaces(plain.empty() ? C : plain, kWord, threads);
    inserts.assign(kMaxInsert + 1, 0);
    atEnd.resize(2 * static_cast<size_t>(n));
    segmentCopies();
    for (int q = 0; q < 64; ++q) {
        const double e = std::min(0.75, std::max(1e-3, std::pow(10.0, -q / 10.0)));
        good[q] = static_cast<float>(std::log10(4 * (1 - e)));
        bad[q] = static_cast<float>(std::log10(4 * e / 3));
    }
}

void Solver::place(const std::string& s, int r, int step, std::vector<Place>& out) const {
    out.clear();
    const int L = static_cast<int>(s.size());
    words(s, kWord, step, [&](int p, uint64_t a, uint64_t b) {
        auto e = index.find(std::min(a, b));
        if (e.first == e.second || e.second - e.first > 12) return;
        for (; e.first != e.second; ++e.first) {
            const uint64_t at = *e.first;
            const int c = static_cast<int>(at >> 33), pos = static_cast<int>((at >> 1) & 0xFFFFFFFFu);
            const bool rev = ((at & 1) != 0) != (b < a);
            const int d = rev ? pos - (L - kWord - p) : pos - p;
            bool known = false;
            for (Place& z : out)
                if (z.contig == c && z.rev == rev && z.d == d) {
                    ++z.words;
                    z.lo = std::min(z.lo, pos);
                    z.hi = std::max(z.hi, pos);
                    known = true;
                    break;
                }
            if (!known) out.push_back({static_cast<int8_t>(r), rev, c, d, 1, pos, pos});
        }
    });
}

Seeds Solver::seed(const Pair& p) const {
    Seeds s;
    place(p.seq[0], 0, 7, s.a);
    place(p.seq[1], 1, 7, s.b);
    if (s.a.size() == 1 && s.b.size() == 1 && s.a[0].contig == s.b[0].contig && s.a[0].rev != s.b[0].rev) {
        const Place &l = s.a[0].rev ? s.b[0] : s.a[0], &r = s.a[0].rev ? s.a[0] : s.b[0];
        const int L = r.d + static_cast<int>(p.seq[r.r].size()) - l.d;
        if (L > 0 && L <= kMaxInsert) { s.plain = true; return s; }
    }
    place(p.seq[0], 0, 1, s.a);
    place(p.seq[1], 1, 1, s.b);
    return s;
}

// Pairs in the order of the files: sums of floats and the numbers of the molecules depend on it.
void Solver::add(const Pair& p, const Seeds& s) {
    ++rate.molecules;
    readBases += static_cast<long>(p.seq[0].size() + p.seq[1].size());
    const std::vector<Place>&a = s.a, &b = s.b;
    if (a.empty() && b.empty()) return;
    const int step = s.plain ? 7 : 1;
    if (s.plain) {
        const Place &l = a[0].rev ? b[0] : a[0], &r = a[0].rev ? a[0] : b[0];
        const int L = r.d + static_cast<int>(p.seq[r.r].size()) - l.d;
        ++inserts[L];
        ++rate.proper;
        if (L > 200) for (int g = std::max(0, (l.d + 100) / 1000 + 1); g * 1000 < l.d + L - 100 && g < static_cast<int>(over[l.contig].size()); ++g) ++over[l.contig][g];
        cover(a, p.seq[0], step);
        cover(b, p.seq[1], step);
        if (l.d > kMaxReach && len(2 * l.contig) - (l.d + L) > kMaxReach) {   // far from every contig end
            if ((rate.proper & 63) == 0) { sampleContrary(p, l); sampleContrary(p, r); }
            return;
        }
    } else {
        cover(a, p.seq[0], step);
        cover(b, p.seq[1], step);
        if (a.size() == 1 && b.size() == 1) {
            auto deep = [&](const Place& z) {
                return z.words >= 10 && z.d > kMaxReach && z.d + static_cast<int>(p.seq[z.r].size()) < len(2 * z.contig) - kMaxReach;
            };
            if (deep(a[0]) && deep(b[0])) strays.push_back({a[0].contig, a[0].d, b[0].contig, b[0].d});
        }
    }
    bool near = false;
    for (const std::vector<Place>* v : {&a, &b})
        for (const Place& z : *v) near |= z.d < kMaxReach || z.d + static_cast<int>(p.seq[z.r].size()) > len(2 * z.contig) - kMaxReach;
    if (!near) return;
    Molecule m;
    for (int r = 0; r < 2; ++r) { m.s[r] = p.seq[r]; m.q[r] = p.qual[r]; }
    m.at.reserve(a.size() + b.size());
    m.at.insert(m.at.end(), a.begin(), a.end());
    m.at.insert(m.at.end(), b.begin(), b.end());
    keep(m);
}

void Solver::keep(const Molecule& m) {
    const int id = static_cast<int>(kept.size());
    auto note = [&](int o) { std::vector<int>& v = atEnd[o]; if (v.empty() || v.back() != id) v.push_back(id); };
    for (const Place& z : m.at) {
        const int L = len(2 * z.contig), e = z.d + static_cast<int>(m.s[z.r].size());
        if (e > L - kMaxReach) note(2 * z.contig);
        if (z.d < kMaxReach) note(2 * z.contig + 1);
    }
    kept.add(m);
}

// Every read counts once; where its words lie in several places (repeat) it is shared between them.
void Solver::cover(const std::vector<Place>& v, const std::string& s, int step) {
    double sum = 0;
    for (const Place& z : v) sum += z.words;
    if (sum <= 0) return;
    const double share = std::min(1.0, (static_cast<double>(s.size()) - kWord + step) / step / sum);
    for (const Place& z : v) {
        const int a = z.lo, b = z.hi + kWord;
        for (int i = a / 100; i <= (b - 1) / 100; ++i)
            depth[z.contig][i] += static_cast<float>(share * (std::min(b, (i + 1) * 100) - std::max(a, i * 100)) / 100.0);
    }
}

// How often does the last stretch of an ordinary read disagree with its own place? The rate of honest molecules
// that look contrary.
void Solver::sampleContrary(const Pair& p, const Place& z) {
    const std::string &S = C[z.contig], &s = p.seq[z.r], &q = p.qual[z.r];
    const int L = static_cast<int>(s.size());
    if (L < 60) return;
    for (int side = 0; side < 2; ++side) {
        double t = 0;
        for (int k = 0; k < 30; ++k) {
            const int i = side ? L - 1 - k : k, pos = z.rev ? z.d + (L - 1 - i) : z.d + i;
            if (pos < 0 || pos >= static_cast<int>(S.size())) continue;
            t += weigh(z.rev ? complement(s[i]) : s[i], q[i], S[pos]);
        }
        ++contrarySeen;
        if (t <= -3) ++contraryBad;
    }
}

// ---- the graph ---------------------------------------------------------------------------------------------

// Which segments stand in more than one place? By their links and by the graph's own count of their words. Links
// speak for short segments; for long ones the depth is sure enough.
void Solver::segmentCopies() {
    const int m = static_cast<int>(G.seq.size()), k = G.overlap + 1;
    back.resize(m);
    for (int g = 0; g < m; ++g) back[g] = turned(G.seq[g]);
    double usual = 0, all = 0, sum = 0;
    std::vector<std::pair<double, size_t>> u;
    for (int g = 0; g < m; ++g)
        if (G.seq[g].size() > 1000) { u.push_back({G.depth[g], G.seq[g].size()}); all += static_cast<double>(G.seq[g].size()); }
    ::steady::sort(u.begin(), u.end());
    for (const auto& z : u) {
        sum += static_cast<double>(z.second);
        if (sum >= all / 2) { usual = z.first; break; }
    }
    segMany.assign(m, 0);
    for (int g = 0; g < m; ++g) {
        const size_t o = G.out[2 * g].size(), i = G.out[2 * g + 1].size();
        const int L = static_cast<int>(G.seq[g].size());
        segMany[g] = (L < 3000 && o >= 2 && i >= 2) || ((o >= 2 || i >= 2) && L < 2 * k) || (usual > 0 && G.depth[g] > kManyCopies * usual);
    }
}

// Where contigs start in the graph, which ends are dead, and which bases stand in one place only.
void Solver::landmarks() {
    const int k = G.overlap + 1, m = static_cast<int>(G.seq.size());
    begin.assign(2 * static_cast<size_t>(n), {-1, 0});
    startsAt.assign(2 * static_cast<size_t>(m), {});
    dead.assign(2 * static_cast<size_t>(n), 0);
    std::unordered_multimap<uint64_t, int> first;             // first word of a contig, its first k bases are compared below
    for (int o = 0; o < 2 * n; ++o)
        if (len(o) >= k) words(text(o).substr(0, kWord), kWord, 1, [&](int, uint64_t a, uint64_t) { first.insert({a, o}); });
    parallel(startsAt.size(), threads, [&](size_t g) {
        const std::string& S = segment(static_cast<int>(g));
        words(S, kWord, 1, [&](int p, uint64_t a, uint64_t) {
            auto range = first.equal_range(a);
            for (auto it = range.first; it != range.second; ++it)
                if (p + k <= static_cast<int>(S.size()) && S.compare(p, k, text(it->second), 0, k) == 0) startsAt[g].push_back({it->second, p});
        });
    });
    for (int g = 0; g < 2 * m; ++g) for (const auto& t : startsAt[g]) begin[t.first] = {g, t.second};
    for (int x = 0; x < 2 * n; ++x) {
        const auto b = begin[x ^ 1];
        dead[x] = b.first < 0 || G.out[b.first ^ 1].empty();
        if (dead[x]) ++rate.deadEnds;
    }
    // Repeated words: twice in the contigs, or in a segment that stands in several places.
    std::vector<char> many(index.size(), 0);
    double twins = 0;                                         // pairs of places of this genome that share a word
    index.eachWord([&](size_t i, size_t j) {
        const double c = static_cast<double>(j - i);
        if (c < 2) return;
        twins += c * (c - 1) / 2;
        std::fill(many.begin() + static_cast<long>(i), many.begin() + static_cast<long>(j), 1);
    });
    segTaken.assign(m, 0);
    segScrap.assign(m, 0);
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> repeated(m);   // where the words of a segment stand that is in several places
    parallel(static_cast<size_t>(m), threads, [&](size_t g) {
        std::map<std::tuple<int, bool, long>, int> line;      // words of the segment by the diagonal they lie on
        const int nw = static_cast<int>(G.seq[g].size()) - kWord + 1;
        words(G.seq[g], kWord, 1, [&](int p, uint64_t a, uint64_t b) {
            auto e = index.find(std::min(a, b));
            if (segMany[g] && e.first != e.second) repeated[g].push_back({static_cast<uint32_t>(e.first.index()), static_cast<uint32_t>(e.second.index())});
            if (e.second - e.first > 8) return;
            for (; e.first != e.second; ++e.first) {
                const bool rev = ((*e.first & 1) != 0) != (b < a);
                const long at = static_cast<long>((*e.first >> 1) & 0xFFFFFFFFu);
                ++line[{static_cast<int>(*e.first >> 33), rev, rev ? at + p : at - p}];
            }
        });
        int whole = 0, holder = 0;
        for (const auto& l : line) if (l.second > whole) { whole = l.second; holder = std::get<0>(l.first); }
        segTaken[g] = !segMany[g] && whole * 10 >= nw * 9 && whole >= nw - k;
        segScrap[g] = segTaken[g] && len(2 * holder) <= kMaxReach;   // its place is not known yet
    });
    for (const auto& r : repeated) for (const auto& t : r) std::fill(many.begin() + t.first, many.begin() + t.second, 1);
    std::vector<std::vector<char>> wordMany(n);
    for (int i = 0; i < n; ++i) wordMany[i].assign(C[i].size(), 0);
    constexpr size_t kBlock = 1 << 16;
    parallel((index.size() + kBlock - 1) / kBlock, threads, [&](size_t block) {   // every entry has a base of its own
        for (size_t q = block * kBlock; q < std::min(index.size(), (block + 1) * kBlock); ++q)
            if (many[q]) {
                const uint64_t at = *index.at(q);
                wordMany[at >> 33][(at >> 1) & 0xFFFFFFFFu] = 1;
            }
    });
    single.resize(n);
    repeatContig.assign(n, 0);
    parallel(static_cast<size_t>(n), threads, [&](size_t i) {
        const int L = len(2 * static_cast<int>(i));
        const std::vector<char>& w = wordMany[i];
        std::vector<char>& u = single[i];
        u.assign(L, 1);
        const bool all = copies[i] > kManyCopies;
        for (int p = 0; p < L; ++p)
            if (all || (p + kWord <= L && w[p]) || (p - kWord + 1 >= 0 && w[p - kWord + 1])) u[p] = 0;
        repeatContig[i] = std::count(u.begin(), u.end(), 1) < 40;
    });
    for (int i = 0; i < n; ++i)
        if (copies[i] > 1.5) {
            const double c = std::round(copies[i]);
            twins += static_cast<double>(C[i].size()) * c * (c - 1) / 2;
        }
    rate.twin = std::max(1.0, twins);
    std::vector<uint64_t> w;                                  // the same for words of 20
    const std::vector<size_t> part = inParts(sizes(), threads, w, [&](size_t i, auto emit) {
        words(C[i], 20, 1, [&](int, uint64_t a, uint64_t b) { emit(std::min(a, b)); });
    }, [](uint64_t x) { return mix(x) >> 56; }, std::less<>());
    std::vector<double> same(part.size() - 1, 0);             // whole numbers: their sum is the same in any order
    parallel(same.size(), threads, [&](size_t p) {
        for (size_t i = part[p]; i < part[p + 1];) {
            size_t j = i;
            while (j < part[p + 1] && w[j] == w[i]) ++j;
            const double c = static_cast<double>(j - i);
            same[p] += c * (c - 1) / 2;
            i = j;
        }
    });
    double D = 0;
    for (const double x : same) D += x;
    rate.twinShort = std::max(D, rate.twin);
}

// ---- candidates --------------------------------------------------------------------------------------------

// fn(i, what it finds) for i in [0, n) on all threads; the finds in the order of i.
template <class Fn>
void gather(size_t n, int threads, std::vector<Candidate>& out, Fn fn) {
    std::vector<std::vector<Candidate>> part(n);
    parallel(n, threads, [&](size_t i) { fn(static_cast<int>(i), part[i]); });
    for (std::vector<Candidate>& p : part) out.insert(out.end(), std::make_move_iterator(p.begin()), std::make_move_iterator(p.end()));
}

std::vector<Candidate> Solver::candidates() const {
    std::vector<Candidate> v;
    fromReads(v);
    fromGraph(v);
    ::steady::sort(v.begin(), v.end(), [](const Candidate& a, const Candidate& b) {
        return std::tie(a.x, a.y, a.gap, a.mid, a.road) < std::tie(b.x, b.y, b.gap, b.mid, b.road);
    });
    v.erase(std::unique(v.begin(), v.end(), [](const Candidate& a, const Candidate& b) {
        return a.x == b.x && a.y == b.y && a.gap == b.gap && a.mid == b.mid;
    }), v.end());
    return v;
}

// Single reads that leave one contig end and enter another (the second half may be as short as 12 bases, it is
// looked up among the contig starts only), and ends that share their last bases.
void Solver::fromReads(std::vector<Candidate>& out) const {
    constexpr int W = 12;
    const int span = std::min(400, rate.reach);
    // The words of the contig starts: word w stands at the places (contig, position) headAt(at[w]) .. headAt(at[w + 1]).
    // TESSERACT_LEAN (many genomes): four bytes for a place, and the hits of a word are looked at as bits first (head_letters.h).
    std::vector<uint32_t> at((size_t{1} << (2 * W)) + 2, 0);
    for (int o = 0; o < 2 * n; ++o) words(text(o).substr(0, span), W, 1, [&](int, uint64_t a, uint64_t) { ++at[a + 2]; });
    for (size_t w = 2; w < at.size(); ++w) at[w] += at[w - 1];
    constexpr int kPlace = 9;                                 // bits of a position, below 512
    const bool lean = memplan::lean(), tight = lean && n < (1 << (31 - kPlace));
    std::vector<std::pair<int, int>> wide(tight ? 0 : at.back());
    std::vector<uint32_t> narrow(tight ? at.back() : 0);
    for (int o = 0; o < 2 * n; ++o)
        words(text(o).substr(0, span), W, 1, [&](int p, uint64_t a, uint64_t) {
            const uint32_t h = at[a + 1]++;
            if (tight) narrow[h] = static_cast<uint32_t>(o) << kPlace | static_cast<uint32_t>(p); else wide[h] = {o, p};
        });
    auto headAt = [&](uint32_t h) { return tight ? std::pair<int, int>(narrow[h] >> kPlace, narrow[h] & ((1u << kPlace) - 1)) : wide[h]; };
    const size_t stored = static_cast<size_t>(span) + 160;    // of every contig start; a read reaches further only when it is longer
    HeadLetters letters;
    if (lean) letters = HeadLetters(2 * static_cast<size_t>(n), stored, [&](size_t y) { return text(static_cast<int>(y)).substr(0, stored); },
                                    [&](size_t count, auto fn) { parallel(count, threads, fn); });
    // A hit counts from kSide + 1 on. No letter brings more than good[63], and one that is read with quality kSure or more and differs brings no
    // more than bad[kSure]: with more than most[m] of those among m letters the bar is out of reach.
    constexpr int kSure = 15;
    std::vector<int> most(lean ? 1024 : 0);
    for (size_t m = 0; m < most.size(); ++m)
        most[m] = static_cast<int>(std::floor((static_cast<double>(m) * good[63] - (kSide + 1 - 1e-6)) / (static_cast<double>(good[63]) - bad[kSure])));
    struct Hit { int y, at; };                                // `at`: where text y begins in the read, or how many letters two ends share
    constexpr size_t kHits = 64;                              // looked at together: their letters come from memory at the same time
    using Seeds12 = std::vector<std::pair<int, uint32_t>>;    // where a word stands, and the word
    // fn(where the word stands, text, where it stands there) for every hit. What the next words need is asked from memory ahead.
    auto eachHit = [&](const Seeds12& seeds, auto&& fn) {
        for (size_t i = 0; i < seeds.size(); ++i) {
            if (i + 16 < seeds.size()) __builtin_prefetch(&at[seeds[i + 16].second]);
            if (i + 6 < seeds.size() && tight) __builtin_prefetch(narrow.data() + at[seeds[i + 6].second]);
            for (uint32_t h = at[seeds[i].second]; h < at[seeds[i].second + 1]; ++h) { const auto [y, place] = headAt(h); fn(seeds[i].first, y, place); }
        }
    };
    auto look = [&](const Molecule& f, std::vector<Candidate>& found) {
        auto vote = [&](int x, int y, int gap, const std::string& mid) {
            if (gap < -span || gap > 400) return;
            const bool other = std::make_pair(y ^ 1, x ^ 1) < std::make_pair(x, y);   // every join is seen from both strands
            if (other) { std::swap(x, y); x ^= 1; y ^= 1; }
            found.push_back({x, y, gap, other ? turned(mid) : mid, Road::Read});
        };
        int asked = -1;                                       // whose bits these are: 2 * read + strand
        std::vector<uint64_t> bits;
        Seeds12 seeds;                                        // the words behind the contig end
        for (int r = 0; r < 2; ++r) {
            std::set<std::tuple<int, int, int>> mine;
            for (int flip = 0; flip < 2; ++flip) {
                const std::string s = flip ? turned(f.s[r]) : f.s[r];
                const std::string& q = f.q[r];
                const int L = static_cast<int>(s.size());
                struct On { int o, d; };
                std::vector<On> on;
                for (const Place& z : f.at)
                    if (z.r == r) {
                        bool rev;
                        int d;
                        const int o = 2 * z.contig + (z.rev != (flip == 1) ? 1 : 0);
                        turn(z, f, o, rev, d);
                        on.push_back({o, d});
                    }
                for (const On& a : on) {
                    const int endAt = len(a.o) - a.d;         // where contig a ends, in the read
                    if (endAt < 15 || endAt > L + span) continue;
                    for (const On& b : on) {
                        const int startAt = -b.d;
                        if (startAt > L - 15 || (a.o == b.o && a.d == b.d)) continue;
                        const int gap = startAt - endAt;
                        if (startAt < 8 - span) continue;
                        if (a.o == b.o && gap < 0 && -gap > len(a.o) / 2) continue;
                        std::string mid;
                        if (gap > 0) {
                            if (endAt < 0 || startAt > L) continue;
                            mid = s.substr(endAt, gap);
                        }
                        if (mine.insert({a.o, b.o, gap}).second) vote(a.o, b.o, gap, mid);
                    }
                    if (L - endAt < W) continue;
                    const int from = std::max(0, endAt - 60);
                    auto weighed = [&](int y, int startAt) {
                        const int gap = startAt - endAt;
                        if (mine.count({a.o, y, gap})) return;
                        double t = 0;
                        const std::string& Y = text(y);
                        for (int i = std::max(startAt, endAt); i < L && i - startAt < static_cast<int>(Y.size()); ++i)
                            t += weigh(s[i], q[flip ? L - 1 - i : i], Y[i - startAt]);
                        if (t < kSide + 1) return;
                        mine.insert({a.o, y, gap});
                        vote(a.o, y, gap, gap > 0 ? s.substr(endAt, gap) : std::string());
                    };
                    seeds.clear();
                    words(s.substr(from), W, 1, [&](int p, uint64_t w, uint64_t) { seeds.push_back({p + from, static_cast<uint32_t>(w)}); });
                    if (!lean || L >= static_cast<int>(most.size())) {
                        eachHit(seeds, [&](int rp, int y, int place) { if (const int startAt = rp - place; startAt <= L - W && startAt >= 8 - span) weighed(y, startAt); });
                        continue;
                    }
                    if (asked != 2 * r + flip) {
                        asked = 2 * r + flip;
                        bits.assign(LetterBits::size(s.size()), 0);
                        LetterBits::fill(s, s.size(), bits.data(), [&](size_t i) { return q[flip ? s.size() - 1 - i : i] - 33 >= kSure; });
                    }
                    std::array<Hit, kHits> hits;
                    size_t k = 0;
                    auto sift = [&] {
                        for (size_t i = 0; i < k; ++i) {
                            const int first = std::max(hits[i].at, endAt), m = L - first;
                            if (!letters.moreThan(most[static_cast<size_t>(m)], bits, first, static_cast<size_t>(hits[i].y), first - hits[i].at, m)) weighed(hits[i].y, hits[i].at);
                        }
                        k = 0;
                    };
                    eachHit(seeds, [&](int rp, int y, int place) {
                        const int startAt = rp - place;
                        if (startAt > L - W || startAt < 8 - span) return;
                        letters.ahead(static_cast<size_t>(y), std::max(0, endAt - startAt));
                        hits[k++] = {y, startAt};
                        if (k == kHits) sift();
                    });
                    sift();
                }
            }
        }
    };
    // Of several molecules that propose the same the first one gives the text.
    std::vector<std::set<std::tuple<int, int, int>>> have(lean ? static_cast<size_t>(threads) : 1);   // each pair of ends in one of them
    constexpr size_t kPart = 256, kWave = 1 << 18;
    for (size_t first = 0; first < kept.size(); first += kWave) {
        const size_t end = std::min(kept.size(), first + kWave);
        std::vector<Candidate> found;
        gather((end - first + kPart - 1) / kPart, threads, found, [&](int part, std::vector<Candidate>& v) {
            Molecule f;
            for (size_t i = first + static_cast<size_t>(part) * kPart; i < std::min(end, first + static_cast<size_t>(part + 1) * kPart); ++i) { kept.get(i, f); look(f, v); }
        });
        std::vector<char> fresh(found.size(), 0);
        parallel(have.size(), threads, [&](size_t p) {
            for (size_t i = 0; i < found.size(); ++i) {
                const Candidate& c = found[i];
                if (have.size() == 1 || mix(static_cast<uint64_t>(c.x) << 32 | static_cast<uint32_t>(c.y)) % have.size() == p) fresh[i] = have[p].insert({c.x, c.y, c.gap}).second;
            }
        });
        for (size_t i = 0; i < found.size(); ++i) if (fresh[i]) out.push_back(std::move(found[i]));
    }
    gather(2 * static_cast<size_t>(n), threads, out, [&](int x, std::vector<Candidate>& v) {
        const std::string& X = text(x);
        const int lx = len(x), t0 = std::max(0, lx - span);
        const std::string tail = X.substr(t0);
        std::set<std::pair<int, int>> done;
        auto compared = [&](int y, int ov) {
            if (y == x || y == (x ^ 1) || ov < 16 || ov > span || ov >= len(y) || ov >= lx ||
                std::make_pair(y ^ 1, x ^ 1) < std::make_pair(x, y) || !done.insert({y, ov}).second) return;
            const std::string& Y = text(y);
            int differ = 0;
            for (int i = 0; i < ov; ++i) differ += X[lx - ov + i] != Y[i];
            if (differ * 12 <= ov) v.push_back({x, y, -ov, "", Road::Overlap});
        };
        std::vector<uint64_t> bits(lean ? LetterBits::size(tail.size()) : 0, 0);
        if (lean) LetterBits::fill(tail, tail.size(), bits.data(), [](size_t) { return true; });
        std::array<Hit, kHits> hits;
        size_t k = 0;
        auto sift = [&] {
            for (size_t i = 0; i < k; ++i)
                if (const int ov = hits[i].at; !letters.moreThan(ov / 12, bits, lx - t0 - ov, static_cast<size_t>(hits[i].y), 0, ov)) compared(hits[i].y, ov);
            k = 0;
        };
        Seeds12 seeds;
        words(tail, W, 1, [&](int p, uint64_t w, uint64_t) { seeds.push_back({p, static_cast<uint32_t>(w)}); });
        eachHit(seeds, [&](int p, int y, int place) {
            const int ov = lx - (t0 + p - place);
            if (!lean) { compared(y, ov); return; }
            if (ov < 16 || ov > lx - t0) return;
            letters.ahead(static_cast<size_t>(y), 0);
            hits[k++] = {y, ov};
            if (k == kHits) sift();
        });
        sift();
    });
}

// Every road through the graph from the end of one contig to the start of another.
void Solver::fromGraph(std::vector<Candidate>& out) const {
    if (G.seq.empty()) return;
    const int ov = G.overlap, k = ov + 1;
    const size_t enough = static_cast<size_t>(rate.reach) + 1;      // no longer gap is a candidate
    gather(2 * static_cast<size_t>(n), threads, out, [&](int x, std::vector<Candidate>& v) {
        if (repeatContig[x >> 1]) return;
        const auto b = begin[x ^ 1];
        if (b.first < 0) return;
        const int g0 = b.first ^ 1, e0 = static_cast<int>(segment(g0).size()) - b.second;   // x ends at e0 of g0
        struct Step { int g; std::string walk; int at; bool scrap; };   // walk: bases after the end of x; at: start of g, from there
        std::vector<Step> todo{{g0, segment(g0).substr(e0, enough), -e0, false}};
        int steps = 0;
        while (!todo.empty() && steps++ < 4000) {
            const Step u = std::move(todo.back());
            todo.pop_back();
            for (const auto& s : startsAt[u.g]) {
                const int y = s.first, gap = u.at + s.second;
                if (repeatContig[y >> 1]) continue;
                if (u.g == g0 && (gap < 1 - k - 200 || gap <= -len(x))) continue;
                if (gap > rate.reach || std::make_pair(y ^ 1, x ^ 1) < std::make_pair(x, y)) continue;
                if (gap < 0 && -gap >= std::min(len(x), len(y))) continue;
                if (gap > static_cast<int>(u.walk.size())) continue;
                v.push_back({x, y, gap, gap > 0 ? u.walk.substr(0, gap) : std::string(), u.scrap ? Road::Scrap : Road::Graph});
            }
            const bool first = u.at == -e0;
            // A single-copy piece that already has its place cannot be walked through again.
            if (!first && segTaken[u.g >> 1] && !segScrap[u.g >> 1]) continue;
            if (static_cast<int>(u.walk.size()) > rate.reach) continue;
            const int at = u.at + static_cast<int>(segment(u.g).size()) - ov;
            for (int w : G.out[u.g])
                todo.push_back({w, u.walk + segment(w).substr(std::min<size_t>(ov, segment(w).size()), enough - u.walk.size()), at, u.scrap || (!first && segScrap[u.g >> 1])});
        }
    });
}

// ---- one candidate: what do the molecules of both ends say? ------------------------------------------------

Evidence Solver::judge(const Candidate& c) const {
    Evidence v;
    const std::string &X = text(c.x), &Y = text(c.y);
    const int lx = len(c.x), ly = len(c.y), ov = std::max(0, -c.gap);
    int tx = std::min(rate.reach, lx), ty = std::min(rate.reach, ly);
    if (ov >= lx || ov >= ly) return v;
    if (ov >= tx) tx = std::min(lx, ov + 100);
    if (ov >= ty) ty = std::min(ly, ov + 100);
    std::string H = X.substr(lx - tx);
    if (c.gap > 0) H += c.mid;
    H += Y.substr(ov, ty - ov);
    const int hl = static_cast<int>(H.size()), xEnd = tx, yStart = tx + c.gap;
    v.xU = std::min(xEnd, yStart);
    v.yU = std::max(xEnd, yStart);
    v.plain = H;
    std::vector<char> own(hl, 0);                             // bases that stand in one place of the genome
    {
        const std::vector<char>&ux = single[c.x >> 1], &uy = single[c.y >> 1];
        for (int i = 0; i < v.xU; ++i) { const int p = lx - tx + i; own[i] = ux[(c.x & 1) ? lx - 1 - p : p]; }
        for (int i = v.yU; i < hl; ++i) { const int p = i - yStart; own[i] = uy[(c.y & 1) ? ly - 1 - p : p]; }
    }
    int lastX = v.xU - 1, firstY = v.yU;
    while (lastX >= 0 && !own[lastX]) --lastX;
    while (firstY < hl && !own[firstY]) ++firstY;
    if (lastX < 0 || firstY >= hl) return v;
    struct Column { int pos; char a, b; double w; };          // where the two ends disagree
    std::vector<Column> cols;
    for (int i = 0; i < ov; ++i) {
        const char a = X[lx - ov + i], b = Y[i];
        if (a != b) cols.push_back({yStart + i, a, b, 0});
        v.differ += a != b && code(a) >= 0 && code(b) >= 0;
    }
    std::vector<std::array<double, 4>> between(std::max(0, c.gap), {{0, 0, 0, 0}});

    const std::vector<int>&A = atEnd[c.x], &B = atEnd[c.y ^ 1];
    std::vector<int> ids;
    std::set_union(A.begin(), A.end(), B.begin(), B.end(), std::back_inserter(ids));
    struct Put { bool rev; int h; double x, r, y, tot; };     // weight on bases of X, on repeated ones and between, on bases of Y
    auto measure = [&](const Molecule& f, int r, bool rev, int h) {
        Put p{rev, h, 0, 0, 0, 0};
        const std::string &s = f.s[r], &q = f.q[r];
        const int L = static_cast<int>(s.size()), i1 = std::min(L, hl - h);
        for (int i = std::max(0, -h); i < i1; ++i) {
            const int k = rev ? L - 1 - i : i, at = h + i;
            const double w = weigh(rev ? complement(s[k]) : s[k], q[k], H[at]);
            if (at < v.xU) (own[at] ? p.x : p.r) += w;
            else if (at < v.yU) p.r += w;
            else (own[at] ? p.y : p.r) += w;
        }
        p.tot = p.x + p.r + p.y;
        return p;
    };
    // First round: the bases the two ends disagree on, and those between them, are settled. Second: the molecules are counted.
    Molecule f;
    for (int round = (cols.empty() && c.gap <= 0) ? 1 : 0; round < 2; ++round) {
        std::set<std::pair<int, int>> seen;
        for (const int id : ids) {
            kept.get(static_cast<size_t>(id), f);
            Put best[2] = {};
            bool have[2] = {false, false};
            std::vector<Put> all[2];
            for (int r = 0; r < 2; ++r) {
                std::set<std::pair<bool, int>> tried;
                for (const Place& z : f.at) {
                    if (z.r != r) continue;
                    for (int side = 0; side < 2; ++side) {
                        const int o = side ? c.y : c.x;
                        if ((o >> 1) != z.contig) continue;
                        bool rev;
                        int d;
                        turn(z, f, o, rev, d);
                        const int h = side ? d + yStart : d - (lx - tx);
                        if (h + static_cast<int>(f.s[r].size()) <= 0 || h >= hl) continue;
                        if (!tried.insert({rev, h}).second) continue;
                        const Put p = measure(f, r, rev, h);
                        all[r].push_back(p);
                        if (!have[r] || p.tot > best[r].tot) { best[r] = p; have[r] = true; }
                    }
                }
            }
            if (have[0] && have[1] && all[0].size() * all[1].size() > 1) {   // both mates together: bases and distance
                double top = -1e300;
                const int l0 = static_cast<int>(f.s[0].size()), l1 = static_cast<int>(f.s[1].size());
                for (const Put& p0 : all[0])
                    for (const Put& p1 : all[1]) {
                        double u = p0.tot + p1.tot - 6;
                        if (p0.rev != p1.rev) {
                            const int L = p0.rev ? p0.h + l0 - p1.h : p1.h + l1 - p0.h;
                            if (L > 0 && L < static_cast<int>(pdf.size()))
                                u += 6 + std::max(-6.0, std::log10(std::max(1e-9, pdf[L]) * rate.medianInsert));
                        }
                        if (u > top) { top = u; best[0] = p0; best[1] = p1; }
                    }
            }
            if (!have[0] && !have[1]) continue;
            double alone[2] = {0, 0}, elsewhere[2] = {0, 0};  // each mate explained by one contig; by a third one
            for (const Place& z : f.at) {
                const double t = weightAt(f, z);
                alone[z.r] = std::max(alone[z.r], t);
                if (z.contig != (c.x >> 1) && z.contig != (c.y >> 1)) elsewhere[z.r] = std::max(elsewhere[z.r], t);
            }
            if (round == 0) {
                for (int r = 0; r < 2; ++r) {
                    if (!have[r] || best[r].tot <= 6 || best[r].tot <= elsewhere[r]) continue;
                    const std::string &s = f.s[r], &q = f.q[r];
                    const int L = static_cast<int>(s.size());
                    char ch = 0, qu = 0;
                    auto base = [&](int at) {
                        const int i = at - best[r].h;
                        if (i < 0 || i >= L) return false;
                        const int k = best[r].rev ? L - 1 - i : i;
                        ch = best[r].rev ? complement(s[k]) : s[k];
                        qu = q[k];
                        return true;
                    };
                    for (Column& k : cols) if (base(k.pos)) k.w += weigh(ch, qu, k.a) - weigh(ch, qu, k.b);
                    for (int g = 0; g < c.gap; ++g)
                        if (base(xEnd + g)) for (int u = 0; u < 4; ++u) between[g][u] += weigh(ch, qu, "ACGT"[u]);
                }
                continue;
            }
            double fit = 0;
            bool rd = false, pr = false, con = false, left = false, right = false;
            int lo = 1 << 30, hi = -(1 << 30);
            for (int r = 0; r < 2; ++r) {
                if (!have[r]) continue;
                const Put& p = best[r];
                fit += std::max(p.tot, elsewhere[r]);
                lo = std::min(lo, p.h);
                hi = std::max(hi, p.h + static_cast<int>(f.s[r].size()));
                if (p.x >= kSide && p.y >= kSide && p.r > -2 && p.tot - alone[r] >= kSide) rd = true;
            }
            // A read that leaves an end: what does it show beyond it?
            for (int r = 0; r < 2 && !rd; ++r) {
                if (!have[r] || best[r].tot <= elsewhere[r] - 3) continue;
                const Put& p = best[r];
                const std::string &s = f.s[r], &q = f.q[r];
                const int L = static_cast<int>(s.size());
                auto part = [&](int a, int b, int& m) {
                    double t = 0;
                    m = 0;
                    for (int at = std::max(a, p.h); at < std::min(b, p.h + L); ++at) {
                        const int i = at - p.h, k = p.rev ? L - 1 - i : i;
                        t += weigh(p.rev ? complement(s[k]) : s[k], q[k], H[at]);
                        ++m;
                    }
                    return t;
                };
                int m = 0, beyondX = 0, beyondY = 0;
                const double outX = part(xEnd, hl, beyondX), outY = part(0, yStart, beyondY);
                if (ov > 0 && p.x >= kSide && part(v.xU, v.yU, m) >= kSide) left = true;
                if (ov > 0 && p.y >= kSide && part(v.xU, v.yU, m) >= kSide) right = true;
                // Too short to count as a crossing, still worth its bases.
                if (p.x >= kAnchor && beyondX >= 1 && beyondX < 10) v.peekX = std::max(v.peekX, std::min(kSide, outX));
                if (p.y >= kAnchor && beyondY >= 1 && beyondY < 10) v.peekY = std::max(v.peekY, std::min(kSide, outY));
                if (p.x >= kAnchor && beyondX >= 10 && outX <= -3) con = true;
                if (p.y >= kAnchor && beyondY >= 10 && outY <= -3) con = true;
            }
            if (have[0] && have[1] && best[0].rev != best[1].rev) {
                const int rl = best[0].rev ? 1 : 0, rt = 1 - rl;
                const Put &l = best[rl], &t = best[rt];
                const int L = t.h + static_cast<int>(f.s[rt].size()) - l.h;
                const double pf = L > 0 && L < static_cast<int>(pdf.size()) ? pdf[L] : 1e-9;
                fit += std::max(-6.0, std::log10(std::max(1e-9, pf) * rate.medianInsert));
                if (!rd && L > 0 && L <= rate.reach && l.x >= kAnchor && t.y >= kAnchor &&
                    l.tot - elsewhere[rl] >= kSide && t.tot - elsewhere[rt] >= kSide) pr = true;
            }
            v.fit += fit;
            for (int r = 0; rd && r < 2; ++r) {               // does one read spell the junction without a fault?
                if (!have[r] || best[r].x < kSide || best[r].y < kSide) continue;
                const Put& p = best[r];
                const std::string& s = f.s[r];
                const int L = static_cast<int>(s.size());
                int faults = 0;
                for (int at = std::max(p.h, v.xU - 30); at < std::min(p.h + L, v.yU + 30); ++at) {
                    const int i = at - p.h, k = p.rev ? L - 1 - i : i;
                    faults += at >= 0 && at < hl && (p.rev ? complement(s[k]) : s[k]) != H[at];
                }
                if (faults == 0) { ++v.spelled; break; }
            }
            if (rd || pr) { if (seen.insert({lo / 3, hi / 3}).second) ++(rd ? v.reads : v.pairs); }   // copies of a molecule count once
            else {
                v.contrary += con;
                v.leftOnly += left;
                v.rightOnly += right;
            }
        }
        if (round == 0) {
            for (const Column& k : cols) {
                const bool unsure = std::fabs(k.w) < 2;
                const char better = k.w >= 0 ? k.a : k.b, other = k.w >= 0 ? k.b : k.a;
                v.unsure += unsure;
                H[k.pos] = unsure ? 'N' : better;
                v.plain[k.pos] = better == 'N' ? other : better;
            }
            for (int g = 0; g < c.gap; ++g) {
                const std::array<double, 4>& m = between[g];
                int b = 0;
                for (int u = 1; u < 4; ++u) if (m[u] > m[b]) b = u;
                double second = -1e9;
                for (int u = 0; u < 4; ++u) if (u != b) second = std::max(second, m[u]);
                if (m[b] - second >= 2) H[xEnd + g] = v.plain[xEnd + g] = "ACGT"[b];
                else {
                    ++v.unsure;
                    if (c.road != Road::Graph) {
                        if (v.plain[xEnd + g] == 'N' && *std::min_element(m.begin(), m.end()) == m[b]) v.unknown.push_back(static_cast<size_t>(xEnd + g));      // no read shows any
                        if (m[b] > second || v.plain[xEnd + g] == 'N') v.plain[xEnd + g] = "ACGT"[b];
                        H[xEnd + g] = 'N';
                    }
                }
            }
        }
    }
    double e = 0;
    const int need = firstY - lastX - 1 + 16;                 // a molecule must reach own bases on both sides
    for (int L = need; L < static_cast<int>(pdf.size()); ++L) e += pdf[L] * static_cast<double>(L - need);
    v.expect = e * rate.density;
    v.expectReads = std::min(v.expect, rate.density * 2 * std::max(0.0, rate.readLength - need));
    // Do the two ends themselves say every word of the junction? (A wrong base at the very tip of one of them is
    // outvoted by the other.)
    if (ov > 0) {
        std::set<std::string> have;
        for (int i = lx - tx; i + kWord <= lx; ++i) have.insert(X.substr(i, kWord));
        for (int i = 0; i + kWord <= ty; ++i) have.insert(Y.substr(i, kWord));
        v.agree = true;
        for (int i = std::max(0, v.xU - 30); i < v.yU && i + kWord <= hl && v.agree; ++i) v.agree = have.count(H.substr(i, kWord)) > 0;
    }
    v.H = std::move(H);
    return v;
}


// ---- several roads between the same two ends ---------------------------------------------------------------
// Which text do the molecules show? Every molecule with one mate fixed in a single-copy flank is asked how
// probable its bases and its other mate are under each version, at the distances this library makes. No coverage.

// Weight of a read's bases in one of its places.
double Solver::weightAt(const Molecule& f, const Place& z) const {
    const std::string &s = f.s[z.r], &q = f.q[z.r], &S = C[z.contig];
    const int L = static_cast<int>(s.size()), i1 = std::min(L, static_cast<int>(S.size()) - z.d);
    double t = 0;
    for (int i = std::max(0, -z.d); i < i1; ++i) {
        const int k = z.rev ? L - 1 - i : i;
        t += weigh(z.rev ? complement(s[k]) : s[k], q[k], S[z.d + i]);
    }
    return t;
}

// Weight of a read's bases on single-copy bases of its contig inside [from, to).
double Solver::firm(const Molecule& f, const Place& z, int from, int to) const {
    const std::string &S = C[z.contig], &s = f.s[z.r], &q = f.q[z.r];
    const std::vector<char>& u = single[z.contig];
    const int L = static_cast<int>(s.size()), a = std::max(std::max(0, from), z.d);
    const int b = std::min(std::min(static_cast<int>(S.size()), to), z.d + L);
    double t = 0;
    for (int at = a; at < b; ++at)
        if (u[at]) {
            const int i = at - z.d, k = z.rev ? L - 1 - i : i;
            t += weigh(z.rev ? complement(s[k]) : s[k], q[k], S[at]);
        }
    return t;
}

Sight Solver::see(const Fixed& m, const std::string& H, const ShortWords& w, std::vector<int>* where) const {
    Sight o;
    const std::string &s = m.s, &q = m.q;
    const int hl = static_cast<int>(H.size()), ls = static_cast<int>(s.size()), lm = static_cast<int>(m.mt.size());
    const int x = m.left ? m.d : hl - m.d;
    double t = 0;
    for (int i = 0; i < ls; ++i) {
        const int k = m.rev ? ls - 1 - i : i, at = x + i;
        if (at >= 0 && at < hl) t += weigh(m.rev ? complement(s[k]) : s[k], q[k], H[at]);
    }
    o.own = t;
    std::set<int> tried;
    for (int p = 0; p + kShort <= lm;) {
        words(m.mt.substr(p, kShort), kShort, 1, [&](int, uint64_t a, uint64_t) {
            auto range = w.equal_range(static_cast<uint32_t>(a));
            for (auto it = range.first; it != range.second; ++it) tried.insert(it->second - p);
        });
        p += (p + 2 * kShort > lm && p + kShort < lm) ? std::max(1, lm - kShort - p) : kShort;   // the last word ends with the mate
    }
    for (const int y : tried) {
        const int insert = m.left ? y + lm - x : x + ls - y;
        if (insert < std::min(ls, lm) / 2 || insert >= kMaxInsert) continue;
        double u = 0;
        int bases = 0;
        for (int i = std::max(0, -y); i < lm && y + i < hl; ++i) { u += weigh(m.mt[i], m.mq[i], H[y + i]); ++bases; }
        if (bases < 20) continue;
        // 0.002: share of the molecules beyond reach, by its definition
        const double chance = insert < static_cast<int>(pdf.size()) ? pdf[insert] : 0.0;
        o.at.push_back({{u, 0.998 * chance + 0.002 / kMaxInsert}});
        if (where) where->push_back(y);
    }
    return o;
}

// The molecules with one mate fixed in a single-copy flank, facing the join. Copies of a molecule count once.
// A molecule with a mate in each flank is always asked from the left. So the left ones are all there are, wherever
// their mates went; the right ones are those whose mate did not reach the left flank, and fits() weighs them as such.
// (Asked from either side as it came, each side lacked some of the molecules that lie across, and the longer of two
// texts seemed to fit better.)
std::vector<Fixed> Solver::witnesses(int x, int y, int deep, int tx, int ty) const {
    const int lx = len(x);
    const std::vector<int>&A = atEnd[x], &B = atEnd[y ^ 1];
    std::vector<int> ids;
    std::set_union(A.begin(), A.end(), B.begin(), B.end(), std::back_inserter(ids));
    std::vector<Fixed> M;
    std::set<std::pair<int, std::string>> seen;
    Molecule f;
    for (const int id : ids) {
        kept.get(static_cast<size_t>(id), f);
        std::vector<double> whole;                            // what the mate weighs in each of its places
        for (const Place& z : f.at) whole.push_back(weightAt(f, z));
        bool done = false;
        for (int side = 0; side < 2 && !done; ++side)
            for (size_t p = 0; p < f.at.size() && !done; ++p) {
                const Place& z = f.at[p];
                const int r = z.r, ls = static_cast<int>(f.s[r].size()), o = side ? y : x;
                if ((o >> 1) != z.contig) continue;
                bool rev;
                int d;
                turn(z, f, o, rev, d);
                if (rev != (side == 1) || (side ? d + ls > ty : d < lx - tx)) continue;
                const int L = len(o), a = side ? deep : 0, b = side ? L : L - deep;
                // Enough bases that stand in one place only, whatever else the read touches.
                if (firm(f, z, (o & 1) ? L - b : a, (o & 1) ? L - a : b) < kAnchor) continue;
                // A copy of a repeat may hold enough bases of its own and still not be the place of this mate.
                bool here = true;
                for (size_t q = 0; q < f.at.size() && here; ++q) here = q == p || f.at[q].r != r || whole[q] <= whole[p] - kSide;
                if (!here) continue;
                Fixed m{f.s[r], f.q[r], rev ? f.s[1 - r] : turned(f.s[1 - r]), f.q[1 - r], rev, side == 0, side ? ty - d : d - (lx - tx)};
                if (!rev) std::reverse(m.mq.begin(), m.mq.end());
                const std::string tip = side ? m.mt.substr(0, 16) : m.mt.substr(m.mt.size() - std::min<size_t>(16, m.mt.size()));
                if (seen.insert({m.d * 2 + side, tip}).second) M.push_back(std::move(m));
                done = true;
            }
    }
    return M;
}

// The last start of a read that would be fixed in the left flank: enough bases of its own from there on.
int Solver::lastStart(int x, int deep, int tx) const {
    const int lx = len(x);
    const std::vector<char>& u = single[x >> 1];
    double t = 0;
    for (int i = lx - deep - 1; i >= lx - tx; --i)
        if (u[(x & 1) ? lx - 1 - i : i] && (t += good[40]) >= kAnchor) return i - (lx - tx);
    return -1;
}

// log10 of how well the molecules explain each version.
std::vector<double> Solver::fits(const std::vector<Fixed>& M, const std::vector<std::string>& H, const std::vector<ShortWords>& w, int last) const {
    std::vector<double> sum(H.size(), 0);
    // Chance that two ends of unrelated places meet here.
    const double foreign = static_cast<double>(strays.size() + 1) / static_cast<double>(std::max(1L, rate.molecules)) /
                           (2.0 * static_cast<double>(std::max(1L, total)));
    std::vector<Sight> now(H.size());
    for (const Fixed& m : M) {
        double top = 9;                                       // a mate that fits nowhere says nothing
        for (size_t i = 0; i < H.size(); ++i) {
            now[i] = see(m, H[i], w[i]);
            for (const auto& z : now[i].at) top = std::max(top, z[0]);
        }
        for (size_t i = 0; i < H.size(); ++i) {
            double p = foreign;
            for (const auto& z : now[i].at) p += z[1] * std::pow(10.0, z[0] - top);
            if (!m.left && last >= 0) {                       // given that its mate was not found in the left flank
                const int reach = static_cast<int>(H[i].size()) - m.d + static_cast<int>(m.s.size()) - last;
                p /= 1 - 0.998 * (reach <= 0 ? 1.0 : reach < static_cast<int>(beyond.size()) ? beyond[reach] : 0.0);
            }
            sum[i] += now[i].own + std::log10(p);
        }
    }
    return sum;
}

// Where the free mate can stand in H: position and weight, bases and distance together.
std::vector<std::pair<int, double>> Solver::places(const Fixed& m, const std::string& H, const ShortWords& w) const {
    std::vector<std::pair<int, double>> v;
    std::vector<int> at;
    const Sight o = see(m, H, w, &at);
    double top = -1e9;
    for (const auto& z : o.at) top = std::max(top, z[0]);
    for (size_t i = 0; i < o.at.size(); ++i) v.push_back({at[i], o.at[i][1] * std::pow(10.0, o.at[i][0] - top)});
    return v;
}

// Orders the rows of one pair of ends by what the molecules say; the first one's lengthOdds are against the second.
void Solver::weighRoads(std::vector<Row>& v) const {
    const int x = v[0].c.x, y = v[0].c.y, T = rate.reach + 200;
    const std::string &X = text(x), &Y = text(y);
    const int lx = len(x), ly = len(y), tx = std::min(T, lx), ty = std::min(T, ly);
    std::vector<std::string> H;
    std::vector<ShortWords> w;
    std::vector<Row> rows;
    int deep = 0;
    for (const Row& r : v) {
        const int ov = std::max(0, -r.c.gap);
        if (ov >= tx || ov >= ty) { v[0].lengthOdds = 0; return; }
        std::string h = X.substr(lx - tx, tx - ov) + r.e.H.substr(r.e.xU, std::abs(r.c.gap)) + Y.substr(ov, ty - ov);
        size_t i = 0;
        while (i < H.size() && H[i] != h) ++i;
        if (i < H.size()) {                                   // the same text found in two ways is one version
            if (rows[i].c.road == Road::Scrap && r.c.road != Road::Scrap) rows[i] = r;
            continue;
        }
        deep = std::max(deep, ov);
        w.push_back(shortWords(h));
        H.push_back(std::move(h));
        rows.push_back(r);
    }
    v.swap(rows);
    if (v.size() < 2) return;
    const std::vector<double> sum = fits(witnesses(x, y, deep, tx, ty), H, w, lastStart(x, deep, tx));
    std::vector<std::pair<double, size_t>> order;
    for (size_t i = 0; i < v.size(); ++i) order.push_back({-sum[i], i});
    ::steady::sort(order.begin(), order.end());
    std::vector<std::string> others;
    for (size_t i = 1; i < order.size(); ++i) others.push_back(H[order[i].second]);
    rows.clear();
    for (const auto& q : order) rows.push_back(std::move(v[q.second]));
    v.swap(rows);
    v[0].lengthOdds = order[1].first - order[0].first;
    v[0].rivals = std::move(others);
}

// Is the text itself proven, base by base and in its length? Not by the odds between the roads that were found (the
// true one may be missing), but by the molecules that belong here.
void Solver::prove(Row& r) const {
    const int x = r.c.x, y = r.c.y, T = rate.reach + 200, ov = std::max(0, -r.c.gap), g = std::abs(r.c.gap);
    const std::string &X = text(x), &Y = text(y);
    const int lx = len(x), ly = len(y), tx = std::min(T, lx), ty = std::min(T, ly);
    Proof& p = r.proof;
    if (ov >= tx || ov >= ty) return;
    const std::string H = X.substr(lx - tx, tx - ov) + r.e.H.substr(r.e.xU, g) + Y.substr(ov, ty - ov);
    const int hl = static_cast<int>(H.size()), a = tx - ov, b = a + g;   // the junction is [a, b)
    const ShortWords w = shortWords(H);
    const std::vector<Fixed> M = witnesses(x, y, ov, tx, ty);
    p.fixed = static_cast<int>(M.size());

    // 1. Every word across the junction is spelled by a molecule. A word that lies whole in one of the contigs has been.
    std::vector<int> seen(hl, 0);
    auto spelled = [&](const std::string& s, int at) {        // s stands at `at`
        int run = 0;
        for (int i = 0; i < static_cast<int>(s.size()); ++i) {
            const int q = at + i;
            run = q >= 0 && q < hl && s[i] == H[q] && s[i] != 'N' ? run + 1 : 0;
            if (run >= kWord) ++seen[q - kWord + 1];
        }
    };
    for (const Fixed& m : M) {
        const int at = m.left ? m.d : hl - m.d;
        spelled(m.rev ? turned(m.s) : m.s, at);
        const Sight o = see(m, H, w);
        double top = -1e9, all = 0, best = 0;
        for (const auto& z : o.at) top = std::max(top, z[0]);
        const std::vector<std::pair<int, double>> where = places(m, H, w);
        for (const auto& z : where) { all += z.second; best = std::max(best, z.second); }
        if (top >= kAnchor) for (const auto& z : where) if (z.second == best && best >= 0.99 * all) spelled(m.mt, z.first);
    }
    int depthHere = 1 << 30;
    for (int q = std::max(0, a - kWord + 1); q < std::min(b, hl - kWord + 1); ++q) {
        const bool inX = q + kWord <= tx, inY = q >= a;       // X alone reaches to tx, Y starts at a (overlap) or at b
        if ((inX && ov > 0) || (ov > 0 ? inY : false)) continue;
        ++p.words;
        p.seen += seen[q] > 0;
        depthHere = std::min(depthHere, seen[q]);
    }
    p.least = p.words ? depthHere : -1;

    // 2. The text around the junction repeats itself: one copy more or less may be the truth. Every shift under which
    // the text resembles itself across the junction is a rival, wherever the piece is taken out or put in.
    std::vector<std::string> V{H};
    std::vector<int> shiftOf{0};
    std::set<std::string> texts{H};
    {
        const int from = std::max(0, a - rate.reach), to = std::min(hl, b + rate.reach);
        for (int s = 1; s < to - from - kLeastTwin; ++s) {
            int sum = 0, first = 0, top = 0, last = 0;
            auto close = [&] {                                // H[first, last) resembles H[first + s, last + s)
                if (top >= kLeastTwin && first <= b && last + s >= a) {
                    std::vector<int> cuts{first};             // between two differences every place to cut gives the same text
                    for (int q = first; q < last; ++q) if (H[q] != H[q + s]) cuts.push_back(q + 1);
                    const size_t step = 1 + cuts.size() / 12;
                    for (size_t c = 0; c < cuts.size(); c += step) {
                        const int q = cuts[c];
                        const std::string less = H.substr(0, q) + H.substr(q + s), more = H.substr(0, q + s) + H.substr(q);
                        if (q <= b && q + s >= a && texts.insert(less).second) { V.push_back(less); shiftOf.push_back(-s); }
                        if (texts.insert(more).second) { V.push_back(more); shiftOf.push_back(s); }
                    }
                }
                sum = top = 0;
            };
            for (int q = from; q + s < to; ++q) {
                if (sum == 0) first = q;
                sum += H[q] == H[q + s] && H[q] != 'N' ? 1 : -3;
                if (sum <= 0 || sum <= top - 30) { close(); continue; }
                if (sum > top) { top = sum; last = q + 1; }
            }
            close();
        }
    }
    p.rivals = static_cast<int>(V.size()) - 1;
    // A piece that stands once in our text and twice in the genome resembles nothing here. The reads know it: they follow
    // our text to one place and go on at another. Two molecules that make the same jump propose the version that has it.
    std::map<std::pair<int, int>, int> jumps;                 // where the text is left, by how much it is resumed earlier
    for (const Fixed& m : M)
        for (const std::string& s : {m.rev ? turned(m.s) : m.s, m.mt}) {
            const int L = static_cast<int>(s.size());
            std::map<int, int> lines;
            words(s, kShort, 1, [&](int i, uint64_t q, uint64_t) {
                const auto range = w.equal_range(static_cast<uint32_t>(q));
                for (auto it = range.first; it != range.second; ++it) ++lines[it->second - i];
            });
            std::vector<int> d;
            for (const auto& l : lines) if (l.second >= 8) d.push_back(l.first);
            if (d.size() < 2 || d.size() > 40) continue;
            std::vector<std::vector<int>> miss(d.size(), std::vector<int>(static_cast<size_t>(L) + 1, 0));   // up to base i
            int whole = L;
            for (size_t k = 0; k < d.size(); ++k) {
                for (int i = 0; i < L; ++i) {
                    const int q = d[k] + i;
                    miss[k][i + 1] = miss[k][i] + (q < 0 || q >= hl || H[q] != s[i]);
                }
                whole = std::min(whole, miss[k][L]);
            }
            int least = whole - 2, from = 0, at = 0, to = 0;  // three differences less than the best place without a jump
            for (size_t k = 0; k < d.size(); ++k)
                for (size_t l = 0; l < d.size(); ++l)
                    for (int i = kShort; k != l && i <= L - kShort; ++i) {
                        const int t = miss[k][i] + miss[l][L] - miss[l][i];
                        if (t < least) { least = t; from = d[k]; to = d[l]; at = i; }
                    }
            if (from != to) ++jumps[{from + at, from - to}];
        }
    for (const auto& j : jumps) {
        const int q = j.first.first, s = j.first.second;
        if (j.second < 2 || q > hl || q - s < 0 || q - s > hl || std::max(q, q - s) < a - rate.reach || std::min(q, q - s) > b + rate.reach) continue;
        const std::string h = H.substr(0, q) + H.substr(q - s);
        if (texts.insert(h).second) { V.push_back(h); shiftOf.push_back(s); }
    }
    for (const std::string& h : r.rivals) if (texts.insert(h).second) { V.push_back(h); shiftOf.push_back(static_cast<int>(h.size()) - hl); }
    p.rivals = static_cast<int>(V.size()) - 1;
    if (V.size() > 1) {
        if (V.size() > 200) { p.copyOdds = 0; return; }
        std::vector<ShortWords> W;
        for (const std::string& h : V) W.push_back(shortWords(h));
        const std::vector<double> sum = fits(M, V, W, lastStart(x, ov, tx));
        double other = -1e300;
        for (size_t i = 1; i < V.size(); ++i) if (sum[i] > other) { other = sum[i]; p.shift = shiftOf[i]; }
        p.copyOdds = sum[0] - other;
    }
}

// The pairs with a mate fixed on each side: for each the bases of its molecule that lie in X and in Y.
std::vector<int> Solver::bridges(int x, int y) const {
    const std::vector<int>&A = atEnd[x], &B = atEnd[y ^ 1];
    std::vector<int> ids, parts;
    std::set_intersection(A.begin(), A.end(), B.begin(), B.end(), std::back_inserter(ids));
    std::set<std::pair<int, int>> seen;                       // copies of a molecule count once
    Molecule f;
    for (const int id : ids) {
        kept.get(static_cast<size_t>(id), f);
        std::vector<double> whole;
        for (const Place& z : f.at) whole.push_back(weightAt(f, z));
        auto fixed = [&](size_t p) {
            const Place& z = f.at[p];
            if (firm(f, z, 0, len(2 * z.contig)) < kAnchor) return false;
            for (size_t q = 0; q < f.at.size(); ++q) if (q != p && f.at[q].r == z.r && whole[q] > whole[p] - kSide) return false;
            return true;
        };
        for (size_t p = 0; p < f.at.size(); ++p)
            for (size_t q = 0; q < f.at.size(); ++q) {
                const Place &a = f.at[p], &b = f.at[q];
                if (a.r == b.r || a.contig != (x >> 1) || b.contig != (y >> 1)) continue;
                bool ra, rb;
                int da, db;
                turn(a, f, x, ra, da);
                turn(b, f, y, rb, db);
                if (ra || !rb || !fixed(p) || !fixed(q)) continue;
                const int left = len(x) - da, right = db + static_cast<int>(f.s[b.r].size());
                if (left > 0 && right > 0 && left + right <= rate.reach + 300 && seen.insert({da, db}).second) parts.push_back(left + right);
            }
    }
    return parts;
}

// How far apart two ends are by the lengths of these molecules, given that they span the distance at all. The length of
// the text at hand is taken where they do not speak against it by kLossRatio : 1.
int Solver::distance(int x, int y, const std::vector<int>& parts, int gap) const {
    constexpr int kFrom = -300;
    auto hidden = [&](int o) {                                // bases before the end of o on which no mate can be fixed
        const int t = std::min(rate.reach + 200, len(o)), last = lastStart(o, 0, t);
        return last < 0 ? t : t - last;
    };
    const int side = hidden(x) + hidden(y ^ 1);
    const double stray = 0.002 / kMaxInsert, range = rate.reach + 300;
    std::vector<double> fit;
    for (int g = kFrom; g <= rate.reach; ++g) {
        double all = stray * range * range / 2, t = 0;        // every pair that would be seen at g
        for (int l = std::max(0, g + side); l < static_cast<int>(pdf.size()); ++l) all += 0.998 * pdf[l] * (l - g - side + 1);
        for (const int p : parts) t += std::log10((0.998 * (p + g >= 0 && p + g < static_cast<int>(pdf.size()) ? pdf[p + g] : 0.0) + stray) / all);
        fit.push_back(t);
    }
    const size_t best = static_cast<size_t>(std::max_element(fit.begin(), fit.end()) - fit.begin());
    if (gap >= kFrom && gap <= rate.reach && fit[gap - kFrom] >= fit[best] - std::log10(kLossRatio)) return gap;
    return static_cast<int>(best) + kFrom;
}

// Chance that a gamma variable of mean 1 and this shape stays below u.
double gammaBelow(double shape, double u) {
    if (u <= 0) return 0;
    const double x = shape * u;
    double t = 1 / shape, sum = t;
    for (int i = 1; i < 10000 && t > 1e-12 * sum; ++i) { t *= x / (shape + i); sum += t; }
    return std::min(1.0, sum * std::exp(-x + shape * std::log(x) - std::lgamma(shape)));
}

// The depth, in units of the usual, below which a contig of this length fits no molecule of the culture: the thinnest
// plasmids known stand at kThinnest copies, and this library covers such a one so thinly less than once in kLossRatio.
// How unevenly it covers is learned (shape); few reads on a short contig scatter on top of that.
double Solver::foreignBelow(int contig) const {
    const double reads = kThinnest * rate.depth * static_cast<double>(C[contig].size()) / std::max(1.0, rate.readLength);
    const double shape = 1 / (1 / rate.shape + 1 / std::max(1.0, reads));
    double lo = 0, hi = 1;
    for (int i = 0; i < 40; ++i) { const double m = (lo + hi) / 2; (gammaBelow(shape, m) < 1 / kLossRatio ? lo : hi) = m; }
    return lo * kThinnest;
}

// Do the two ends say the same letters where they are said to overlap? One in twelve may differ, as on the road of shared letters. A read that
// proposes a place asks its own letters only, not those of the two ends.
bool sameLetters(const Row& r) { return -r.c.gap >= kLeastTwin && r.e.differ * 12 <= -r.c.gap; }

// The best way to join one pair of ends. False: only through left-over scraps, which are joined piece by piece.
bool Solver::settle(std::vector<Row>& v, Row& best) const {
    std::stable_sort(v.begin(), v.end(), [](const Row& a, const Row& b) { return a.e.fit > b.e.fit; });
    bool scrap = false, plain = false, across = false;
    for (const Row& z : v) { across |= z.e.reads > 0; (z.c.road == Road::Scrap ? scrap : plain) = true; }
    if (!plain) return false;
    if (scrap && across) v.erase(std::remove_if(v.begin(), v.end(), [](const Row& z) { return z.c.road == Road::Scrap; }), v.end());
    if (!across) {                                            // the graph's text, misread by a base or two in the one read that proposed it
        std::vector<Row> rest;
        for (const Row& z : v) {
            bool twin = false;
            if (z.c.road == Road::Read) for (const Row& u : v) twin |= u.c.graph() && std::abs(u.c.gap - z.c.gap) <= 3;
            if (!twin) rest.push_back(z);
        }
        v.swap(rest);
    }
    const bool cut = v.size() > 40;
    if (cut) v.resize(40);
    if (v.size() > 1) weighRoads(v);
    best = std::move(v[0]);
    if (cut) best.lengthOdds = 0;
    if (best.c.road == Road::Scrap) best.lengthOdds = -1;     // the road with a scrap in it fits best: not this join, not this length
    return true;
}

// TESSERACT_BARE_OVERLAP_OPEN: two ends that only share letters stay open. Their odds count one observation twice: the shared letters, and a pair that
// crosses, weighed against the rate at which a pair crosses between two ends drawn at random (falsePair, 1.3e-7). Ends that share letters are no random
// ends but relatives, the same stretch of two strains, and the pairs of one fit the other: on a sample of 128 genomes 61 % of the false neighbours that
// share 20 letters have such a pair. The odds said 100 to 1 and more, the truth was 94 right to 11 wrong.
bool bareOverlapOpen() { return kMeta && env::on("TESSERACT_BARE_OVERLAP_OPEN", false); }

// TESSERACT_RELATED_ENDS: in a sample of many genomes two ends that look alike are often the same stretch of two relatives. The odds asked how
// often ends drawn at random do so, and three things went wrong with that. (1) A candidate that a read proposes was given the letters its two ends
// share without a look whether they are the same. On a practice sample of 1 GB 18 of 39 such neighbours with a molecule across were wrong where the
// ends disagree in more than one letter in twelve, and 12 of 207 where they agree. (2) The shared letters and the molecule across were multiplied as
// if they had nothing to do with each other: a molecule crosses to a relative's end 300,000 times as often (0.04) as between ends drawn at random.
// (3) How often a second false molecule follows the first was asked of mates deep inside two contigs; short contigs have next to none.
// All three are learned at the ends themselves: an end has one neighbour, so of its partners all but the best are others.
bool relatedEnds() { return kMeta && env::on("TESSERACT_RELATED_ENDS", false); }

// Odds of each candidate when every contig end has at most one neighbour: exact sum over all pairings, group by group.
std::vector<double> Solver::matching(const std::vector<Row>& v, const std::vector<double>& w, const std::vector<double>& freeW) const {
    std::vector<double> odds(v.size(), 0), lost(2 * static_cast<size_t>(n), 0);
    std::vector<int> parent(2 * static_cast<size_t>(n)), size(2 * static_cast<size_t>(n), 1);
    for (int i = 0; i < 2 * n; ++i) parent[i] = i;
    auto find = [&](int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; };
    auto weightOf = [&](size_t i) { return std::pow(10.0, std::min(15.0, w[i])); };
    std::vector<size_t> order;
    for (size_t i = 0; i < v.size(); ++i) if (v[i].c.x != (v[i].c.y ^ 1) && w[i] > -8) order.push_back(i);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return w[a] > w[b]; });
    std::vector<char> use(v.size(), 0);
    for (const size_t i : order) {
        const int x = v[i].c.x, y = v[i].c.y ^ 1, a = find(x), b = find(y);
        if (a != b) {
            if (size[a] + size[b] > 18) { lost[x] += weightOf(i); lost[y] += weightOf(i); continue; }   // too large to sum: it only competes
            parent[a] = b;
            size[b] += size[a];
        }
        use[i] = 1;
    }
    std::map<int, std::vector<size_t>> groups;
    for (const size_t i : order) if (use[i]) groups[find(v[i].c.x)].push_back(i);
    for (const auto& g : groups) {
        std::vector<int> tips;
        for (const size_t i : g.second) { tips.push_back(v[i].c.x); tips.push_back(v[i].c.y ^ 1); }
        ::steady::sort(tips.begin(), tips.end());
        tips.erase(std::unique(tips.begin(), tips.end()), tips.end());
        const int m = static_cast<int>(tips.size());
        auto no = [&](int t) { return static_cast<int>(std::lower_bound(tips.begin(), tips.end(), t) - tips.begin()); };
        struct Edge { int b; double w; };
        std::vector<std::vector<Edge>> from(m);
        for (const size_t i : g.second) {
            const int a = no(v[i].c.x), b = no(v[i].c.y ^ 1);
            from[std::min(a, b)].push_back({std::max(a, b), weightOf(i)});
        }
        std::vector<long double> f(static_cast<size_t>(1) << m, 0);   // sum over all pairings of the ends in the mask
        f[0] = 1;
        for (size_t mask = 1; mask < f.size(); ++mask) {
            int lo = 0;
            while (!(mask >> lo & 1)) ++lo;
            const size_t rest = mask & ~(static_cast<size_t>(1) << lo);
            long double s = static_cast<long double>(freeW[tips[lo]] + lost[tips[lo]]) * f[rest];
            for (const Edge& e : from[lo]) if (mask >> e.b & 1) s += static_cast<long double>(e.w) * f[rest & ~(static_cast<size_t>(1) << e.b)];
            f[mask] = s;
        }
        const size_t full = f.size() - 1;
        for (const size_t i : g.second) {
            const int a = no(v[i].c.x), b = no(v[i].c.y ^ 1);
            const long double in = static_cast<long double>(weightOf(i)) * f[full & ~(static_cast<size_t>(1) << a) & ~(static_cast<size_t>(1) << b)];
            long double rest = f[full] - in;
            if (rest < in * 1e-15L) rest = in * 1e-15L;
            odds[i] = static_cast<double>(in / rest);
        }
    }
    return odds;
}

// Of every end the partners beside the best one: dead ends whose letters it shares, and all to which a molecule crosses.
void Solver::learnRelatives(const std::vector<Candidate>& cand, const std::vector<Row>& pick) {
    using Partners = std::map<int, std::map<int, int>>;       // by end: the other end, the most molecules across
    Partners alike, crossed;
    const auto put = [](Partners& p, const Candidate& c, int m) {
        for (const auto& t : {std::make_pair(c.x, c.y ^ 1), std::make_pair(c.y ^ 1, c.x)}) {
            int& most = p[t.first].insert({t.second, 0}).first->second;
            most = std::max(most, m);
        }
    };
    for (const Candidate& c : cand)                           // those no molecule knows are in no row
        if (c.road == Road::Overlap && -c.gap >= kLeastTwin && dead[c.x] && dead[c.y ^ 1]) put(alike, c, 0);
    for (const Row& r : pick) {
        const int m = r.e.reads + r.e.pairs;
        if (dead[r.c.x] && dead[r.c.y ^ 1] && sameLetters(r)) put(alike, r.c, m);
        if (m) put(crossed, r.c, m);
    }
    const auto others = [](const Partners& p, auto fn) {
        for (const auto& e : p) {
            int best = 0;
            for (const auto& o : e.second) best = std::max(best, o.second);
            bool left = false;                                // the best one is left out, once
            for (const auto& o : e.second) {
                if (!left && o.second == best) left = true;
                else fn(o.second);
            }
        }
    };
    others(alike, [&](int m) { ++rate.relatives; rate.relativesCrossed += m > 0; });
    others(crossed, [&](int m) { ++rate.weaker; rate.weakerTwice += m > 1; });
}

// Insert lengths, depth, copies, and how often this library lies.
void Solver::learnLengths() {
    double sum = 0;
    for (const long h : inserts) sum += static_cast<double>(h);
    const int top = static_cast<int>(inserts.size()) - 1;
    pdf.assign(inserts.size(), 0);
    if (sum > 0)
        for (int i = 0; i <= top; ++i) {
            double t = 0;
            int m = 0;
            const int w = 5 + i / 40;
            for (int j = std::max(0, i - w); j <= std::min(top, i + w); ++j) { t += static_cast<double>(inserts[j]); ++m; }
            pdf[i] = t / m / sum;
        }
    beyond.assign(pdf.size() + 1, 0);
    for (int i = top; i >= 0; --i) beyond[i] = std::min(1.0, beyond[i + 1] + pdf[i]);
    double seen = 0;
    for (int i = 0; i <= top; ++i) {
        seen += static_cast<double>(inserts[i]);
        if (!rate.medianInsert && seen >= sum / 2) rate.medianInsert = i;
        if (!rate.reach && seen >= sum * 0.998) rate.reach = i;
    }
    rate.reach = std::min(kMaxReach, std::max(400, rate.reach));
    rate.density = static_cast<double>(rate.proper) / static_cast<double>(std::max(1L, total));
    rate.readLength = static_cast<double>(readBases) / (2.0 * static_cast<double>(std::max(1L, rate.molecules)));
    rate.contrary = (static_cast<double>(contraryBad) + 1.0) / (static_cast<double>(contrarySeen) + 2.0);
    rate.ends = 2 * n;

    std::vector<std::pair<double, double>> all;               // median depth of a contig, its length
    copies.assign(n, 1);
    for (int i = 0; i < n; ++i) {
        std::vector<float> d = depth[i];
        if (d.size() > 1) d.pop_back();
        std::nth_element(d.begin(), d.begin() + static_cast<long>(d.size()) / 2, d.end());
        copies[i] = d[d.size() / 2];
        if (C[i].size() > 3000) all.push_back({copies[i], static_cast<double>(C[i].size())});
    }
    ::steady::sort(all.begin(), all.end());
    double whole = 0, part = 0;
    for (const auto& a : all) whole += a.second;
    for (const auto& a : all) {
        part += a.second;
        if (part >= whole / 2) { rate.depth = a.first; break; }
    }
    if (rate.depth > 0) for (double& c : copies) c /= rate.depth;

    // Two stray pairs of different molecules that tell the same story: false pairs do not come one by one.
    long close = 0;
    ::steady::sort(strays.begin(), strays.end(), [](const Stray& a, const Stray& b) { return std::tie(a.p1, a.d1, a.p2, a.d2) < std::tie(b.p1, b.d1, b.p2, b.d2); });
    const size_t m = std::min<size_t>(strays.size(), 4000);
    for (size_t i = 0; i < m; ++i)
        for (size_t j = i + 1; j < m && strays[j].p1 == strays[i].p1 && strays[j].d1 - strays[i].d1 < rate.reach; ++j)
            if (strays[j].p2 == strays[i].p2 && std::abs(strays[j].d2 - strays[i].d2) < rate.reach && std::abs(strays[j].d1 - strays[i].d1) > 3) {
                ++close;
                break;
            }
    rate.pileUp = (static_cast<double>(close) + 1.0) / (static_cast<double>(m) + 2.0);

    double k = 0, mean = 0, square = 0;                       // how unevenly the genome is covered (gamma shape)
    for (int i = 0; i < n; ++i)
        if (C[i].size() > 10000 && copies[i] > 0.6 && copies[i] < 1.5)
            for (size_t g = 2; (g + 2) * 1000 < C[i].size(); ++g) {
                const double u = over[i][g] / copies[i];
                mean += u;
                square += u * u;
                ++k;
            }
    if (k > 50) {
        mean /= k;
        const double var = square / k - mean * mean;
        rate.shape = var > mean ? std::min(50.0, std::max(0.5, mean * mean / (var - mean))) : 50.0;
    }
}

std::vector<Join> Solver::solve(const std::vector<char>& finished, const std::vector<double>& depths) {
    learnLengths();
    std::vector<char> foreign(static_cast<size_t>(n), 0);
    if (depths.size() == static_cast<size_t>(n)) {            // as the graph knows them: reads place badly on short contigs
        std::vector<std::pair<double, double>> all;
        double whole = 0, part = 0, usual = 0;
        for (int i = 0; i < n; ++i) if (C[i].size() > 3000) { all.push_back({depths[i], static_cast<double>(C[i].size())}); whole += all.back().second; }
        ::steady::sort(all.begin(), all.end());
        for (const auto& a : all) if ((part += a.second) >= whole / 2) { usual = a.first; break; }
        for (int i = 0; i < n && usual > 0; ++i) { foreign[i] = depths[i] < usual * foreignBelow(i); rate.foreign += foreign[i]; }
    }
    landmarks();
    const std::vector<Candidate> cand = candidates();
    std::vector<std::unique_ptr<Row>> judged(cand.size());
    parallel(cand.size(), threads, [&](size_t i) {
        const Candidate& c = cand[i];
        const std::vector<int>&A = atEnd[c.x], &B = atEnd[c.y ^ 1];
        bool share = c.graph();
        for (size_t p = 0, q = 0; !share && p < A.size() && q < B.size();) {
            if (A[p] == B[q]) share = true;
            else if (A[p] < B[q]) ++p;
            else ++q;
        }
        if (!share) return;
        Evidence e = judge(c);
        const int across = e.reads + e.pairs;
        const bool ends = -c.gap >= 20 && dead[c.x] && dead[c.y ^ 1] && e.leftOnly + across > 0 && e.rightOnly + across > 0;
        if (e.H.empty() || (across == 0 && !ends && !c.graph())) return;
        judged[i].reset(new Row{c, std::move(e), 1e9, 0, Proof(), {}});
    });
    std::vector<std::vector<Row>> byPair;
    for (size_t i = 0; i < cand.size(); ++i) {                // the candidates are in order
        if (!judged[i]) continue;
        if (byPair.empty() || byPair.back()[0].c.x != cand[i].x || byPair.back()[0].c.y != cand[i].y) byPair.emplace_back();
        byPair.back().push_back(std::move(*judged[i]));
        judged[i].reset();
    }
    std::vector<Row> pick(byPair.size());
    std::vector<char> settled(byPair.size(), 0);
    parallel(byPair.size(), threads, [&](size_t i) { settled[i] = settle(byPair[i], pick[i]); });
    size_t left = 0;
    for (size_t i = 0; i < pick.size(); ++i)
        if (settled[i]) { if (left != i) pick[left] = std::move(pick[i]); ++left; }
    pick.resize(left);
    parallel(pick.size(), threads, [&](size_t i) { prove(pick[i]); });

    // ---- how often do unrelated ends look joined?
    const double pairsOfEnds = 0.5 * rate.ends * (rate.ends - 1.0);
    long lone = 0, lonePair = 0;
    for (const Row& r : pick) {
        if (r.e.reads == 1 && r.e.pairs == 0) ++lone;
        if (r.e.reads == 0 && r.e.pairs == 1) ++lonePair;
    }
    rate.falseRead = (static_cast<double>(lone) + 1.0) / pairsOfEnds;
    rate.falsePair = (static_cast<double>(lonePair) + 1.0) / pairsOfEnds;
    auto bothDead = [&](const Row& r) { return dead[r.c.x] && dead[r.c.y ^ 1]; };
    // Dead ends whose neighbour can be seen: they overlap another dead end, or at least two molecules cross to one.
    std::set<int> visible;
    double A = 1, E = 1;                                      // coverage left at a hole, as share of normal
    for (const Row& r : pick) {
        if (!bothDead(r)) continue;
        if (-r.c.gap >= 20 || r.e.reads + r.e.pairs >= 2) { visible.insert(r.c.x); visible.insert(r.c.y ^ 1); }
        if (-r.c.gap >= 20 || r.e.reads >= 2) { A += r.e.reads + r.e.pairs; E += r.e.expect; }
    }
    rate.seen = (static_cast<double>(visible.size()) + 1) / (rate.deadEnds + 2.0);
    rate.thin = std::min(1.0, A / E);
    std::map<int, std::vector<size_t>> at;                    // candidates of every end
    for (size_t i = 0; i < pick.size(); ++i) {
        at[pick[i].c.x].push_back(i);
        if ((pick[i].c.y ^ 1) != pick[i].c.x) at[pick[i].c.y ^ 1].push_back(i);
    }
    long two = 0, known = 0;                                  // ends with two real neighbours
    for (const auto& a : at) {
        int big = 0, any = 0;
        for (const size_t k : a.second) {
            const int m = pick[k].e.reads + pick[k].e.pairs;
            big += m >= 3;
            any += m >= 1;
        }
        two += big >= 2;
        known += any > 0;
    }
    rate.twoWays = (static_cast<double>(two) + 1.0) / (static_cast<double>(known) + 2.0);
    const bool related = relatedEnds();
    if (related) learnRelatives(cand, pick);
    // Elimination fails only when the true road is broken: a hole inside the stretch the roads run through, or a
    // graph fault of another kind (none seen among all ends).
    rate.holes = 0.5 * rate.deadEnds / static_cast<double>(std::max(1L, total));
    const double k2 = 2.0 * (G.overlap + 1);
    std::vector<double> zone(2 * static_cast<size_t>(n), k2), freeW(2 * static_cast<size_t>(n)), weight;
    for (const Row& r : pick) for (const int q : {r.c.x, r.c.y ^ 1}) zone[q] = std::max(zone[q], r.c.gap + k2);
    for (int x = 0; x < 2 * n; ++x) freeW[x] = dead[x] ? 1.0 : std::min(1.0, 1.0 / (rate.ends + 2.0) + rate.holes * zone[x]);

    // ---- weight of every candidate against "unrelated"
    const auto part = [](long a, long of) { return (static_cast<double>(a) + 1) / (static_cast<double>(of) + 2); };
    const double ln10 = std::log(10.0), pile = std::log10(related ? std::max(rate.pileUp, part(rate.weakerTwice, rate.weaker)) : rate.pileUp);
    size_t unlike = 0, lowered = 0;
    for (Row& r : pick) {
        const bool dd = bothDead(r);
        const int m = r.e.reads + r.e.pairs;
        const double e = std::max(0.2, r.e.expect * (dd ? rate.thin : 1.0)), sh = dd ? 1.0 : rate.shape;
        // as many molecules as seen, if they are neighbours: negative binomial
        const double p1 = (std::lgamma(m + sh) - std::lgamma(sh) - std::lgamma(m + 1.0) + sh * std::log(sh / (sh + e)) + m * std::log(e / (sh + e))) / ln10;
        double p0 = 0;                                        // if they are not: the first is an accident, the others pile up on it
        if (r.e.reads) p0 = std::log10(rate.falseRead) + (m - 1) * pile;
        else if (m) p0 = std::log10(rate.falsePair) + (m - 1) * pile;
        double mix = 0;                                       // reads against pairs, as the gap asks for
        if (m && r.e.expect > 0) {
            const double p = std::min(0.98, std::max(0.02, r.e.expectReads / r.e.expect));
            const int k = r.e.reads;
            mix = std::min(0.0, (std::lgamma(m + 2.0) - std::lgamma(k + 1.0) - std::lgamma(m - k + 1.0) + k * std::log(p) + (m - k) * std::log(1 - p)) / ln10);
        }
        r.shown = mix;
        const double contrary = mix + r.e.contrary * std::log10(std::min(0.5, rate.contrary * 2) / 0.5);
        double s = (r.c.graph() ? 0.0 : -std::log10(static_cast<double>(dd ? rate.deadEnds : rate.ends))) + p1 - p0 + contrary;
        // Two dead ends that show the same bases: one place seen from both sides, or two copies of a repeat, each with
        // its own hole and its own unseen neighbour?
        if (-r.c.gap >= 20 && dd) {
            const double molecules = s;
            s += std::log10(rate.seen / 2) - std::log10(twinOdds(-r.c.gap)) - 2 * std::log10(1 - rate.seen) + (r.e.reads ? 0.0 : r.e.peekX + r.e.peekY);
            if (related && !sameLetters(r)) {                 // they share nothing: what is left are the molecules
                unlike += molecules < s;
                s = std::min(s, molecules);
            } else if (related) {
                // Against a relative: so many an end has, and to so many of them molecules cross. Its next letters are alike too, so a read that passes
                // an end by a few of them (peekX) says nothing here.
                const double q = part(rate.relativesCrossed, rate.relatives), many = (static_cast<double>(rate.relatives) + 1) / (rate.deadEnds + 2.0);
                const double t = std::log10(rate.seen / 2) - 2 * std::log10(1 - rate.seen) - std::log10(many) + p1 - (m ? std::log10(q) + (m - 1) * pile : std::log10(1 - q)) + contrary;
                lowered += t < s;
                s = std::min(s, t);
            }
        }
        weight.push_back(s);
    }
    if (related) fired::add(fired::RelatedEnds, unlike + lowered);
    // ---- all candidates together, against "none of them" and against "both are real"
    const std::vector<double> post = matching(pick, weight, freeW);
    std::vector<Join> J;
    std::vector<size_t> onlyNeighbour;
    for (size_t i = 0; i < pick.size(); ++i) {
        const Row& r = pick[i];
        double odds = post[i];
        for (const int t : {r.c.x, r.c.y ^ 1}) {
            int other = 0;
            for (const size_t k : at[t]) if (k != i) other = std::max(other, pick[k].e.reads + pick[k].e.pairs);
            if (!other) continue;
            const double accident = std::min(1.0, rate.contrary * std::max(1.0, r.e.expect)) * std::pow(rate.pileUp, other - 1);
            const double both = rate.twoWays / (1.0 + (r.e.reads + r.e.pairs) + other);
            odds = std::min(odds, accident / both);
        }
        Join j;
        j.x = r.c.x;
        j.y = r.c.y;
        j.gap = r.c.gap;
        j.road = r.c.road;
        j.reads = r.e.reads;
        j.pairs = r.e.pairs;
        j.contrary = r.e.contrary;
        j.leftOnly = r.e.leftOnly;
        j.rightOnly = r.e.rightOnly;
        j.unsure = r.e.unsure;
        j.differ = r.e.differ;
        j.spelled = r.e.spelled;
        j.deadEnds = -r.c.gap >= 20 && bothDead(r);
        j.expected = r.e.expect;
        j.expectedReads = r.e.expectReads;
        j.shown = r.shown;
        j.odds = odds;
        j.lengthOdds = std::pow(10.0, std::min(300.0, r.lengthOdds));
        j.junction = r.e.H;
        j.plain = r.e.plain;
        j.unknown = r.e.unknown;
        j.cut = r.e.xU;
        j.proof = r.proof;
        j.copyX = copies[r.c.x >> 1];
        j.copyY = copies[r.c.y >> 1];
        // The neighbour is one claim, the sequence in between another. Who has seen it? The graph's own road, two ends
        // that say the same bases, two reads across, or one read that spells it.
        const bool witness = r.c.graph() || r.c.road == Road::Overlap || (j.deadEnds && r.e.agree) || r.e.reads >= 2 || r.e.spelled;
        // The text: a road that no molecule walks is a guess, however few roads there are; so is a word of it that none
        // spells; and one copy more or less of a repeated word must fit the molecules worse, by the same odds.
        const bool walked = !r.c.graph() || r.e.reads + r.e.pairs > 0;
        const bool words = !r.c.graph() || r.e.reads > 0 || r.proof.seen == r.proof.words;
        const bool copies = r.proof.copyOdds >= std::log10(kLossRatio);
        auto isFinished = [&](int o) { return static_cast<size_t>(o >> 1) < finished.size() && finished[o >> 1]; };
        j.open = (j.x >> 1) == (j.y >> 1) ? "same contig"
                 : !(j.odds >= kLossRatio) ? "odds"
                 : !(j.lengthOdds >= kLossRatio) ? "length"
                 : (!witness || (!r.e.reads && !j.deadEnds && r.e.unsure > 0)) ? "no read across"
                 : isFinished(j.x) || isFinished(j.y) ? "finished molecule"
                 : foreign[j.x >> 1] || foreign[j.y >> 1] ? "foreign molecule"
                 : !walked ? "no molecule across"
                 : !words ? "words no read spells"
                 : !copies ? "number of copies" : "";
        J.push_back(std::move(j));
        if (!J[i].made() && J[i].odds >= kLossRatio && (J[i].x >> 1) != (J[i].y >> 1) && !isFinished(J[i].x) && !isFinished(J[i].y) &&
            !foreign[J[i].x >> 1] && !foreign[J[i].y >> 1]) onlyNeighbour.push_back(i);
    }
    // Only the neighbour is proven: a scaffold may say so, if molecules cross and tell how far it is.
    parallel(onlyNeighbour.size(), threads, [&](size_t i) {
        Join& j = J[onlyNeighbour[i]];
        const std::vector<int> parts = bridges(j.x, j.y);
        j.bridges = static_cast<int>(parts.size());
        j.link = j.reads > 0 || j.bridges > 0;
        j.distance = j.reads > 0 ? j.gap : j.link ? distance(j.x, j.y, parts, j.gap) : 0;
    });
    if (bareOverlapOpen()) {
        size_t left = 0;
        for (Join& j : J) {
            if (j.road != Road::Overlap) continue;
            j.bare = true;
            if (!j.made() && !j.link) continue;
            j.open = "a bare overlap";
            j.link = false;
            ++left;
        }
        fired::add(fired::BareOverlapOpen, left);
    }
    return J;
}

}  // namespace

Answer solve(const std::vector<std::string>& contigs, const std::vector<char>& finished, Graph graph, const PairSource& pairs, int threads,
             const std::vector<double>& depths) {
    Answer a;
    uint64_t total = 0;
    for (const std::string& c : contigs) total += c.size();
    if (contigs.size() < 2) { a.idle = "fewer than two contigs"; return a; }
    if (total >= (1ull << 31)) { a.idle = "more bases than the index holds"; return a; }
    threads = std::max(1, threads);
    graph.out.resize(2 * graph.seq.size());
    graph.depth.resize(graph.seq.size(), 0);
    Solver z(contigs, std::move(graph), threads);
    {
        // One thread reads the next block while the others place the reads of this one. The molecules are counted
        // in the order of the files, whatever the number of threads.
        constexpr size_t kBlock = 1 << 14;
        std::vector<Pair> now(kBlock), next(kBlock);
        std::vector<Seeds> seeds(kBlock);
        auto fill = [&](std::vector<Pair>& b) {
            size_t k = 0;
            while (k < kBlock && pairs(b[k])) {
                for (int r = 0; r < 2; ++r)
                    if (b[k].qual[r].size() != b[k].seq[r].size()) b[k].qual[r].assign(b[k].seq[r].size(), kNoQuality);
                ++k;
            }
            return k;
        };
        for (size_t k = fill(now); k > 0;) {
            std::future<size_t> ahead = std::async(std::launch::async | std::launch::deferred, [&] { return k == kBlock ? fill(next) : size_t{0}; });
            parallel((k + 255) / 256, threads, [&](size_t b) {
                for (size_t i = b * 256; i < std::min(k, (b + 1) * 256); ++i) seeds[i] = z.seed(now[i]);
            });
            for (size_t i = 0; i < k; ++i) z.add(now[i], seeds[i]);
            k = ahead.get();
            now.swap(next);
        }
    }
    a.rates = z.rate;
    if (z.rate.proper < kMinProper) { a.idle = "too few pairs inside contigs"; return a; }
    a.joins = z.solve(finished, depths);
    a.rates = z.rate;
    return a;
}

namespace {

// ---- the read files, pair by pair, as sequenced ------------------------------------------------------------

class ReadFile {
public:
    explicit ReadFile(const std::string& path) : g_(path.empty() ? nullptr : gzopen(path.c_str(), "rb")) { if (g_) gzbuffer(g_, 1u << 20); }
    ~ReadFile() { if (g_) gzclose(g_); }
    ReadFile(const ReadFile&) = delete;
    ReadFile& operator=(const ReadFile&) = delete;
    bool open() const { return g_ != nullptr; }
    bool failed() const { int e = 0; if (g_) gzerror(g_, &e); return e != Z_OK && e != Z_STREAM_END; }
    bool next(std::string& seq, std::string& qual) {
        seq.clear();
        qual.clear();
        while (head_.empty()) if (!line(head_)) return false;
        if (head_[0] == '>') {
            for (head_.clear(); line(head_) && (head_.empty() || head_[0] != '>'); head_.clear()) seq += head_;
        } else {
            const bool whole = line(seq) && line(plus_) && line(qual);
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
    std::string head_, plus_;
};

// The pairs of a library that is held packed, in their order: a few threads unpack the blocks that come next, whoever asks only takes them.
class HeldAhead {
public:
    explicit HeldAhead(std::shared_ptr<const certainty::HeldPairs> from)
        : from_(std::move(from)), blocks_((from_->pairs() + kBlock - 1) / kBlock), slot_(2 * kThreads) {
        for (size_t t = 0; t < kThreads; ++t) try { thread_.emplace_back([this] { run(); }); } catch (const std::system_error&) { break; }
    }
    ~HeldAhead() {
        { std::lock_guard<std::mutex> l(m_); stop_ = true; }
        turn_.notify_all();
        for (std::thread& t : thread_) t.join();
    }
    HeldAhead(const HeldAhead&) = delete;
    HeldAhead& operator=(const HeldAhead&) = delete;
    bool next(Pair& p) {
        for (; now_ < blocks_; leave()) {
            Slot& s = slot_[now_ % slot_.size()];
            if (!open_) {
                if (thread_.empty()) fill(s, now_);
                else { std::unique_lock<std::mutex> l(m_); turn_.wait(l, [&] { return s.full; }); }
                if (s.error) std::rethrow_exception(s.error);
                open_ = true;
                at_ = 0;
            }
            if (at_ == s.n) continue;
            Pair& from = s.pairs[at_++];
            for (int m = 0; m < 2; ++m) { p.seq[m].swap(from.seq[m]); p.qual[m].swap(from.qual[m]); }
            return true;
        }
        return false;
    }

private:
    static constexpr size_t kBlock = certainty::HeldPairs::kBlock, kThreads = 3;
    struct Slot { std::vector<Pair> pairs; size_t n = 0; bool full = false; std::exception_ptr error; };
    void leave() {
        open_ = false;
        { std::lock_guard<std::mutex> l(m_); slot_[now_ % slot_.size()].full = false; ++now_; }
        turn_.notify_all();
    }
    void fill(Slot& s, size_t block) const {
        try {
            s.n = std::min(kBlock, from_->pairs() - block * kBlock);
            s.pairs.resize(kBlock);
            size_t i = 0;
            from_->each(block, s.n, [&](size_t m, const char* text, size_t n) {
                Pair& p = s.pairs[i];
                p.seq[m].assign(text, n);
                p.qual[m].assign(text + n + 1, n);
                i += m;
            });
        } catch (...) { s.error = std::current_exception(); }
    }
    void run() {
        for (;;) {
            size_t block;
            {
                std::unique_lock<std::mutex> l(m_);
                turn_.wait(l, [&] { return stop_ || begun_ == blocks_ || begun_ < now_ + slot_.size(); });
                if (stop_ || begun_ == blocks_) return;
                block = begun_++;
            }
            Slot& s = slot_[block % slot_.size()];
            fill(s, block);
            { std::lock_guard<std::mutex> l(m_); s.full = true; }
            turn_.notify_all();
        }
    }
    const std::shared_ptr<const certainty::HeldPairs> from_;
    const size_t blocks_;
    std::vector<Slot> slot_;              // block b is unpacked into slot b % slots, when the one before it there has been read
    size_t now_ = 0, begun_ = 0, at_ = 0; // the block that is read, the next one to unpack; the next pair of the one that is read
    bool open_ = false, stop_ = false;
    std::mutex m_;
    std::condition_variable turn_;
    std::vector<std::thread> thread_;
};

// The pairs of all libraries, one after the other. Single reads have no part in this.
class PairFiles {
public:
    explicit PairFiles(const std::vector<certainty::Library>& libraries) {
        for (const certainty::Library& l : libraries) if (l.interleaved || !l.r2.empty()) libs_.push_back(l);
    }
    bool any() const { return !libs_.empty(); }
    bool next(Pair& p) {
        for (; at_ < libs_.size(); ++at_, a_.reset(), b_.reset(), held_.reset()) {
            const certainty::Library& l = libs_[at_];
            if (l.packed()) {
                if (!held_) held_.reset(new HeldAhead(l.held));
                if (held_->next(p)) return true;
                continue;
            }
            if (!a_) {
                a_.reset(new ReadAhead<ReadFile>(l.r1));
                if (!l.interleaved) b_.reset(new ReadAhead<ReadFile>(l.r2));
                if (!a_->open() || (b_ && !b_->open())) { bad = true; continue; }
            }
            if (a_->next(p.seq[0], p.qual[0]) && (b_ ? *b_ : *a_).next(p.seq[1], p.qual[1])) return true;
            if (a_->failed() || (b_ && b_->failed())) bad = true;
        }
        return false;
    }
    bool bad = false;

private:
    std::vector<certainty::Library> libs_;
    size_t at_ = 0;
    std::unique_ptr<ReadAhead<ReadFile>> a_, b_;
    std::unique_ptr<HeldAhead> held_;
};

}  // namespace

PairSource readPairs(const std::vector<certainty::Library>& libraries) {
    const auto files = std::make_shared<PairFiles>(libraries);
    if (!files->any()) return {};
    return [files](Pair& p) {
        if (files->next(p)) return true;
        if (files->bad) throw std::runtime_error("a read file could not be read");
        return false;
    };
}

namespace {

std::vector<uint64_t> turnedWalk(std::vector<uint64_t> w) {
    std::reverse(w.begin(), w.end());
    for (uint64_t& u : w) u ^= 1;
    return w;
}

// Follows `text` through the graph from the end of `walk`, which spells its first `at` bases. Empty when the graph
// does not spell all of it.
std::vector<uint64_t> follow(std::vector<uint64_t> walk, size_t at, const std::string& text, const UnitigGraph& g) {
    const size_t ov = g.k() > 0 ? static_cast<size_t>(g.k() - 1) : 0;
    while (!walk.empty() && at < text.size()) {
        const uint64_t u = walk.back();
        bool on = false;
        for (const Link& l : g.nodes[u >> 1].ends[(u & 1) ? 0 : 1]) {
            const Unitig& t = g.nodes[l.to];
            if (t.deleted || t.seq.size() <= ov || at + t.seq.size() - ov > text.size()) continue;
            const std::string s = l.toEnd == 0 ? t.seq : turned(t.seq);
            if (text.compare(at, s.size() - ov, s, ov, std::string::npos) != 0) continue;
            walk.push_back(static_cast<uint64_t>(l.to) << 1 | (l.toEnd == 0 ? 0 : 1));
            at += s.size() - ov;
            on = true;
            break;
        }
        if (!on) return {};
    }
    if (walk.empty() || spellWalk(walk, g) != text) return {};
    return walk;
}

constexpr size_t kShortestGap = 10;                           // N that every program takes for a gap (Join::first)

struct Seam { const Join* j; bool turned; size_t at; };       // junction[cut, cut + bases()) stands at `at` of the record
struct Member { size_t piece; int sign; long shift, from, to; };   // its bases [from, to) stand at sign * base + shift
struct Element {                                              // one contig after joining, or a piece that is not written
    EmitPiece rec;
    std::vector<Member> members;
    std::vector<Seam> seams;
};

void turnElement(Element& e) {
    const long L = static_cast<long>(e.rec.seq.size());
    e.rec.seq = turned(e.rec.seq);
    std::swap(e.rec.cutFrontSeq, e.rec.cutBackSeq);
    e.rec.cutFrontSeq = turned(e.rec.cutFrontSeq);
    e.rec.cutBackSeq = turned(e.rec.cutBackSeq);
    e.rec.walk = turnedWalk(std::move(e.rec.walk));
    for (Seam& s : e.seams) {
        s.at = static_cast<size_t>(L) - s.at - static_cast<size_t>(s.j->bases());
        s.turned = !s.turned;
    }
    for (Member& m : e.members) { m.sign = -m.sign; m.shift = L - 1 - m.shift; }
}

// The contigs of a chain, each as it reads along it, written as one. `text` gives a contig. Bases the reads do not
// settle are N, or the better guess with `plain`.
template <class Text>
std::string spell(const std::vector<int>& chain, const std::vector<int>& via, const std::vector<Join>& joins, bool plain, Text text,
                  std::vector<Seam>* seams = nullptr, std::vector<long>* starts = nullptr) {
    std::string q = text(chain[0]);
    if (starts) starts->push_back(0);
    for (size_t i = 1; i < chain.size(); ++i) {
        const Join& j = joins[via[chain[i - 1]]];
        const bool flip = j.x != chain[i - 1];
        const size_t left = static_cast<size_t>(flip ? j.fromY() : j.fromX()), right = static_cast<size_t>(flip ? j.fromX() : j.fromY());
        std::string m = (plain ? j.plain : j.junction).substr(j.cut, j.bases());
        if (flip) m = turned(m);
        const std::string t = text(chain[i]);
        if (plain && left == m.size()) for (size_t b = 0; b < left; ++b) if (m[b] == 'N') m[b] = q[q.size() - left + b];
        q.resize(q.size() - left);
        if (seams) seams->push_back({&j, flip, q.size()});
        q += m;
        if (starts) starts->push_back(static_cast<long>(q.size()) - static_cast<long>(right));
        q.append(t, right, std::string::npos);
    }
    return q;
}

}  // namespace

std::string withGroup(const std::string& tag, size_t group) {
    const std::string head = "_plas_";
    if (tag.compare(0, head.size(), head) != 0) return tag;
    size_t e = head.size();
    while (e < tag.size() && tag[e] >= '0' && tag[e] <= '9') ++e;
    return e == head.size() ? tag : head + std::to_string(group) + tag.substr(e);
}

std::vector<size_t> fileOrder(const std::vector<EmitPiece>& pieces, const std::vector<size_t>& blocks, const std::vector<int>& phases, p2::RecordStageResult* stage) {
    std::vector<size_t> live, rank(pieces.size(), 0);
    for (size_t i = 0; i < pieces.size(); ++i) if (!pieces[i].drop) live.push_back(i);
    const auto key = [&](size_t i) {
        const size_t s = pieces[i].scaffold;
        return std::make_tuple(blocks[s], phases[s], phases[s] == 0 ? 0 : SIZE_MAX - pieces[i].length(), i);
    };
    ::steady::sort(live.begin(), live.end(), [&](size_t a, size_t b) { return key(a) < key(b); });
    for (size_t j = 0; j < live.size(); ++j) rank[live[j]] = j;
    if (stage) ::steady::sort(stage->rows.begin(), stage->rows.end(), [&](const p2::RecordRow& a, const p2::RecordRow& b) { return rank[a.piece] < rank[b.piece]; });
    return live;
}

Applied apply(const std::vector<Join>& joins, Records& r) {
    Applied out;
    std::vector<EmitPiece>& P = *r.pieces;
    std::vector<size_t> live;                                 // contig number -> piece
    std::vector<int> number(P.size(), -1);
    for (size_t i = 0; i < P.size(); ++i) if (!P[i].drop) { number[i] = static_cast<int>(live.size()); live.push_back(i); }
    const int n = static_cast<int>(live.size());
    std::vector<int> next(2 * live.size(), -1), via(2 * live.size(), -1);
    for (size_t i = 0; i < joins.size(); ++i) {
        const Join& j = joins[i];
        if (!j.made() || j.x < 0 || j.y < 0 || j.x >= 2 * n || j.y >= 2 * n || next[j.x] >= 0 || next[j.y ^ 1] >= 0) continue;
        next[j.x] = j.y;
        next[j.y ^ 1] = j.x ^ 1;
        via[j.x] = via[j.y ^ 1] = static_cast<int>(i);
    }

    // ---- chains, from the lowest number on. One that runs into itself is written without the join into its lowest contig.
    std::vector<std::vector<int>> chains;
    std::vector<char> used(live.size(), 0);
    auto walkFrom = [&](int o) {
        std::vector<int> c;
        for (int u = o; u >= 0 && !used[u >> 1]; u = next[u]) { used[u >> 1] = 1; c.push_back(u); }
        const int last = c.back();
        if (next[last] == o) {
            ++out.closing;
            next[last] = next[o ^ 1] = via[last] = via[o ^ 1] = -1;
        }
        if (c.size() > 1) { ++out.records; out.joins += c.size() - 1; }
        chains.push_back(std::move(c));
    };
    for (int i = 0; i < n; ++i)
        if (!used[i]) {
            if (next[2 * i + 1] < 0) walkFrom(2 * i);
            else if (next[2 * i] < 0) walkFrom(2 * i + 1);
        }
    for (int i = 0; i < n; ++i) if (!used[i]) walkFrom(2 * i);

    // ---- links: the neighbour is proven, the bases between are not. A scaffold says so with N, if both ends are free.
    struct Tie { int x, y; size_t length; bool first; GapNote note; };
    const auto noteOf = [](const Join& j) {
        GapNote n = j.apart;
        if (n.measured) return n;
        n.measured = true;
        n.estimate = j.distance;
        n.kind = j.distance >= 1 ? GapNote::Length::Estimated : GapNote::Length::Unknown;
        return n;
    };
    std::vector<Tie> ties;
    std::vector<char> gone(P.size(), 0);                      // gaps (behind piece i) that a link with `first` puts aside
    {
        std::vector<char> taken(2 * live.size(), 0);
        for (int i = 0; i < 2 * n; ++i) taken[i] = next[i] >= 0;   // oriented contig i goes on behind its end
        const auto inside = [&](const Join& j) { return !j.made() && j.link && j.x >= 0 && j.y >= 0 && j.x < 2 * n && j.y < 2 * n; };
        // Pieces that one scaffold already holds, through its joins and the gaps that stay: a link among them
        // would close a ring, and the ring would be cut at a gap without a word.
        std::vector<size_t> held(P.size());
        for (size_t i = 0; i < P.size(); ++i) held[i] = i;
        auto top = [&](size_t a) { while (held[a] != a) a = held[a] = held[held[a]]; return a; };
        for (const auto& c : chains) for (const int o : c) held[top(live[o >> 1])] = top(live[c[0] >> 1]);
        for (size_t k = 0; k < joins.size(); ++k) {           // those that go before the gaps
            const Join& j = joins[k];
            if (!inside(j) || !j.first) continue;
            const auto unwritten = [&](int o) {               // behind the end of oriented contig o
                const size_t p = live[o >> 1], q = (o & 1) ? p - 1 : p + 1;
                return q < P.size() && P[q].scaffold == P[p].scaffold && P[q].drop;
            };
            if (taken[j.x] || taken[j.y ^ 1] || top(live[j.x >> 1]) == top(live[j.y >> 1]) || unwritten(j.x) || unwritten(j.y ^ 1)) { ++out.linksLeft; continue; }
            held[top(live[j.x >> 1])] = top(live[j.y >> 1]);
            taken[j.x] = taken[j.y ^ 1] = 1;
            ties.push_back({j.x, j.y, static_cast<size_t>(std::max(1, j.distance)), true, noteOf(j)});
            out.linked.push_back(k);
        }
        if (!ties.empty())
            for (size_t i = 0; i + 1 < P.size(); ++i) {
                if (P[i].scaffold != P[i + 1].scaffold) continue;
                const int a = number[i] < 0 ? -1 : 2 * number[i], b = number[i + 1] < 0 ? -1 : 2 * number[i + 1];   // a goes on with b
                if ((a >= 0 && next[a] >= 0) || (b >= 0 && next[b + 1] >= 0)) continue;   // a join speaks for one of them
                if ((a < 0 || !taken[a]) && (b < 0 || !taken[b + 1])) {
                    if (top(i) != top(i + 1)) { held[top(i)] = top(i + 1); continue; }    // kept
                    gone[i] = 1;                              // it would close a ring now
                    ++out.displaced;
                    continue;
                }
                gone[i] = 1;
                bool same = false;
                for (Tie& t : ties)
                    if ((t.x == a && t.y == b) || (t.x == b + 1 && t.y == a + 1)) {
                        same = true;
                        for (const GapNote& g : P[i + 1].gap) if (g.repeat >= 0) { t.note.repeat = g.repeat; t.note.copies = g.copies; }   // it is still between them
                    }
                ++(same ? out.renewed : out.displaced);
            }
        for (size_t i = 0; i + 1 < P.size(); ++i) {           // a gap of a scaffold is a claim already
            if (P[i].scaffold != P[i + 1].scaffold || gone[i]) continue;
            if (number[i] >= 0) taken[2 * number[i]] = 1;
            if (number[i + 1] >= 0) taken[2 * number[i + 1] + 1] = 1;
        }
        for (size_t i = 0; i + 1 < P.size(); ++i) {
            if (P[i].scaffold != P[i + 1].scaffold || gone[i]) continue;
            const bool back = number[i] < 0 || next[2 * number[i]] < 0, front = number[i + 1] < 0 || next[2 * number[i + 1] + 1] < 0;
            if (back && front) held[top(i)] = top(i + 1);
        }
        for (size_t k = 0; k < joins.size(); ++k) {
            const Join& j = joins[k];
            if (!inside(j) || j.first) continue;
            if (taken[j.x] || taken[j.y ^ 1] || top(live[j.x >> 1]) == top(live[j.y >> 1])) { ++out.linksLeft; continue; }
            held[top(live[j.x >> 1])] = top(live[j.y >> 1]);
            taken[j.x] = taken[j.y ^ 1] = 1;
            ties.push_back({j.x, j.y, static_cast<size_t>(std::max(1, j.distance)), false, noteOf(j)});
            out.linked.push_back(k);
        }
        out.links = ties.size();
    }
    if (out.joins == 0 && ties.empty()) return out;

    // ---- scaffolds a join touches are taken apart; the others stay as they are
    const size_t nScaffolds = r.scaffolds->size();
    std::vector<char> touched(nScaffolds, 0);
    for (const auto& c : chains) if (c.size() > 1) for (const int o : c) touched[P[live[o >> 1]].scaffold] = 1;
    for (const Tie& t : ties) touched[P[live[t.x >> 1]].scaffold] = touched[P[live[t.y >> 1]].scaffold] = 1;
    if (r.graph && r.paths->size() == nScaffolds) {           // the walk of every piece of theirs, as long as the scaffold tells it
        std::vector<GfaPath> paths(nScaffolds);
        for (size_t s = 0; s < nScaffolds; ++s) if (touched[s]) paths[s] = (*r.paths)[s];
        std::vector<EmitPiece> named = P;
        for (size_t i = 0; i < named.size(); ++i) named[i].name = std::to_string(i);
        AgpGfaStats ignored;
        for (GfaPath& w : contigPathsV2(*r.scaffolds, paths, *r.graph, named, ignored)) P[std::stoul(w.name)].walk = std::move(w.oriented);
        for (Tie& t : ties) {                                 // the repeat that parts the two, as in resolve.cpp
            const auto walkOf = [&](int o) { const std::vector<uint64_t>& w = P[live[o >> 1]].walk; return (o & 1) ? turnedWalk(w) : w; };
            const std::vector<uint64_t> x = walkOf(t.x), y = walkOf(t.y);
            if (t.note.repeat >= 0 || x.empty() || y.empty()) continue;
            const double slack = 3.0 * t.note.spread + 20.0;
            const RepeatBetween f = repeatBetween(*r.graph, x.back(), y.front(), t.note.estimate - slack, t.note.estimate + slack);
            t.note.repeat = f.unitig;
            t.note.copies = f.copies;
        }
    }

    std::vector<Element> E;
    std::vector<int> holds(P.size(), -1);                     // piece -> element
    std::vector<char> frontOut(P.size(), 0), backOut(P.size(), 0);   // which end of the element an end of the piece is: 1 front, 2 back, 0 inside
    for (const auto& c : chains) {
        if (!touched[P[live[c[0] >> 1]].scaffold]) continue;
        Element e;
        std::vector<long> starts;
        auto text = [&](int o) { const std::string& s = P[live[o >> 1]].seq; return (o & 1) ? turned(s) : s; };
        const EmitPiece &a = P[live[c.front() >> 1]], &b = P[live[c.back() >> 1]];
        e.rec = a;
        e.rec.seq = spell(c, via, joins, true, text, &e.seams, &starts);
        if (c.size() > 1 || (c[0] & 1)) {
            e.rec.cutFrontSeq = (c.front() & 1) ? turned(a.cutBackSeq) : a.cutFrontSeq;
            e.rec.cutBackSeq = (c.back() & 1) ? turned(b.cutFrontSeq) : b.cutBackSeq;
            const std::vector<uint64_t> w = (c.front() & 1) ? turnedWalk(a.walk) : a.walk;
            e.rec.walk = c.size() > 1 && r.graph ? follow(w, a.seq.size(), e.rec.seq, *r.graph) : w;
            if (c.size() > 1 && !e.rec.walk.empty()) ++out.walks;
        }
        double bases = 0, sum = 0;
        for (size_t i = 0; i < c.size(); ++i) {
            const size_t p = live[c[i] >> 1];
            const long l = static_cast<long>(P[p].seq.size());
            const Join *before = i ? &joins[via[c[i - 1]]] : nullptr, *behind = i + 1 < c.size() ? &joins[via[c[i]]] : nullptr;
            const long from = before ? (before->y == c[i] ? before->fromY() : before->fromX()) : 0;
            const long to = behind ? l - (behind->x == c[i] ? behind->fromX() : behind->fromY()) : l;
            if (c[i] & 1) e.members.push_back({p, -1, starts[i] + l - 1, l - to, l - from});
            else e.members.push_back({p, 1, starts[i], from, to});
            bases += static_cast<double>(l);
            sum += P[p].cov * static_cast<double>(l);
            holds[p] = static_cast<int>(E.size());
            const char front = i == 0 ? 1 : 0, back = i + 1 == c.size() ? 2 : 0;
            frontOut[p] = (c[i] & 1) ? back : front;
            backOut[p] = (c[i] & 1) ? front : back;
        }
        if (c.size() > 1 && bases > 0) e.rec.cov = sum / bases;
        E.push_back(std::move(e));
    }
    for (size_t i = 0; i < P.size(); ++i)
        if (P[i].drop && touched[P[i].scaffold]) {
            Element e;
            e.rec = P[i];
            e.members.push_back({i, 1, 0, 0, static_cast<long>(P[i].seq.size())});
            holds[i] = static_cast<int>(E.size());
            frontOut[i] = 1;
            backOut[i] = 2;
            E.push_back(std::move(e));
        }

    // ---- the gaps of those scaffolds: kept between free ends, closed by a chain that runs across, cut where a join says otherwise
    struct Gap { int to = -1; size_t length = 0; GapNotes notes; };   // to: 2 * element + (1: its back); notes: as EmitPiece::gap for who comes from there
    std::vector<Gap> gaps(2 * E.size());
    for (size_t i = 0; i + 1 < P.size(); ++i) {
        const EmitPiece &a = P[i], &b = P[i + 1];
        if (a.scaffold != b.scaffold || !touched[a.scaffold] || gone[i]) continue;
        const int ea = holds[i], eb = holds[i + 1];
        if (ea == eb) {                                       // one contig now: does it run from a to b as the scaffold did?
            const Member *ma = nullptr, *mb = nullptr;
            for (const Member& m : E[ea].members) { if (m.piece == i) ma = &m; if (m.piece == i + 1) mb = &m; }
            const bool along = ma->sign == mb->sign && (ma->sign > 0) == (ma->shift < mb->shift);
            ++(along ? out.gapsClosed : out.gapsCut);
        } else if (!backOut[i] || !frontOut[i + 1]) {
            ++out.gapsCut;
        } else {
            const int u = 2 * ea + (backOut[i] == 2), v = 2 * eb + (frontOut[i + 1] == 2);
            const size_t length = b.objBegin - a.objEnd;
            gaps[u] = {v, length, notesTurned(b.gap, length)};
            gaps[v] = {u, length, b.gap};
        }
    }
    for (const Tie& t : ties) {                               // behind x, before y
        const size_t a = live[t.x >> 1], b = live[t.y >> 1];
        const char ox = (t.x & 1) ? frontOut[a] : backOut[a], oy = (t.y & 1) ? backOut[b] : frontOut[b];
        const int u = 2 * holds[a] + (ox == 2), v = 2 * holds[b] + (oy == 2);
        size_t length = t.length;
        GapNote note = t.note;
        if (t.first) {                                        // the scaffold shows the trimmed bases before and behind the N
            const EmitPiece &p = E[holds[a]].rec, &q = E[holds[b]].rec;
            const size_t shown = (ox == 2 ? p.cutBackSeq : p.cutFrontSeq).size() + (oy == 2 ? q.cutBackSeq : q.cutFrontSeq).size();
            if (shown > 0) length = std::max(std::min(length, kShortestGap), length > shown ? length - shown : 0);
            note.estimate -= static_cast<int>(shown);
            if (note.kind == GapNote::Length::Estimated && note.estimate < 1) note.kind = GapNote::Length::Unknown;
        }
        note.at = note.length = length;
        gaps[u] = {v, length, {note}};
        gaps[v] = {u, length, {note}};
    }

    // ---- new scaffolds
    struct Scaffold {
        std::vector<size_t> elements;                         // of E, turned as needed
        std::vector<size_t> between;                          // N before each
        size_t old = 0;                                       // one that is taken over whole
        bool whole = true;
        std::string text, tag;
        double cov = 0;
        size_t block = 0, place = 0;
        int phase = 1;
    };
    std::vector<Scaffold> S;
    for (size_t s = 0; s < nScaffolds; ++s) {
        if (touched[s]) continue;
        Scaffold x;
        x.old = x.place = s;
        x.text = std::move((*r.scaffolds)[s]);
        x.tag = (*r.tags)[s];
        x.cov = (*r.covs)[s];
        x.block = (*r.blocks)[s];
        x.phase = (*r.phases)[s];
        S.push_back(std::move(x));
    }
    std::vector<size_t> block(r.groups + 3);                  // plasmid groups that a join ties together are one
    for (size_t b = 0; b < block.size(); ++b) block[b] = b;
    auto root = [&](size_t b) { while (block[b] != b) b = block[b]; return b; };
    std::vector<char> done(E.size(), 0);
    auto component = [&](size_t start) {                      // elements with their orientation, from a free end on
        std::vector<std::pair<size_t, bool>> v;               // element, turned
        int in = 2 * static_cast<int>(start);                 // the end it is entered by
        for (std::set<size_t> seen{start}; gaps[in].to >= 0;) {   // back to a free end; a ring is cut where the way back meets its start
            const int from = gaps[in].to;
            if (!seen.insert(static_cast<size_t>(from >> 1)).second) { gaps[from].to = -1; gaps[in].to = -1; break; }
            in = from ^ 1;
        }
        for (;;) {
            const size_t e = static_cast<size_t>(in >> 1);
            done[e] = 1;
            v.push_back({e, (in & 1) != 0});
            if (gaps[in ^ 1].to < 0) break;
            in = gaps[in ^ 1].to;
        }
        return v;
    };
    for (size_t start = 0; start < E.size(); ++start) {
        if (done[start]) continue;
        std::vector<std::pair<size_t, bool>> v = component(start);
        size_t lead = v.size();                               // the longest contig keeps its direction, a joined one before others
        for (size_t i = 0; i < v.size(); ++i) {
            const Element& e = E[v[i].first];
            if (e.rec.drop) continue;
            if (lead == v.size() || std::make_pair(e.members.size() > 1, e.rec.seq.size()) >
                                    std::make_pair(E[v[lead].first].members.size() > 1, E[v[lead].first].rec.seq.size())) lead = i;
        }
        if (lead == v.size()) continue;                       // nothing in it is written
        if (v[lead].second) {
            std::reverse(v.begin(), v.end());
            for (auto& x : v) x.second = !x.second;
        }
        Scaffold x;
        x.whole = false;
        double bases = 0, sum = 0, chromosome = 0, plasmid = 0;
        std::map<size_t, double> inBlock;
        std::set<std::string> tags;
        size_t longest = 0, first = 0;
        std::vector<size_t> grouped;                          // plasmid groups of its members
        for (size_t i = 0; i < v.size(); ++i) {
            Element& e = E[v[i].first];
            const int in = 2 * static_cast<int>(v[i].first) + (v[i].second ? 1 : 0);
            x.between.push_back(i ? gaps[in].length : 0);
            if (v[i].second) turnElement(e);
            e.rec.gap = i ? gaps[in].notes : GapNotes();
            x.text.append(x.between.back(), 'N');
            e.rec.objBegin = x.text.size();
            x.text += e.rec.cutFrontSeq + e.rec.seq + e.rec.cutBackSeq;
            e.rec.objEnd = x.text.size();
            x.elements.push_back(v[i].first);
            for (const Member& m : e.members) {
                const size_t s = P[m.piece].scaffold, l = P[m.piece].seq.size();
                const std::string tag = p2::dropCircular((*r.tags)[s]);
                bases += static_cast<double>(l);
                sum += (*r.covs)[s] * static_cast<double>(l);
                inBlock[(*r.blocks)[s]] += static_cast<double>(l);
                if (tag.compare(0, 4, "_chr") == 0) chromosome += static_cast<double>(l);
                if (tag.compare(0, 5, "_plas") == 0) plasmid += static_cast<double>(l);
                tags.insert(tag);
                if (l > longest) { longest = l; x.phase = (*r.phases)[s]; x.place = s; }
                const size_t b = (*r.blocks)[s];
                if (b >= 1 && b <= r.groups) grouped.push_back(b);
            }
        }
        x.cov = bases > 0 ? sum / bases : 0;
        // The molecule: chromosome or plasmid by the bases that were called; the plasmid group with most of them.
        size_t group = 0;
        for (const auto& b : inBlock) if (b.first >= 1 && b.first <= r.groups && (!group || b.second > inBlock[group])) group = b.first;
        if (tags.size() == 1 && inBlock.size() == 1) { x.tag = *tags.begin(); x.block = inBlock.begin()->first; }
        else if (chromosome > 0 && chromosome >= plasmid) { x.tag = "_chr"; x.block = 0; }
        else if (plasmid > 0) { x.tag = group ? "_plas_" + std::to_string(group) : "_plas"; x.block = group ? group : r.groups + 1; }
        else { x.tag = "_unk"; x.block = r.groups + 2; }
        if (x.block != 0) x.phase = 1;
        if (x.block != 0)                                     // a chromosomal molecule ties no plasmids together
            for (const size_t b : grouped) {
                if (first) block[std::max(root(first), root(b))] = std::min(root(first), root(b));
                first = b;
            }
        S.push_back(std::move(x));
    }

    // ---- plasmid groups numbered by size again, then the order of the file
    std::map<size_t, size_t> size;
    for (Scaffold& x : S) if (x.block >= 1 && x.block <= r.groups) { x.block = root(x.block); size[x.block] += x.text.size(); }
    std::vector<std::pair<size_t, size_t>> bySize(size.begin(), size.end());
    ::steady::sort(bySize.begin(), bySize.end(), [](const auto& a, const auto& b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
    std::vector<size_t> groupNow(r.groups + 3, 0);
    for (size_t i = 0; i < bySize.size(); ++i) groupNow[bySize[i].first] = i + 1;
    for (size_t g = 1; g <= r.groups; ++g) if (root(g) != g) groupNow[g] = groupNow[root(g)];
    for (Scaffold& x : S) {
        if (x.block > r.groups) x.block = x.block - r.groups + bySize.size();
        else if (x.block) { x.block = groupNow[x.block]; x.tag = withGroup(x.tag, x.block); }
    }
    r.groups = bySize.size();
    std::stable_sort(S.begin(), S.end(), [](const Scaffold& a, const Scaffold& b) {
        if (a.block != b.block) return a.block < b.block;
        if (a.phase != b.phase) return a.phase < b.phase;
        if (a.phase == 0) return a.place < b.place;
        if (a.text.size() != b.text.size()) return a.text.size() > b.text.size();
        return a.text < b.text;
    });

    // ---- write everything back
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks, scaffoldNow(nScaffolds, 0);
    std::vector<int> phases;
    struct Now { int sign = 1; long shift = 0, from = 0, to = 0; size_t scaffold = 0; bool front = false, back = false; };
    std::vector<Now> now(P.size());                           // where the bases of an old piece stand in its new scaffold
    std::vector<size_t> pieceNow(P.size(), SIZE_MAX);
    out.moved.resize(P.size());
    std::vector<std::pair<size_t, const Element*>> joined;    // new pieces that hold joins
    std::vector<std::vector<size_t>> ofScaffold(nScaffolds);
    for (size_t i = 0; i < P.size(); ++i) ofScaffold[P[i].scaffold].push_back(i);
    for (Scaffold& x : S) {
        const size_t s = scaffolds.size();
        if (x.whole) {
            scaffoldNow[x.old] = s;
            for (const size_t i : ofScaffold[x.old]) {
                pieceNow[i] = pieces.size();
                out.moved[i] = {pieces.size(), 1, 0, 0, static_cast<long>(P[i].seq.size())};
                pieces.push_back(std::move(P[i]));
                pieces.back().scaffold = s;
                pieces.back().tag = withGroup(pieces.back().tag, x.block);
            }
            paths.push_back(x.old < r.paths->size() ? std::move((*r.paths)[x.old]) : GfaPath());
        } else {
            for (size_t i = 0; i < x.elements.size(); ++i) {
                Element& e = E[x.elements[i]];
                e.rec.scaffold = s;
                e.rec.ordinal = i;
                e.rec.piecesInScaffold = x.elements.size();
                e.rec.tag = x.tag;
                const long base = static_cast<long>(e.rec.objBegin + e.rec.cutFrontSeq.size());
                for (size_t m = 0; m < e.members.size(); ++m) {
                    const Member& k = e.members[m];
                    const long low = k.sign > 0 ? k.shift : k.shift - static_cast<long>(P[k.piece].seq.size()) + 1;
                    now[k.piece] = {k.sign, base + k.shift, k.from, k.to, s, low == 0,
                                    low + static_cast<long>(P[k.piece].seq.size()) == static_cast<long>(e.rec.seq.size())};
                    pieceNow[k.piece] = pieces.size();
                    out.moved[k.piece] = {pieces.size(), k.sign, k.shift, k.from, k.to};
                }
                if (e.members.size() > 1) joined.push_back({pieces.size(), &e});
                pieces.push_back(e.rec);
            }
            paths.emplace_back();                             // the walks are with the pieces
        }
        scaffolds.push_back(std::move(x.text));
        tags.push_back(std::move(x.tag));
        covs.push_back(x.cov);
        blocks.push_back(x.block);
        phases.push_back(x.phase);
    }

    // ---- bases written as N: the sites move with their bases; those a junction replaced are gone, its own are added
    if (r.uncertain) {
        std::vector<certainty::Site>& sites = *r.uncertain;   // rewritten where it stands: of a large metagenome it has gigabytes
        std::vector<certainty::Site> added;                   // by the junctions
        size_t stay = 0;
        std::vector<std::string> judged = scaffolds;
        for (size_t s = 0; s < nScaffolds && s < r.judged->size(); ++s) if (!touched[s]) judged[scaffoldNow[s]] = std::move((*r.judged)[s]);
        std::set<std::pair<size_t, size_t>> unknown;          // where a junction stands in place of letters that nobody knew
        for (size_t each = 0; each < sites.size(); ++each) {
            certainty::Site y = sites[each];
            if (y.record >= nScaffolds) continue;
            if (!touched[y.record]) { y.record = scaffoldNow[y.record]; sites[stay++] = y; continue; }
            const std::string& old = (*r.judged)[y.record];
            for (const size_t i : ofScaffold[y.record]) {
                const EmitPiece& p = P[i];
                if (y.position < p.objBegin || y.position >= p.objEnd || pieceNow[i] == SIZE_MAX) continue;
                const long f = static_cast<long>(p.cutFrontSeq.size()), l = static_cast<long>(p.seq.size());
                long at = static_cast<long>(y.position - p.objBegin) - f;
                if (old.compare(p.objBegin, p.objEnd - p.objBegin, p.cutFrontSeq + p.seq + p.cutBackSeq) != 0) {   // edited since
                    const size_t q = certainty::locate(p.seq, old, y.position, p.objBegin + p.cutFrontSeq.size());
                    if (q == std::string::npos) break;
                    at = static_cast<long>(q);
                }
                const Now& w = now[i];
                if (at < 0 || at >= l) {                      // in a part the trim took away: still there at an outer end only
                    const bool outer = (at < 0) == (w.sign > 0) ? w.front : w.back;
                    if (!outer) break;
                } else {
                    if (at < w.from || at >= w.to) {          // replaced by the junction
                        if (y.placeholder) unknown.insert({w.scaffold, static_cast<size_t>(w.sign * at + w.shift)});
                        break;
                    }
                    if ((at == 0 || at == l - 1) && y.action == certainty::Action::Mask) y.action = certainty::Action::Doubt;   // no contig ended with N
                }
                y.record = w.scaffold;
                y.position = static_cast<size_t>(w.sign * at + w.shift);
                if (w.sign < 0) certainty::turn(y);
                sites[stay++] = y;
                break;
            }
        }
        sites.resize(stay);
        for (const auto& x : joined) {
            const EmitPiece& p = pieces[x.first];
            for (const Seam& m : x.second->seams) {
                std::string t = m.j->junction.substr(m.j->cut, m.j->bases());
                if (m.turned) t = turned(t);
                for (size_t b = 0; b < t.size(); ++b) {
                    if (t[b] != 'N') continue;
                    certainty::Site y;
                    y.record = p.scaffold;
                    y.position = p.objBegin + p.cutFrontSeq.size() + m.at + b;
                    y.written = scaffolds[y.record][y.position];
                    y.action = certainty::Action::Mask;
                    y.wrong = 0.5;
                    const size_t inJoin = static_cast<size_t>(m.j->cut) + (m.turned ? t.size() - 1 - b : b);
                    y.placeholder = std::find(m.j->unknown.begin(), m.j->unknown.end(), inJoin) != m.j->unknown.end() || unknown.count({y.record, y.position}) > 0;
                    y.offReads = m.j->offReads;
                    added.push_back(y);
                }
            }
        }
        certainty::sortSites(sites);
        sites.erase(std::unique(sites.begin(), sites.end(), [](const certainty::Site& a, const certainty::Site& b) {
            return a.record == b.record && a.position == b.position;
        }), sites.end());
        certainty::addSites(sites, std::move(added));         // where a base brought its own site along, that one stays
        r.judged->swap(judged);
    }

    // ---- the record stage's rows: one per written piece, in their order
    if (r.recordStage) {
        std::vector<int> rowOf(P.size(), -1);
        for (size_t i = 0; i < r.recordStage->rows.size(); ++i) if (r.recordStage->rows[i].piece < P.size()) rowOf[r.recordStage->rows[i].piece] = static_cast<int>(i);
        std::vector<std::vector<size_t>> from(pieces.size());
        for (size_t i = 0; i < P.size(); ++i) if (pieceNow[i] != SIZE_MAX) from[pieceNow[i]].push_back(i);
        std::vector<p2::RecordRow> rows;
        for (size_t i = 0; i < pieces.size(); ++i) {
            if (pieces[i].drop) continue;
            const p2::RecordRow* best = nullptr;
            std::string lr;
            for (const size_t p : from[i])
                if (rowOf[p] >= 0) {
                    const p2::RecordRow& x = r.recordStage->rows[rowOf[p]];
                    if (!best || x.lenAfter > best->lenAfter) best = &x;
                    if (lr.empty()) lr = x.lr;
                }
            p2::RecordRow row;
            if (from[i].size() == 1 && best) row = *best;
            else {
                if (best) { row.oldTag = best->oldTag; row.phixFrac = best->phixFrac; }
                row.verdict = "-";
                row.topology = "linear";
                row.edit = "joined";
                row.lenBefore = row.lenAfter = pieces[i].seq.size();
                row.lr = lr;
            }
            row.piece = i;
            rows.push_back(std::move(row));
        }
        r.recordStage->rows.swap(rows);
        std::vector<p2::EditRow> edits;
        for (p2::EditRow e : r.recordStage->edits)
            if (e.piece < P.size() && pieceNow[e.piece] != SIZE_MAX) {
                const size_t old = e.piece;
                e.piece = pieceNow[old];
                if (e.bases > 0 && touched[P[old].scaffold]) {       // the bases of the edit, where they stand now
                    const Now& w = now[old];
                    const EmitPiece& q = pieces[e.piece];
                    const long base = static_cast<long>(q.objBegin + q.cutFrontSeq.size()), l = static_cast<long>(q.seq.size());
                    long a = w.sign * static_cast<long>(e.start) + w.shift - base, b = w.sign * static_cast<long>(e.end) + w.shift - base;
                    if (w.sign < 0) { std::swap(a, b); ++a; ++b; }
                    e.start = static_cast<size_t>(std::min(l, std::max(0L, a)));
                    e.end = static_cast<size_t>(std::min(l, std::max(0L, b)));
                }
                edits.push_back(e);
            }
        r.recordStage->edits.swap(edits);
    }
    for (const auto& x : joined)
        for (const Seam& m : x.second->seams) {
            const size_t l = static_cast<size_t>(m.j->bases());
            out.spots.push_back({x.first, m.at, l, static_cast<size_t>(m.j - joins.data()), m.j->road == Road::Ends, m.turned});
            out.editPieces.push_back(x.first);
            char sure[80];
            int n = std::snprintf(sure, sizeof(sure), ":p=%.4f", m.j->p);
            if (m.j->way >= 0) n += std::snprintf(sure + n, sizeof(sure) - static_cast<size_t>(n), ":way=%.4f", m.j->way);
            if (m.j->letter >= 0) std::snprintf(sure + n, sizeof(sure) - static_cast<size_t>(n), ":letter=%.4f", m.j->letter);
            out.editRows.push_back(std::string("OP\tjoin:") + roadName(m.j->road) + ":gap=" + std::to_string(m.j->gap) +
                                   (m.j->road == Road::Ends ? std::string(sure) : ":reads=" + std::to_string(m.j->reads) + ":pairs=" + std::to_string(m.j->pairs)) +
                                   "\t" + std::to_string(m.at) + "\t" + std::to_string(m.at + l) + "\t" + std::to_string(l));
        }
    P.swap(pieces);
    r.scaffolds->swap(scaffolds);
    r.tags->swap(tags);
    r.covs->swap(covs);
    r.paths->swap(paths);
    r.blocks->swap(blocks);
    r.phases->swap(phases);
    return out;
}

namespace {

// A piece without its letters.
EmitPiece bare(EmitPiece& p) {
    std::string seq;
    struct Back { std::string &a, &b; ~Back() { a.swap(b); } } back{seq, p.seq};
    seq.swap(p.seq);
    return p;
}

// A copy of everything apply() writes to.
struct Saved {
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags, judged;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks;
    std::vector<int> phases;
    size_t groups;
    p2::RecordStageResult stage;
    const bool longOne;                                       // the list: then it is packed
    std::vector<certainty::Site> uncertain;
    certainty::PackedSites packed;
    PackedTexts letters;                                      // many: of textsOf(), and pieces, scaffolds and judged have none
    size_t nScaffolds = 0, nJudged = 0;
    explicit Saved(const Records& r)
        : tags(*r.tags), covs(*r.covs), paths(*r.paths), blocks(*r.blocks),
          phases(*r.phases), groups(r.groups), longOne(certainty::longList(*r.uncertain)) {
        if (longOne) packed = certainty::PackedSites(*r.uncertain);
        else uncertain = *r.uncertain;
        if (r.recordStage) stage = *r.recordStage;
        const std::vector<std::string*> texts = textsOf(r);
        size_t n = 0;
        for (const std::string* s : texts) n += s->size();
        if (!longTexts(n)) { pieces = *r.pieces; scaffolds = *r.scaffolds; judged = *r.judged; return; }
        letters = PackedTexts(std::vector<const std::string*>(texts.begin(), texts.end()));
        pieces.reserve(r.pieces->size());
        for (EmitPiece& p : *r.pieces) pieces.push_back(bare(p));
        nScaffolds = r.scaffolds->size();
        nJudged = r.judged->size();
    }
    void restore(Records& r) const {
        if (letters.size() > 0) {                             // the old ones go first
            for (std::string* s : textsOf(r)) std::string().swap(*s);
            *r.pieces = pieces;
            r.scaffolds->resize(nScaffolds);
            r.judged->resize(nJudged);
            const std::vector<std::string*> texts = textsOf(r);
            for (size_t i = 0; i < texts.size(); ++i) *texts[i] = letters.at(i);
        } else { *r.pieces = pieces; *r.scaffolds = scaffolds; *r.judged = judged; }
        *r.tags = tags; *r.covs = covs; *r.paths = paths; *r.blocks = blocks;
        *r.phases = phases; r.groups = groups;
        if (!longOne) *r.uncertain = uncertain;
        else {                                                // not two of them at a time
            std::vector<certainty::Site>().swap(*r.uncertain);
            if (!packed.into(*r.uncertain)) throw std::bad_alloc();
        }
        if (r.recordStage) *r.recordStage = stage;
    }
};

// Shown as a letter in doubt, for whatever reason (certainty::inDoubt() asks for its chance).
bool marked(const certainty::Site& y) {
    return y.action == certainty::Action::Mask || y.action == certainty::Action::Doubt || y.action == certainty::Action::Unseen;
}

// Share of doubted bases within `near` of the ends of the contigs: what this library leaves uncertain at thin places.
double usualDoubt(const Records& r, int near) {
    double bases = 1, doubts = 1;
    std::map<size_t, std::vector<std::pair<size_t, size_t>>> zones;
    for (const EmitPiece& p : *r.pieces) {
        if (p.drop) continue;
        const size_t a = p.objBegin + p.cutFrontSeq.size(), b = a + p.seq.size(), w = static_cast<size_t>(near);
        if (b - a <= 2 * w) zones[p.scaffold].push_back({a, b});
        else { zones[p.scaffold].push_back({a, a + w}); zones[p.scaffold].push_back({b - w, b}); }
    }
    for (const auto& z : zones) for (const auto& v : z.second) bases += static_cast<double>(v.second - v.first);
    for (const certainty::Site& y : *r.uncertain) {
        const auto z = zones.find(y.record);
        if (z == zones.end() || !certainty::inDoubt(y)) continue;
        for (const auto& v : z->second) if (y.position >= v.first && y.position < v.second) { ++doubts; break; }
    }
    return std::min(1.0, doubts / bases);
}

}  // namespace

bool joinLetters() { return env::on("TESSERACT_JOIN_LETTERS", false); }
bool agreedLetters() { return env::on("TESSERACT_LAYER_AGREED", false); }

std::vector<certainty::Site> answered(const Zones& zones, std::vector<certainty::Site> fresh, Records& r, Review& v) {
    std::vector<certainty::Site>& known = *r.uncertain;
    std::map<size_t, std::vector<size_t>> piecesOf;           // by scaffold, those of a place that is asked
    const auto open = [&](const certainty::Site& y) {
        if (y.action != certainty::Action::Mask || (y.best != 'N' && !y.placeholder)) return false;
        const auto z = zones.find(y.record);
        if (z != zones.end()) for (const Zone& q : z->second) if (y.position >= q.from && y.position < q.to) return true;
        return false;
    };
    for (const certainty::Site& y : known) if (open(y)) piecesOf[y.record];
    for (size_t i = 0; i < r.pieces->size(); ++i) if (!(*r.pieces)[i].drop) if (const auto p = piecesOf.find((*r.pieces)[i].scaffold); p != piecesOf.end()) p->second.push_back(i);
    for (certainty::Site& y : known) {
        if (open(y)) {
            const auto now = std::lower_bound(fresh.begin(), fresh.end(), y, [](const certainty::Site& a, const certainty::Site& b) { return std::tie(a.record, a.position) < std::tie(b.record, b.position); });
            if (now != fresh.end() && now->record == y.record && now->position == y.position) {
                bool written = false;
                if (certainty::agreed(*now))
                    for (const size_t i : piecesOf[y.record]) {
                        EmitPiece& p = (*r.pieces)[i];
                        const size_t begin = p.objBegin + p.cutFrontSeq.size();
                        if (y.position < begin || y.position >= begin + p.seq.size()) continue;
                        p.seq[y.position - begin] = (*r.scaffolds)[y.record][y.position] = (*r.judged)[y.record][y.position] = now->best;
                        now->action = certainty::Action::Keep;
                        written = true;
                        ++v.agreed;
                        break;
                    }
                if (written) {
                    certainty::closeSite(y, *now);
                    continue;
                }
                if (now->action == certainty::Action::Keep && y.placeholder) now->action = certainty::Action::Mask;
                else if (now->action == certainty::Action::Keep && joinLetters()) {       // the letter that the solver guessed stands: the table names it
                    certainty::closeSite(y, *now);
                    y.kept = true;
                    ++v.kept;
                    continue;
                }
            }
        }
    }
    fresh.erase(std::remove_if(fresh.begin(), fresh.end(), [](const certainty::Site& y) { return y.action == certainty::Action::Keep; }), fresh.end());
    if (v.agreed) std::fprintf(stderr, "[join-letters] open letters that two molecules or more agree on: %zu written\n", v.agreed);
    if (v.kept) std::fprintf(stderr, "[join-letters] open letters that stand as guessed: %zu\n", v.kept);
    return fresh;
}

void renew(const Zones& zones, const std::vector<certainty::Site>& fresh, std::vector<certainty::Site>& uncertain, Review& v, bool ask) {
    auto inZone = [&](const certainty::Site& y) {
        const auto z = zones.find(y.record);
        if (z != zones.end()) for (const Zone& q : z->second) if (y.position >= q.from && y.position < q.to) return true;
        return false;
    };
    const bool held = certainty::smallLetters() == 2;
    // What holds the place is no letter because it was judged once more; and what a join read off reads of another copy is none either.
    const auto nobodys = [](certainty::Site& y, const certainty::Site& before) {
        const bool unseen = y.action == certainty::Action::Unseen;
        if (unseen) y.wrong = before.wrong;
        y.offReads = before.offReads;
        y.placeholder = before.placeholder || (unseen && before.offReads);
        if (y.placeholder && !before.placeholder) fired::add(fired::JoinNobodys);
    };
    // The rows of the zones; all others stay where they stand, for there may be tens of millions of them.
    std::map<std::pair<size_t, size_t>, certainty::Site> now, own;
    certainty::sortSites(uncertain);
    size_t stay = 0;
    for (size_t each = 0; each < uncertain.size(); ++each) {
        const certainty::Site y = uncertain[each];
        if (!inZone(y)) {
            if (stay > 0 && uncertain[stay - 1].record == y.record && uncertain[stay - 1].position == y.position) --stay;      // one row for a place
            uncertain[stay++] = y;
            continue;
        }
        // The reads across did not settle this base; or it is an A that holds the place of an unknown one, whatever a judgement before this one found there.
        if (y.best == 'N' || y.placeholder) (ask || (held && y.placeholder) ? own : now)[{y.record, y.position}] = y;
        else if (y.closed) now[{y.record, y.position}] = y;   // its row stays, unless the reads doubt it now
    }
    for (certainty::Site y : fresh) {
        if (!inZone(y)) continue;
        const auto old = now.find({y.record, y.position});
        if (old != now.end() && !old->second.closed) {
            if (!marked(y)) continue;
            nobodys(y, old->second);
            y.action = certainty::Action::Mask;
        }
        if (const auto open = own.find({y.record, y.position}); open != own.end() && (certainty::inDoubt(y) || (open->second.placeholder && y.forWritten == 0))) {
            nobodys(y, open->second);
            y.action = certainty::Action::Mask;
            ++v.open;
        }
        now[{y.record, y.position}] = y;
        ++v.sites;
        v.masked += y.action == certainty::Action::Mask && certainty::inDoubt(y);
    }
    v.asked += own.size();
    if (!own.empty()) std::fprintf(stderr, "[join-letters] asked=%zu open=%zu\n", v.asked, v.open);
    uncertain.resize(stay);
    std::vector<certainty::Site> zoned;
    for (const auto& y : now) zoned.push_back(y.second);
    certainty::addSites(uncertain, std::move(zoned));
}

std::vector<certainty::Stretch> stretchesOf(const Zones& zones) {
    std::vector<certainty::Stretch> all;
    for (const auto& z : zones) for (const Zone& q : z.second) all.push_back({z.first, q.from, q.to});
    return all;
}

Zones around(const Applied& done, const Records& r, int near) {
    Zones zones;
    for (const Applied::Spot& t : done.spots) {
        const EmitPiece& p = (*r.pieces)[t.piece];
        const size_t base = p.objBegin + p.cutFrontSeq.size(), a = base + t.at, b = a + t.length, w = static_cast<size_t>(near);
        zones[p.scaffold].push_back({a - std::min(w, t.at), std::min(b + w, base + p.seq.size())});
    }
    for (const Applied::Letter& t : done.changed) {
        const EmitPiece& p = (*r.pieces)[t.piece];
        const size_t at = p.objBegin + p.cutFrontSeq.size() + t.at;
        zones[p.scaffold].push_back({at, at + 1});
    }
    return zones;
}

std::vector<size_t> review(const Applied& done, Records& r, const std::vector<certainty::Site>& fresh, int near, double usual, Review& v) {
    const bool small = certainty::smallLetters() != 0;
    std::vector<size_t> refused;
    auto from = [&](size_t s, const std::vector<certainty::Site>& all) {
        return std::lower_bound(all.begin(), all.end(), s, [](const certainty::Site& y, size_t q) { return y.record < q; });
    };
    for (const Applied::Spot& t : done.spots) {
        const EmitPiece& p = (*r.pieces)[t.piece];
        const size_t a = p.objBegin + p.cutFrontSeq.size() + t.at, b = a + t.length;
        std::set<size_t> open, own;                           // of the bases between the two contigs; those the join itself leaves open
        bool blank = false;
        for (auto y = from(p.scaffold, *r.uncertain); y != r.uncertain->end() && y->record == p.scaffold; ++y)
            if (y->position >= a && y->position < b && y->best == 'N' && certainty::inDoubt(*y)) (t.weighed ? own : open).insert(y->position);
        for (auto y = from(p.scaffold, fresh); y != fresh.end() && y->record == p.scaffold; ++y) {
            if (y->position < a || y->position >= b || !certainty::inDoubt(*y) || own.count(y->position)) continue;
            if (small && certainty::borne(*y)) continue;      // the solver knows what the letters of one molecule are worth, and no read speaks against them
            blank |= y->action == certainty::Action::Unseen;
            if (!t.weighed || y->action != certainty::Action::Doubt) open.insert(y->position);
        }
        const double mean = usual * static_cast<double>(t.length);
        double below = 0;                                     // chance of fewer doubts than these
        for (size_t k = 0; k < open.size(); ++k) below += std::exp(-mean + static_cast<double>(k) * std::log(mean) - std::lgamma(static_cast<double>(k) + 1));
        if (blank || (open.size() >= 2 && 1 - below < 1 / kLossRatio)) refused.push_back(t.join);
    }
    if (!refused.empty()) return refused;
    const Zones zones = around(done, r, near);
    if (agreedLetters()) renew(zones, answered(zones, fresh, r, v), *r.uncertain, v, joinLetters());
    else renew(zones, fresh, *r.uncertain, v, joinLetters());
    return refused;
}

void follow(Applied& before, const std::vector<std::vector<Applied::Moved>>& moved) {
    std::vector<std::string> rows;
    std::vector<size_t> pieces;
    for (size_t i = 0; i < before.editRows.size(); ++i) {
        const std::string& row = before.editRows[i];
        const size_t t2 = row.find('\t', row.find('\t') + 1), t3 = row.find('\t', t2 + 1), t4 = row.find('\t', t3 + 1);
        const long s = std::stol(row.substr(t2 + 1, t3 - t2 - 1)), e = std::stol(row.substr(t3 + 1, t4 - t3 - 1));
        for (const Applied::Moved& m : moved[before.editPieces[i]]) {
            if (m.piece == SIZE_MAX) continue;
            const long from = std::max(s, m.from), to = std::min(e, m.to);
            if (s < e ? from >= to : s < m.from || s > m.to) continue;
            const long a = m.sign > 0 ? from + m.shift : m.shift - to + 1, length = std::max(0L, to - from);
            const bool whole = from == s && to == e;              // then the count of bases stays: it need not be the length of the stretch
            rows.push_back(row.substr(0, t2 + 1) + std::to_string(a) + "\t" + std::to_string(a + length) + "\t" + (whole ? row.substr(t4 + 1) : std::to_string(length)));
            pieces.push_back(m.piece);
            if (s >= e) break;                                // a point between two parts belongs to the first
        }
    }
    before.editRows.swap(rows);
    before.editPieces.swap(pieces);
}

std::vector<std::string> editRows(const Applied& a, const std::vector<EmitPiece>& pieces) {
    std::vector<std::string> rows;
    for (size_t i = 0; i < a.editRows.size(); ++i)
        if (const EmitPiece& p = pieces[a.editPieces[i]]; !p.drop) rows.push_back(p.name + "\t" + a.editRows[i]);
    return rows;
}

Written written(const Records& r, int letters) {
    Written w;
    for (const EmitPiece& p : *r.pieces) {
        if (p.drop) continue;
        w.depths.push_back(p.cov);
        w.texts.push_back(p.seq);
        if (r.uncertain && !r.uncertain->empty())
            certainty::applyMask(w.texts.back(), "", *r.judged, *r.uncertain, p.scaffold, p.objBegin + p.cutFrontSeq.size(), nullptr, letters);
        w.finished.push_back(p.tag.find("_circular") != std::string::npos || p.tag.find("_spikein") != std::string::npos);
    }
    return w;
}

Answer ask(const Records& r, const Written& now, const std::vector<certainty::Library>& libraries, int threads) {
    Answer a;
    certainty::SitesAway away;
    TextsAway letters;                                        // `now` has those that are read
    bool bad = false;
    {
        PairFiles files(libraries);
        if (!files.any()) { a.idle = "no read pairs"; return a; }
        away.lay(r.uncertain);
        letters.lay(textsOf(r));
        util::giveBackMemory();
        readsplace::again(libraries, memplan::Work::Ends, "the reads over two contigs");
        try {
            a = solve(now.texts, now.finished, r.graph ? fromUnitigs(*r.graph) : Graph(), [&](Pair& p) { return files.next(p); }, threads, now.depths);
        } catch (const std::bad_alloc&) {
            a = Answer();
            a.idle = "not enough memory";
        }
        bad = files.bad;
    }                                                         // nobody reads any more
    letters.back();
    if (!away.back()) {
        a = Answer();
        a.idle = "not enough memory";
        away.backOrEnd();
    }
    if (bad) { a.joins.clear(); a.idle = "a read file could not be read to its end"; }
    if (!a.idle.empty() && (bad || a.idle == "not enough memory")) util::leftOut("one-place", a.idle);
    return a;
}

// Every base written now, and those within one molecule of it, get the judgement every other base had, on the joined text. A join whose
// own bases fail it goes back to being a link.
Applied carry(std::vector<Join>& joins, Records& r, const std::vector<certainty::Library>& libraries, int threads, int reach, Review& v,
              const std::function<void(Applied&)>& edit) {
    Applied out;
    size_t made = 0, links = 0;
    for (Join& j : joins) { j.link &= r.links; made += j.made(); links += j.link; }
    if (made + links == 0) return out;
    const bool judge = made > 0 && r.uncertain && r.judged && certainty::mode() == 1;
    std::unique_ptr<Saved> before(judge ? new Saved(r) : nullptr);
    const double usual = judge ? usualDoubt(r, reach) : 0;
    for (;;) {
        out = oneplace::apply(joins, r);
        if (edit && out.joins > 0) edit(out);
        if (!judge || out.joins == 0) break;
        std::vector<certainty::Site> fresh;
        const bool guessed = joinLetters() || agreedLetters();
        const std::vector<certainty::Site> held = guessed ? certainty::guessedPlaces(*r.uncertain) : certainty::smallLetters() == 2 ? certainty::heldPlaces(*r.uncertain) : std::vector<certainty::Site>();
        const std::vector<certainty::Stretch> only = stretchesOf(around(out, r, reach));      // the only places where the answer is looked at
        certainty::SitesAway away(r.uncertain);
        TextsAway letters(textsOf(r, kJudged | kPieces));
        readsplace::again(libraries, memplan::Work::Judging, "a judgement of the joins");
        const certainty::Stats st = certainty::run(*r.scaffolds, libraries, threads, 1, fresh, nullptr, nullptr, nullptr, guessed || !held.empty() ? &held : nullptr, agreedLetters(), &only);
        letters.back();
        if (!away.back()) {                                   // the joins stand, and the letters beside them keep what was known of them, as when there is no judgement
            std::vector<certainty::Site>().swap(fresh);
            before.reset();
            away.backOrEnd();
            v.idle = "not enough memory";
            util::leftOut("one-place letters", v.idle);
            break;
        }
        ++v.rounds;
        if (!st.idle.empty()) { v.idle = st.idle; break; }
        const std::vector<size_t> refused = review(out, r, fresh, reach, usual, v);
        if (refused.empty()) break;
        for (const size_t k : refused) {
            Join& j = joins[k];
            j.open = "bases in doubt";
            j.link = r.links && (j.reads + j.pairs > 0 || j.road == Road::Ends);
            j.distance = j.gap;
            ++v.refused;
        }
        before->restore(r);
    }
    std::fprintf(stderr, "[one-place] base_check rounds=%d usual_doubt=%.2e near=%d refused=%zu sites=%zu written_n=%zu%s%s\n", v.rounds, usual, reach,
                 v.refused, v.sites, v.masked, v.idle.empty() ? "" : " idle=", v.idle.c_str());
    return out;
}

std::vector<int> lengthsOf(const Written& now) {
    std::vector<int> n;
    for (const std::string& s : now.texts) n.push_back(static_cast<int>(s.size()));
    return n;
}

void log(const Answer& a, const std::vector<int>& lengths, const Applied& out, int mode, double seconds) {
    // Contigs by their number before joining, in the order of the scaffolds.
    auto name = [&](int o) { return std::to_string((o >> 1) + 1) + ((o & 1) ? "-" : "+"); };
    size_t made = 0, neighbour = 0;
    for (const Join& j : a.joins) {
        made += j.made();
        const bool proven = j.odds >= kLossRatio && (j.x >> 1) != (j.y >> 1);
        neighbour += proven && !j.made();
        if (!proven && j.odds < 1) continue;
        std::fprintf(stderr, "[one-place] %s x=%s y=%s lengths=%d,%d gap=%d road=%s reads=%d pairs=%d expected=%.1f contrary=%d dead_ends=%d "
                             "unsure=%d odds=%.3g length_odds=%.3g words=%d/%d copy_versions=%d copy_odds=%.1f",
                     j.made() ? "join" : j.link ? "link" : "open", name(j.x).c_str(), name(j.y).c_str(), lengths[static_cast<size_t>(j.x >> 1)],
                     lengths[static_cast<size_t>(j.y >> 1)], j.gap, roadName(j.road), j.reads, j.pairs, j.expected, j.contrary,
                     j.deadEnds ? 1 : 0, j.unsure, j.odds, j.lengthOdds, j.proof.seen, j.proof.words, j.proof.rivals, std::min(999.0, j.proof.copyOdds));
        if (relatedEnds()) std::fprintf(stderr, " differ=%d", j.differ);
        if (j.link) std::fprintf(stderr, " distance=%d anchored_pairs=%d", j.distance, j.bridges);
        std::fprintf(stderr, "%s%s\n", j.made() ? "" : " why=", j.open.c_str());
    }
    const Rates& t = a.rates;
    std::fprintf(stderr, "[one-place] library molecules=%ld inside=%ld insert=%d reach=%d depth=%.1f false_read=%.2e false_pair=%.2e pile_up=%.3f "
                         "contrary=%.4f dead_ends=%d of %d seen=%.2f twin=%.3g/%.3g two_ways=%.3f shape=%.1f thin=%.2f foreign_contigs=%d\n",
                 t.molecules, t.proper, t.medianInsert, t.reach, t.depth, t.falseRead, t.falsePair, t.pileUp, t.contrary, t.deadEnds, t.ends,
                 t.seen, t.twin, t.twinShort, t.twoWays, t.shape, t.thin, t.foreign);
    if (relatedEnds())
        std::fprintf(stderr, "[one-place] ends beside the neighbour: share letters=%ld molecule across=%ld; any with a molecule=%ld two or more=%ld\n", t.relatives,
                     t.relativesCrossed, t.weaker, t.weakerTwice);
    std::fprintf(stderr, "[one-place] mode=%d contigs=%zu candidates=%zu proven=%zu only_neighbour_proven=%zu written=%zu links=%zu links_left=%zu joined_contigs=%zu "
                         "left_open_circles=%zu gaps_closed=%zu gaps_cut=%zu with_walk=%zu seconds=%.1f%s%s\n",
                 mode, lengths.size(), a.joins.size(), made, neighbour, out.joins, out.links, out.linksLeft, out.records, out.closing, out.gapsClosed, out.gapsCut, out.walks,
                 seconds, a.idle.empty() ? "" : " idle=", a.idle.c_str());
}

Applied run(Records& r, const std::vector<certainty::Library>& libraries, int threads, int mode) {
    util::Timer time;
    Written now = written(r);
    Answer a = ask(r, now, libraries, threads);
    const std::vector<int> lengths = lengthsOf(now);
    if (memplan::lean()) now = Written();                     // the judgement below needs the room
    Applied out;
    Review checked;
    if (mode == 1) out = carry(a.joins, r, libraries, threads, a.rates.reach, checked);
    log(a, lengths, out, mode, time.elapsed());
    return out;
}

}  // namespace oneplace
}  // namespace ts
