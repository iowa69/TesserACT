// See evidence_stage.h.
#include "evidence_stage.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <unordered_map>
#include <vector>

#include "base_certainty.h"
#include "envflags.h"
#include "evidence.h"
#include "memory_plan.h"
#include "program.h"
#include "second_layer_parallel.h"
#include "shares.h"
#include "steady_sort.h"
#include "util.h"

namespace ts {
namespace evidencestage {

namespace ev = evidence;
using endstate::Answer;
using endstate::Decision;
using endstate::Fragment;
using endstate::Hit;
using endstate::State;
using std::string;
using std::vector;

int mode() { return static_cast<int>(env::integer("TESSERACT_EVIDENCE", 0)); }
// what a wrong join costs, in ends left open: 100 unless the caller states another price (lower = bold)
double price() { const double p = env::real("TESSERACT_EVIDENCE_PRICE", ev::kPrice); return p > 0 ? p : ev::kPrice; }
// the neighbours and the false pairs by the kind of the two ends (evidence.h, KINDS): 0 no, 1 the log says what they would change, 2 yes. For an isolate no
// more than the log
int endKinds() { const int m = static_cast<int>(env::integer("TESSERACT_END_KINDS", 0)); return kMeta ? m : std::min(m, 1); }

namespace {

// Properties of the search, not limits of the model: what the search does not find is no candidate, and what a candidate is worth the
// model learns from the sample.
constexpr int kSeed = 12;                // a common word of so many letters finds an overlap without a pair
constexpr int kCrowd = 64;               // a word that stands at more places finds nothing
constexpr double kMostDiffer = 0.15;     // texts that differ in a larger share of their letters are no overlap at all
constexpr int kStretch = 4;              // the place of a read ends at a letter that differs when fewer than so many fitting letters follow (the mapper of end_state.cpp)

// ---- the reads near the ends ------------------------------------------------------------------------------------------------------------
struct Mate {
    bool placed = false, closed = false;
    int contig = -1, end = -1;           // the end it looks out of
    int x = 0;                           // letters from its first letter to that end
    int fit = 0;                         // evidence::fitBucket
    int pos = 0, length = 0;
    bool rev = false;
    int st = -1;                         // -1 not within reach of its end; 0 mate inside, 1 mate before another end, 2 mate elsewhere, 3 nowhere, 4 same contig but no molecule
    int partner = -1;                    // st 1: the end the mate looks out of
    double home = 0;                     // log odds, at home on its contig against come from another place that shares the text (homeOdds)
};
struct Away { int x, partner; };

// ---- letters beyond an end: what the reads that hang over it show ---------------------------------------------------------------------
struct Column {
    std::array<double, 4> ll{};          // log likelihood of each letter
    std::array<uint32_t, 4> seen{};
    double errors = 0;
    uint32_t n = 0;
    void add(int base, double e, double right, double wrong) {      // right, wrong: log(1 - e), log(e / 3)
        for (int b = 0; b < 4; ++b) ll[static_cast<size_t>(b)] += b == base ? right : wrong;
        ++seen[static_cast<size_t>(base)];
        errors += e;
        ++n;
    }
    // The letter when the reads make it sure at the price, and those against it are no more than misreadings explain. Else N: never a guess.
    // `lone`: where an uncertain letter is written small and not as N (TESSERACT_SMALL_LETTERS, the rule of --meta), the letter that the
    // reads show counts as soon as it is more likely right than wrong; a contradiction is N all the same. What is written is judged
    // again, letter by letter, by base_certainty.h.
    char letter(bool lone) const {
        if (!n) return 'N';
        int top = 0;
        for (int b = 1; b < 4; ++b) if (ll[static_cast<size_t>(b)] > ll[static_cast<size_t>(top)]) top = b;
        double sum = 0;
        for (int b = 0; b < 4; ++b) sum += std::exp(ll[static_cast<size_t>(b)] - ll[static_cast<size_t>(top)]);
        if (lone ? 2 < sum : (1 + ev::kPrice) / sum < ev::kPrice) return 'N';
        const uint32_t against = n - seen[static_cast<size_t>(top)];
        if (against) {                   // P(so many or more of n misread)
            const double e = std::min(1 - 1e-12, std::max(1e-12, errors / n));
            double fewer = 0;
            for (uint32_t m = 0; m < against; ++m)
                fewer += std::exp(std::lgamma(n + 1.0) - std::lgamma(m + 1.0) - std::lgamma(n - m + 1.0) + m * std::log(e) + (n - m) * std::log(1 - e));
            if ((1 - fewer) * (1 + ev::kPrice) < 1) return 'N';
        }
        return "ACGT"[top];
    }
};

struct Text {
    string out;                          // read outwards: the last letters of the contig, then the letters beyond its end
    int own = 0, beyond = 0;
};
inline char comp(char c) { return endstate::comp(c); }
inline int code(char c) { return endstate::code(c); }

struct Cand { int a, b, o, differ, unknown; int otherA = 0, otherB = 0; };   // o = 0: the letters do not meet (or the search does not see it); else the texts share o letters, `unknown` of them N

// as the lines of the solver for ends: the contigs read along the join
string along(int o) { return std::to_string((o >> 1) + 1) + ((o & 1) ? "-" : "+"); }

}  // namespace

bool blind(const State& s) {
    double plain = 0;
    for (const double v : s.lib.insert) plain += v;
    return s.lib.reach <= 0 || s.lib.readMax < kSeed || plain <= 0;
}

double needs(const State& s) { return 3800.0 * s.ends(); }                    // measured 2,900 to 3,600 an end in three samples

Done ask(const State& s, Answer& answer, int mode, const vector<char>& leave, int threads, const vector<string>* second) {
    util::Timer time;
    Done done;
    const int E = s.ends(), reach = s.lib.reach, own = s.lib.readMax;
    done.ends = static_cast<size_t>(E);
    if (E < 4 || blind(s)) {
        done.idle = "no library";
        done.seconds = time.elapsed();
        std::fprintf(stderr, "[evidence] mode=%d idle=%s\n", mode, done.idle.c_str());
        return done;
    }

    // ---- the letters the stage reads: the caller's second texts (`shown` in the header) where it has them, else the state's
    if (second) {
        bool fits = second->size() == s.contigs.size();
        long long more = 0;
        for (size_t c = 0; fits && c < s.contigs.size(); ++c) {
            const string &a = s.contigs[c].seq, &b = (*second)[c];
            fits = a.size() == b.size();
            for (size_t i = 0; fits && i < a.size(); ++i) {
                const int x = code(a[i]), y = code(b[i]);
                if (x < 4 && x != y) fits = false;                    // a letter the state knows stands in both
                more += x > 3 && y < 4;
            }
        }
        if (fits) done.lettersShown = more;
        else { second = nullptr; std::fprintf(stderr, "[evidence] shown texts do not fit the state: not used\n"); }
    }
    const auto textOf = [&](size_t c) -> const string& { return second ? (*second)[c] : s.contigs[c].seq; };
    const auto leaveOf = [&](int e, int n) {                           // State::leave() on these texts: the last n letters before the end, read outwards
        const string& t = textOf(static_cast<size_t>(e >> 1));
        n = std::max(0, std::min(n, static_cast<int>(t.size())));
        return (e & 1) ? t.substr(t.size() - static_cast<size_t>(n)) : endstate::rc(t.substr(0, static_cast<size_t>(n)));
    };

    // ---- which ends are asked: those the solver leaves open; and of them, those behind which the graph has no way on
    vector<char> open(static_cast<size_t>(E), 1), dead(static_cast<size_t>(E), 0);
    for (int e = 0; e < E; ++e) if (s.contigs[static_cast<size_t>(e >> 1)].closed) open[static_cast<size_t>(e)] = 0;
    for (const Decision& d : answer.d)
        if (d.kind != Decision::Open) { if (d.a >= 0) open[static_cast<size_t>(d.a)] = 0; if (d.b >= 0) open[static_cast<size_t>(d.b)] = 0; }
    for (int e = 0; e < E && e < static_cast<int>(leave.size()); ++e)
        if (leave[static_cast<size_t>(e)] && open[static_cast<size_t>(e)]) { open[static_cast<size_t>(e)] = 0; ++done.left; }
    for (int e = 0; e < E; ++e) {
        if (!open[static_cast<size_t>(e)]) continue;
        ++done.open;
        const State::Exit x = s.exit(e);
        dead[static_cast<size_t>(e)] = x.seg < 0 || x.beyond < 0 || s.out[static_cast<size_t>(x.seg)].empty();
        done.dead += dead[static_cast<size_t>(e)];
    }

    // ---- what a letter of this library is worth, by its quality: the errors counted on the plain pairs, leaning on the stated quality
    // with the weight of the price
    std::array<double, 64> errorOf{};
    for (size_t q = 0; q < 64; ++q) {
        const double stated = std::pow(10.0, -static_cast<double>(q) / 10), seen = q < s.lib.seenQ.size() ? static_cast<double>(s.lib.seenQ[q]) : 0,
                     wrong = q < s.lib.wrongQ.size() ? static_cast<double>(s.lib.wrongQ[q]) : 0;
        errorOf[q] = std::min(0.75, (wrong + ev::kPrice * stated) / (seen + ev::kPrice));
    }
    std::array<double, 64> rightOf{}, wrongOf{};                  // their logarithms, asked for every letter of every read
    for (size_t q = 0; q < 64; ++q) { rightOf[q] = std::log(1 - errorOf[q]); wrongOf[q] = std::log(errorOf[q] / 3); }

    // ---- the reads
    ev::Counts counts;
    counts.price = price();
    counts.readLength = own;
    counts.seed = kSeed;
    counts.ends = done.open;
    counts.readsOfEnd.assign(static_cast<size_t>(E), 0.0);
    counts.fragments.resize(s.lib.insert.size());
    for (size_t i = 0; i < s.lib.insert.size(); ++i) counts.fragments[i] = static_cast<uint64_t>(std::llround(s.lib.insert[i]));
    vector<vector<Away>> away(static_cast<size_t>(E));
    vector<vector<Column>> pile(static_cast<size_t>(E));
    // inside: neither mate reaches beyond the end of its contig. hold: the letters between the read's innermost fitting letter and the end it looks
    // out of (-1: it is cut before that end); out: its letters beyond that end, when it fits up to it.
    struct Link { int a, b, x, y, fitA, fitB; bool inside; int hangA, hangB, holdA, holdB, outA, outB; double homeA, homeB; };
    // A read at home differs from its contig only where it was misread, as likely as the quality of that letter says in this library. A read
    // of another place that shares the text differs as often as it does (the rate that suits it best, so the answer leans to the other
    // place), at any letter. Log odds of the first against the second; 0 for a read that differs nowhere.
    const auto homeOdds = [&](const Hit& h, const uint8_t* raw, int n) {
        if (!raw) return 0.0;
        const string& seq = textOf(static_cast<size_t>(h.target));
        const int L = static_cast<int>(seq.size());
        double home = 0;
        int differ = 0, compared = 0;
        for (int i = h.from; i < h.to; ++i) {
            const int c = h.pos + i;
            if (c < 0 || c >= L) continue;
            const uint8_t y = raw[h.rev ? n - 1 - i : i];
            const int z = code(seq[static_cast<size_t>(c)]);
            if (!y || z > 3) continue;
            ++compared;
            if ((h.rev ? 3 - (y & 3) : (y & 3)) == z) home += rightOf[static_cast<size_t>(y >> 2)];
            else { home += wrongOf[static_cast<size_t>(y >> 2)]; ++differ; }
        }
        if (!differ || differ >= compared) return 0.0;
        const double d = static_cast<double>(differ) / compared;
        return home - (differ * std::log(d / 3) + (compared - differ) * std::log(1 - d));
    };
    // How strange a read at home can be the sample shows itself (a contig letter may be wrong, a quality may promise too much): the reads
    // near ends whose mate lies properly inside the same contig are at home. No odds are smaller than the share of them that are as
    // strange or more.
    vector<double> homeOf;                                        // the odds of every such read that are below 0
    double homeReads = 0;
    const auto atHome = [&](double odds) {
        if (!(odds < 0)) return 0.0;
        const double asStrange = static_cast<double>(std::upper_bound(homeOf.begin(), homeOf.end(), odds) - homeOf.begin());
        return std::max(odds, std::log((asStrange + 1) / (homeReads + 1)));
    };
    vector<Link> links;
    counts.misread = kStretch;
    counts.hangClean.assign(static_cast<size_t>(own) + 1, 0.0);
    counts.hangCut.assign(static_cast<size_t>(own) + 1, 0.0);
    counts.lengths.assign(static_cast<size_t>(own) + 1, 0.0);
    double deepReads = 2.0 * static_cast<double>(s.lib.plain) * s.lib.unique(), deepStrays = 0;
    // letters of a read beyond the end of the contig it lies on; 0 = none, or over both ends
    const auto overhang = [&](const Hit& h, int n, int L) {
        const bool left = h.pos < 0 && h.pos + h.from <= kStretch, right = h.pos + n > L && h.pos + h.to >= L - kStretch;
        return left == right ? 0 : std::min(own, right ? h.pos + n - L : -h.pos);
    };
    // for measuring: where a read that lies on a contig goes on with other letters than the contig has (not at the contig's end)
    std::FILE* breaks = nullptr;
    if (const char* path = env::text("TESSERACT_EVIDENCE_DUMP")) {
        breaks = std::fopen((string(path) + ".breaks.tsv").c_str(), "w");
        if (breaks) std::fprintf(breaks, "contig\tat\tgoes_on\tletters_left\tfits\tdiffs\tseveral\n");
    }
    std::FILE* hangers = nullptr;                              // and the reads that hang over an end
    if (const char* path = env::text("TESSERACT_EVIDENCE_DUMP")) {
        hangers = std::fopen((string(path) + ".hangers.tsv").c_str(), "w");
        if (hangers) std::fprintf(hangers, "end\topen\tdead\thold\tcut\thang\tdiffs\tseveral\n");
    }
    for (const Fragment& f : s.fragments) {
        if (f.copy) continue;
        Mate p[2];
        const Hit* best[2] = {nullptr, nullptr};
        bool several[2] = {false, false};
        int hang[2] = {0, 0}, held[2] = {-1, -1}, out[2] = {0, 0};
        for (int m = 0; m < 2; ++m) {
            const int nc = s.onContigs(f, m);
            if (!nc) continue;
            const Hit* h = s.hit(f, m);
            best[m] = h;
            for (int j = 1; j < nc; ++j) several[m] = several[m] || endstate::score(h[j]) >= endstate::score(h[0]) - endstate::kAsGood;
            Mate& q = p[m];
            q.placed = true;
            q.contig = h->target;
            q.closed = s.contigs[static_cast<size_t>(h->target)].closed;
            q.rev = h->rev != 0;
            q.pos = h->pos;
            q.length = s.reads.length(f.id, m);
            q.end = 2 * h->target + (q.rev ? 0 : 1);
            q.x = q.rev ? h->pos + q.length : s.length(q.end) - h->pos;
            {   // The read on its contig. Letters beyond an end of the contig are no misfit, the contig stops there. Where the contig goes
                // on: a few letters lost are one more differing letter (the mapper stops the place of a read at a letter that differs when
                // fewer than kStretch fitting letters follow); more letters lost are a cut inside, a class of its own.
                const int nq = q.length, Lq = s.length(2 * h->target);
                const bool goesOn[2] = {h->pos + h->from > kStretch, h->pos + h->to < Lq - kStretch};
                const int lost[2] = {h->from, nq - h->to};
                const bool inside = (lost[0] > kStretch && goesOn[0]) || (lost[1] > kStretch && goesOn[1]);
                const int few = (lost[0] > 0 && lost[0] <= kStretch && goesOn[0] ? 1 : 0) + (lost[1] > 0 && lost[1] <= kStretch && goesOn[1] ? 1 : 0);
                q.fit = ev::fitBucket(inside, h->diffs + few, several[m], inside);
            }
            hang[m] = overhang(*h, q.length, s.length(q.end));
            q.home = homeOdds(*h, s.reads.raw(f.id, m), q.length);
            {
                const int n = q.length, L = s.length(q.end);
                // as seen from the right end of the contig (side 1) and from its left end (side 0): letters beyond it, does the read fit up to it,
                // letters of the read on the inner side that do not fit, letters from the read's innermost letter to that end
                const int beyond[2] = {-h->pos, h->pos + n - L}, inner[2] = {n - h->to, h->from}, reach[2] = {h->pos + n, L - h->pos};
                const bool upTo[2] = {h->pos + h->from <= kStretch, h->pos + h->to >= L - kStretch};
                const int side = q.rev ? 0 : 1;                // the end it looks out of
                const bool fits = beyond[side] > 0 ? upTo[side] : (q.rev ? h->from : n - h->to) <= kStretch;
                out[m] = beyond[side] > 0 && fits ? std::min(own, beyond[side]) : 0;
                held[m] = fits ? std::max(1, reach[side] - (inner[side] > kStretch ? inner[side] : 0)) : -1;
                const bool both = beyond[0] > 0 && upTo[0] && beyond[1] > 0 && upTo[1];
                for (int e2 = 0; e2 < 2 && !both; ++e2) {
                    if (beyond[e2] <= 0 || !upTo[e2]) continue;
                    const int e = 2 * h->target + e2, hold = std::min(own, std::max(1, reach[e2] - (inner[e2] > kStretch ? inner[e2] : 0)));
                    if (hangers)
                        std::fprintf(hangers, "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", e, open[static_cast<size_t>(e)] ? 1 : 0, dead[static_cast<size_t>(e)] ? 1 : 0, hold, inner[e2],
                                     beyond[e2], h->diffs, several[m] ? 1 : 0);
                    if (several[m] || !open[static_cast<size_t>(e)] || !dead[static_cast<size_t>(e)]) continue;
                    if (inner[e2] <= kStretch) counts.hangClean[static_cast<size_t>(hold)] += 1;
                    else if (beyond[e2] > kStretch) counts.hangCut[static_cast<size_t>(hold)] += 1;
                }
            }
            if (breaks) {
                const int L = s.length(q.end);
                if (h->from > 0 && h->pos + h->from > kStretch)
                    std::fprintf(breaks, "%d\t%d\t-1\t%d\t%d\t%d\t%d\n", h->target, h->pos + h->from, h->from, h->to - h->from, h->diffs, several[m] ? 1 : 0);
                if (h->to < q.length && h->pos + h->to < L - kStretch)
                    std::fprintf(breaks, "%d\t%d\t1\t%d\t%d\t%d\t%d\n", h->target, h->pos + h->to, q.length - h->to, h->to - h->from, h->diffs, several[m] ? 1 : 0);
            }
        }
        const bool same = p[0].placed && p[1].placed && p[0].contig == p[1].contig;
        bool proper = false;
        if (same && p[0].rev != p[1].rev) {
            const Mate &F = p[0].rev ? p[1] : p[0], &R = p[0].rev ? p[0] : p[1];
            const int length = R.pos + R.length - F.pos;
            proper = length > 0 && length <= reach;
        }
        for (int m = 0; m < 2; ++m) {
            Mate& q = p[m];
            if (!q.placed || q.closed || q.x <= 0) continue;
            if (q.x > reach) {                                // its mate has room in the same contig
                deepReads += 1;
                deepStrays += !proper;
                continue;
            }
            if (!open[static_cast<size_t>(q.end)]) continue;
            const Mate& o = p[1 - m];
            q.st = !o.placed ? 3 : same ? (proper ? 0 : 4) : (o.x > 0 && o.x <= reach && !o.closed && open[static_cast<size_t>(o.end)]) ? 1 : 2;
            if (q.st == 1) q.partner = o.end;
        }
        for (int m = 0; m < 2; ++m) {
            const Mate& q = p[m];
            if (q.st < 0) continue;
            ++done.reads;
            counts.outX.push_back(q.x);
            counts.lengths[static_cast<size_t>(std::min(std::max(q.length, 0), own))] += 1;
            if (q.st == 0) counts.fitInside[static_cast<size_t>(q.fit)] += 1;
            if (q.st == 0) { homeReads += 1; if (q.home < 0) homeOf.push_back(q.home); }
            else { counts.readsOfEnd[static_cast<size_t>(q.end)] += 1; away[static_cast<size_t>(q.end)].push_back({q.x, q.partner}); }
        }
        if (p[0].st == 1 && p[1].st == 1)
            links.push_back({p[0].end, p[1].end, p[0].x, p[1].x, p[0].fit, p[1].fit, p[0].x >= p[0].length && p[1].x >= p[1].length, hang[0], hang[1], held[0], held[1], out[0], out[1], p[0].home, p[1].home});
        // the letters that hang over an end of the contig, read outwards. A read that lies as well elsewhere, or over both ends, says nothing.
        for (int m = 0; m < 2; ++m) {
            const Mate& q = p[m];
            const uint8_t* raw = s.reads.raw(f.id, m);
            if (!q.placed || q.closed || several[m] || !raw) continue;
            const Hit& h = *best[m];
            const int n = q.length, L = s.length(q.end);
            const int count = hang[m];
            if (count <= 0) continue;
            const bool right = h.pos + n > L && h.pos + h.to >= L - kStretch && !(h.pos < 0 && h.pos + h.from <= kStretch);
            const int e = 2 * q.contig + (right ? 1 : 0);
            if (!open[static_cast<size_t>(e)]) continue;
            vector<Column>& col = pile[static_cast<size_t>(e)];
            if (static_cast<int>(col.size()) < count) col.resize(static_cast<size_t>(count));
            for (int k = 0; k < count; ++k) {
                const int i = right ? L - h.pos + k : -h.pos - 1 - k;         // in the read as it lies on the contig
                const uint8_t y = raw[h.rev ? n - 1 - i : i];
                if (!y) continue;
                int base = h.rev ? 3 - (y & 3) : (y & 3);                     // on the strand of the contig
                if (!right) base = 3 - base;                                  // read outwards
                const size_t q = y >> 2;
                col[static_cast<size_t>(k)].add(base, errorOf[q], rightOf[q], wrongOf[q]);
            }
        }
    }
    if (breaks) std::fclose(breaks);
    if (hangers) std::fclose(hangers);
    counts.deepReads = deepReads;
    counts.deepStrays = deepStrays;
    done.links = links.size();

    // ---- the end texts
    const bool lone = certainty::smallLetters() != 0;
    vector<Text> text(static_cast<size_t>(E));
    for (int e = 0; e < E; ++e) {
        if (!open[static_cast<size_t>(e)]) continue;
        Text& t = text[static_cast<size_t>(e)];
        t.out = leaveOf(e, own);
        t.own = static_cast<int>(t.out.size());
        for (const char c : t.out) if (code(c) < 4) counts.composition[static_cast<size_t>(code(c))] += 1;
        string more;
        for (const Column& c : pile[static_cast<size_t>(e)]) more += c.letter(lone);
        while (!more.empty() && more.back() == 'N') more.pop_back();          // behind the last letter the reads show nothing
        t.beyond = static_cast<int>(more.size());
        t.out += more;
        done.shown += !more.empty();
        done.beyond += more.size();
    }
    vector<vector<Column>>().swap(pile);
    if (memplan::lean()) util::giveBackMemory();
    // text of end b read inwards: its first letter is the outermost one
    const auto inward = [&](int b) { return endstate::rc(text[static_cast<size_t>(b)].out); };
    // the last o letters of a's text on the first o of b's inward text
    const auto compare = [&](int a, const string& in, int o, int& differ, int& unknown) {
        const string& A = text[static_cast<size_t>(a)].out;
        differ = unknown = 0;
        for (int t = 0; t < o; ++t) {
            const char x = A[A.size() - static_cast<size_t>(o) + static_cast<size_t>(t)], y = in[static_cast<size_t>(t)];
            if (x == 'N' || y == 'N') ++unknown;
            else if (x != y) ++differ;
        }
    };

    // ---- overlaps: a common word on the diagonal. The ends are shared out over the threads; what they find lies in the order of the ends
    vector<Cand> cands;
    {
        struct Word { uint32_t w; int32_t end; int32_t at; };
        const auto each = [&](const string& t, auto f) {
            uint32_t w = 0;
            int good = 0;
            for (int i = 0; i < static_cast<int>(t.size()); ++i) {
                const int c = code(t[static_cast<size_t>(i)]);
                if (c > 3) { good = 0; w = 0; continue; }
                w = ((w << 2) | static_cast<uint32_t>(c)) & ((1u << (2 * kSeed)) - 1);
                if (++good >= kSeed) f(w, i - kSeed + 1);
            }
        };
        vector<Word> words;                                                   // of all inward texts, in the order of (w, end, at)
        vector<size_t> lengths(static_cast<size_t>(E), 0);
        for (size_t b = 0; b < lengths.size(); ++b) if (open[b]) lengths[b] = text[b].out.size();
        shares::inParts(lengths, threads, words, [&](size_t b, auto emit) {
            if (open[b]) each(inward(static_cast<int>(b)), [&](uint32_t w, int at) { emit(Word{w, static_cast<int>(b), at}); });
        }, [](const Word& x) { return static_cast<size_t>(x.w >> (2 * kSeed - 8)); }, [](const Word& x, const Word& y) { return std::tie(x.w, x.end, x.at) < std::tie(y.w, y.end, y.at); });
        int bits = 8;
        while (bits < 22 && (words.size() >> bits) > 1) ++bits;
        const int shift = 2 * kSeed - bits;
        vector<size_t> first((size_t{1} << bits) + 1, 0);                     // where the words that begin with these bits lie
        for (const Word& x : words) ++first[(x.w >> shift) + 1];
        for (size_t i = 1; i < first.size(); ++i) first[i] += first[i - 1];
        const auto place = [&](uint32_t w) {
            const auto from = words.begin() + static_cast<std::ptrdiff_t>(first[w >> shift]), to = words.begin() + static_cast<std::ptrdiff_t>(first[(w >> shift) + 1]);
            return std::lower_bound(from, to, w, [](const Word& x, uint32_t v) { return x.w < v; });
        };
        // Most places where a word meets are chance, and a large sample has hundreds of millions: each is looked at at once, and only the overlaps are kept.
        constexpr size_t kBlock = 256;
        vector<vector<Cand>> of((static_cast<size_t>(E) + kBlock - 1) / kBlock);
        shares::parallel(of.size(), threads, [&](size_t block) {
            vector<std::pair<int, int>> found;
            for (int a = static_cast<int>(block * kBlock); a < std::min(E, static_cast<int>((block + 1) * kBlock)); ++a) {
                if (!open[static_cast<size_t>(a)]) continue;
                const string& A = text[static_cast<size_t>(a)].out;
                const int la = static_cast<int>(A.size());
                found.clear();
                each(A, [&](uint32_t w, int at) {
                    const auto lo = place(w);
                    auto hi = lo;
                    int n = 0;
                    while (hi != words.end() && hi->w == w && n <= kCrowd) { ++hi; ++n; }
                    if (n > kCrowd) return;
                    for (auto it = lo; it != hi; ++it) {
                        const int b = it->end, o = la - at + it->at;
                        if (a >= b || (a >> 1) == (b >> 1) || o > la || o > static_cast<int>(text[static_cast<size_t>(b)].out.size())) continue;
                        found.push_back({b, o});
                    }
                });
                ::steady::sort(found.begin(), found.end());
                found.erase(std::unique(found.begin(), found.end()), found.end());
                for (const auto& [b, o] : found) {
                    const string& B = text[static_cast<size_t>(b)].out;       // read outwards: its last letter is the first one inwards
                    const int bound = static_cast<int>(std::floor(kMostDiffer * o));
                    int differ = 0, unknown = 0;
                    for (int t = 0; t < o && differ <= bound; ++t) {
                        const char x = A[static_cast<size_t>(la - o + t)], y = comp(B[B.size() - 1 - static_cast<size_t>(t)]);
                        if (x == 'N' || y == 'N') ++unknown;
                        else if (x != y) ++differ;
                    }
                    if (differ > bound) continue;                             // more than all its letters allow, so more than the known ones do
                    const int shared = o - unknown;
                    if (shared >= kSeed && differ <= static_cast<int>(std::floor(kMostDiffer * shared))) of[block].push_back({a, b, o, differ, unknown});
                }
            }
        });
        for (vector<Cand>& x : of) { cands.insert(cands.end(), x.begin(), x.end()); vector<Cand>().swap(x); }
        // A third end that shows the same letters: the letters allow another partner. Two ways: the shared letters themselves stand in
        // the text of a third end; or a third end stops inside the text of a or of b with as many letters in common as the overlap has: it
        // is a second copy of that text cut short (the two copies of a repeat), and what follows the one may follow the other. Asked
        // where the two texts agree letter by letter (else the letters themselves are weighed, Candidate::misread).
        const auto standings = [&](const string& word, int a, int b, std::set<int>& ends) {
            uint32_t w = 0;
            for (int i = 0; i < kSeed; ++i) w = (w << 2) | static_cast<uint32_t>(code(word[static_cast<size_t>(i)]));
            for (auto it = place(w); it != words.end() && it->w == w; ++it) {
                const int c = it->end;
                if ((c >> 1) == (a >> 1) || (c >> 1) == (b >> 1) || ends.count(c)) continue;
                const string& out = text[static_cast<size_t>(c)].out;            // inward letter j of c is the complement of its outward letter size - 1 - j
                if (static_cast<size_t>(it->at) + word.size() > out.size()) continue;
                bool same = true;
                for (size_t t = 0; t < word.size() && same; ++t) same = comp(out[out.size() - 1 - static_cast<size_t>(it->at) - t]) == word[t];
                if (same) ends.insert(c);
            }
        };
        vector<Word> tips;                                                    // the outermost word of every end
        for (const Word& w : words) if (w.at == 0) tips.push_back(w);
        const auto exact = [](const Cand& c) { return c.o >= kSeed && !c.differ && !c.unknown; };
        vector<int> asked;                                                    // the ends of such overlaps
        for (const Cand& c : cands) if (exact(c)) { asked.push_back(c.a); asked.push_back(c.b); }
        ::steady::sort(asked.begin(), asked.end());
        asked.erase(std::unique(asked.begin(), asked.end()), asked.end());
        vector<vector<std::pair<int, int>>> stops(asked.size());              // of each: third ends that stop inside its text, letters in common
        shares::parallel(asked.size(), threads, [&](size_t i) {
            const int e = asked[i];
            vector<std::pair<int, int>>& list = stops[i];
            const string in = inward(e);
            each(in, [&](uint32_t w, int at) {
                for (auto it = std::lower_bound(tips.begin(), tips.end(), w, [](const Word& x, uint32_t v) { return x.w < v; }); it != tips.end() && it->w == w; ++it) {
                    const int c = it->end;
                    if ((c >> 1) == (e >> 1)) continue;
                    const string& out = text[static_cast<size_t>(c)].out;
                    int n = 0;
                    while (static_cast<size_t>(n) < out.size() && static_cast<size_t>(at + n) < in.size() && code(in[static_cast<size_t>(at + n)]) < 4
                           && comp(out[out.size() - 1 - static_cast<size_t>(n)]) == in[static_cast<size_t>(at + n)]) ++n;
                    list.push_back({c, n});
                }
            });
        });
        const auto stopsIn = [&](int e) -> const vector<std::pair<int, int>>& { return stops[static_cast<size_t>(std::lower_bound(asked.begin(), asked.end(), e) - asked.begin())]; };
        shares::parallel(cands.size(), threads, [&](size_t i) {
            Cand& c = cands[i];
            if (!exact(c)) return;
            const string& A = text[static_cast<size_t>(c.a)].out;
            const string word = A.substr(A.size() - static_cast<size_t>(c.o));
            std::set<int> forA, forB;
            standings(word, c.a, c.b, forA);                                  // as in b: read inwards
            standings(endstate::rc(word), c.a, c.b, forB);                    // as in a: read outwards
            for (const auto& t : stopsIn(c.a)) if (t.second >= c.o && (t.first >> 1) != (c.b >> 1)) forB.insert(t.first);   // a second copy of a: b may follow it
            for (const auto& t : stopsIn(c.b)) if (t.second >= c.o && (t.first >> 1) != (c.a >> 1)) forA.insert(t.first);   // a second copy of b: a may lead to it
            c.otherA = static_cast<int>(forA.size());
            c.otherB = static_cast<int>(forB.size());
        });
    }

    // ---- pairs: every pair of ends with a pair across; a few letters that meet there are a geometry too, and "distance unknown" is one more
    std::map<std::pair<int, int>, vector<ev::Pair>> pairsOf;      // a < b: x at a, y at b; fit filled in below
    std::map<std::pair<int, int>, vector<std::pair<int, int>>> fitsOf;
    std::map<std::pair<int, int>, vector<double>> strangeOf;      // per pair: log odds that both reads are at home, against one of them from another place
    std::map<std::pair<int, int>, int> insideOf;                  // of them: both mates inside their contigs
    ::steady::sort(homeOf.begin(), homeOf.end());
    for (const Link& l : links) {
        if ((l.a >> 1) == (l.b >> 1)) continue;
        const bool turn = l.a > l.b;
        const std::pair<int, int> k{turn ? l.b : l.a, turn ? l.a : l.b};
        ev::Pair q;
        q.x = turn ? l.y : l.x;
        q.y = turn ? l.x : l.y;
        q.holdX = turn ? l.holdB : l.holdA;
        q.holdY = turn ? l.holdA : l.holdB;
        q.hangX = turn ? l.outB : l.outA;
        q.hangY = turn ? l.outA : l.outB;
        pairsOf[k].push_back(q);
        insideOf[k] += l.inside;
        fitsOf[k].push_back({turn ? l.fitB : l.fitA, turn ? l.fitA : l.fitB});
        // one place: both reads are at home. Two places: the molecule is of one of them, and one of its reads lies at the other
        strangeOf[k].push_back(std::min(0.0, -std::log(0.5 * (std::exp(-atHome(l.homeA)) + std::exp(-atHome(l.homeB))))));
        done.strange += strangeOf[k].back() < 0;
        counts.links.push_back({k.first, k.second, q.x, q.y, fitsOf[k].back().first, fitsOf[k].back().second});
    }
    counts.decoyHits.assign(static_cast<size_t>(kSeed), 0.0);
    {
        std::set<std::array<int, 3>> have;
        for (const Cand& c : cands) have.insert({c.a, c.b, c.o});
        for (const auto& kv : pairsOf) {
            const int a = kv.first.first, b = kv.first.second;
            const string& A = text[static_cast<size_t>(a)].out;
            const string in = inward(b);
            const int most = std::min({kSeed - 1, static_cast<int>(A.size()), static_cast<int>(in.size())});
            for (int o = 1; o <= most; ++o) {
                int differ, unknown;
                compare(a, in, o, differ, unknown);
                if (!differ && !unknown && !have.count({a, b, o})) cands.push_back({a, b, o, 0, 0});
            }
            cands.push_back({a, b, 0, 0, 0});
            // decoys: the partner's text complemented but not turned round. How often do o letters meet where nothing belongs together?
            counts.decoyTried += 1;
            for (int o = 1; o <= most; ++o) {
                bool meet = true;
                for (int t = 0; t < o && meet; ++t) {
                    const char x = A[A.size() - static_cast<size_t>(o) + static_cast<size_t>(t)], y = in[static_cast<size_t>(t)];
                    meet = x != 'N' && y != 'N' && x == comp(y);
                }
                if (meet) counts.decoyHits[static_cast<size_t>(o)] += 1;
            }
        }
    }
    const auto gapOf = [&](const Cand& c) { return text[static_cast<size_t>(c.a)].beyond + text[static_cast<size_t>(c.b)].beyond - c.o; };
    cands.erase(std::remove_if(cands.begin(), cands.end(), [&](const Cand& c) { return c.o > 0 && gapOf(c) < -own; }), cands.end());
    ::steady::sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) { return std::tie(x.a, x.b, x.o) < std::tie(y.a, y.b, y.o); });
    done.candidates = cands.size();
    for (const Cand& c : cands) {
        if (c.o > 0) counts.overlapLengths.push_back(c.o - c.unknown);
        if (c.o - c.unknown >= kSeed && pairsOf.count({c.a, c.b})) { counts.lettersCompared += c.o - c.unknown; counts.lettersDiffering += c.differ; }
    }
    // ---- overlaps without a differing letter between dead ends: what the sample says about every length (evidence.h, Counts::exactPairs)
    {
        const int top = std::min(31, s.lib.readMax);              // a word of 31 letters fits one number
        const auto pack = [&](const string& t, size_t from, int L, uint64_t& fw, uint64_t& rv) {
            fw = rv = 0;
            for (int j = 0; j < L; ++j) {
                const int c = code(t[from + static_cast<size_t>(j)]);
                if (c > 3) return false;
                fw = (fw << 2) | static_cast<uint64_t>(c);
                rv |= static_cast<uint64_t>(3 - c) << (2 * j);
            }
            return true;
        };
        vector<int> deadEnds;
        for (int e = 0; e < E; ++e) if (open[static_cast<size_t>(e)] && dead[static_cast<size_t>(e)]) deadEnds.push_back(e);
        counts.exactPairs.assign(static_cast<size_t>(std::max(top + 1, 1)), 0.0);
        counts.exactFalse.assign(static_cast<size_t>(std::max(top + 1, 1)), 0.0);
        counts.exactUnit.assign(static_cast<size_t>(std::max(top + 1, 1)), 0.0);
        secondlayer::parallel(static_cast<size_t>(std::max(0, top - kSeed + 1)), threads, [&](size_t length) {     // every length for itself
            const int L = kSeed + static_cast<int>(length);
            std::unordered_map<uint64_t, vector<int>> tipOf, wordOf;      // the tip as it is read; the tip in the smaller of its two readings
            size_t tips = 0;
            for (const int e : deadEnds) {
                const string& t = text[static_cast<size_t>(e)].out;
                uint64_t fw, rv;
                if (static_cast<int>(t.size()) < L || !pack(t, t.size() - static_cast<size_t>(L), L, fw, rv)) continue;
                tipOf[fw].push_back(e);
                wordOf[std::min(fw, rv)].push_back(e >> 1);
                ++tips;
            }
            double pairs = 0;
            for (const int e : deadEnds) {
                const string& t = text[static_cast<size_t>(e)].out;
                uint64_t fw, rv;
                if (static_cast<int>(t.size()) < L || !pack(t, t.size() - static_cast<size_t>(L), L, fw, rv)) continue;
                const auto it = tipOf.find(rv);
                if (it == tipOf.end()) continue;
                for (const int b : it->second) pairs += b != e && (b >> 1) != (e >> 1);
            }
            double hits = 0, words = 0;
            for (const int e : deadEnds) {
                // the letters behind the end text, as far as a molecule reaches and not into the text of the contig's other end: made-up
                // ends in the same contigs, thin or deep, that carry the dead ends
                const int deep = std::min(own + reach, s.length(e) - own);
                if (deep - own < L) continue;
                const string w = leaveOf(e, deep).substr(0, static_cast<size_t>(deep - own));
                for (size_t i = 0; i + static_cast<size_t>(L) <= w.size(); ++i) {
                    uint64_t fw, rv;
                    if (!pack(w, i, L, fw, rv)) continue;
                    ++words;
                    const auto it = wordOf.find(std::min(fw, rv));
                    if (it == wordOf.end()) continue;
                    for (const int c : it->second) hits += c != (e >> 1);
                }
            }
            counts.exactPairs[static_cast<size_t>(L)] = pairs / 2;
            counts.exactFalse[static_cast<size_t>(L)] = words > 0 ? static_cast<double>(tips) / 2 * hits / (2 * words) : pairs / 2;   // no made-up end: nothing is known
            counts.exactUnit[static_cast<size_t>(L)] = words > 0 ? static_cast<double>(tips) / 2 / (2 * words) : 0.0;
        });
    }
    if (cands.empty()) {
        done.idle = "no candidates";
        done.seconds = time.elapsed();
        std::fprintf(stderr, "[evidence] mode=%d ends=%zu open=%zu dead_ends=%zu idle=%s\n", mode, done.ends, done.open, done.dead, done.idle.c_str());
        return done;
    }

    // ---- the model
    const int kinds = endKinds();
    vector<char> kindOfEnd;                                       // dead or not, for every end that is asked
    if (kinds) for (size_t e = 0; e < open.size(); ++e) kindOfEnd.push_back(static_cast<char>(open[e] ? dead[e] : 2));
    if (kinds == 2) counts.deadEnd = kindOfEnd;
    const ev::Sample sample = ev::learnSample(counts);
    vector<ev::Candidate> C(cands.size());
    std::map<int, std::set<int>> partners;
    for (const Cand& c : cands) { partners[c.a].insert(c.b); partners[c.b].insert(c.a); }
    const auto twin = [&](int a, int b) {
        const auto t = [&](int x, int y) {
            if (!open[static_cast<size_t>(y)]) return ev::twins(sample, text[static_cast<size_t>(x)].out, leaveOf(y, own));
            return ev::twins(sample, text[static_cast<size_t>(x)].out, text[static_cast<size_t>(y)].out);
        };
        return t(a, b ^ 1) || t(b, a ^ 1);
    };
    // behind: the two ends see each other over a contig shorter than the reach that has a candidate with each of them
    const auto behind = [&](int a, int c) {
        const auto it = partners.find(a);
        if (it == partners.end()) return false;
        for (const int b : it->second) {
            if (b == c || (b >> 1) == (c >> 1) || (b >> 1) == (a >> 1) || s.length(b) >= sample.reach) continue;
            const auto jt = partners.find(b ^ 1);
            if (jt != partners.end() && jt->second.count(c)) return true;
        }
        return false;
    };
    // ---- letters that differ inside an overlap: misread, or two copies? What the molecules show at every letter of the end texts that
    // have such an overlap: the letters of a read that fit its contig, and those beyond an end it fits up to (as the end texts take them).
    // A read that lies as well elsewhere says nothing.
    vector<vector<Column>> shown(static_cast<size_t>(E));         // the last letters of a text, as many as the longest of these overlaps has
    {
        bool any = false;
        for (const Cand& c : cands) {
            if (c.o <= 0 || c.differ <= 0) continue;
            any = true;
            for (const int e : {c.a, c.b}) if (shown[static_cast<size_t>(e)].size() < static_cast<size_t>(c.o)) shown[static_cast<size_t>(e)].resize(static_cast<size_t>(c.o));
        }
        for (const Fragment& f : s.fragments) {
            if (!any) break;
            if (f.copy) continue;
            for (int m = 0; m < 2; ++m) {
                const int nc = s.onContigs(f, m);
                if (!nc) continue;
                const Hit* hits = s.hit(f, m);
                const Hit& h = hits[0];
                if (shown[2 * static_cast<size_t>(h.target)].empty() && shown[2 * static_cast<size_t>(h.target) + 1].empty()) continue;
                bool several = false;
                for (int j = 1; j < nc; ++j) several = several || endstate::score(hits[j]) >= endstate::score(h) - endstate::kAsGood;
                const uint8_t* raw = s.reads.raw(f.id, m);
                if (several || !raw) continue;
                const int n = s.reads.length(f.id, m), L = s.length(2 * h.target);
                const bool left = h.pos < 0 && h.pos + h.from <= kStretch, right = h.pos + n > L && h.pos + h.to >= L - kStretch;
                for (int i = 0; i < n; ++i) {
                    const int c = h.pos + i;                                  // the place on the contig of letter i of the read as it lies
                    const bool fits = i >= h.from && i < h.to && c >= 0 && c < L, over = (c >= L && right && !left) || (c < 0 && left && !right);
                    if (!fits && !over) continue;
                    const uint8_t y = raw[h.rev ? n - 1 - i : i];
                    if (!y) continue;
                    const int base = h.rev ? 3 - (y & 3) : (y & 3);          // on the strand of the contig
                    for (int side = 0; side < 2; ++side) {
                        vector<Column>& col = shown[2 * static_cast<size_t>(h.target) + static_cast<size_t>(side)];
                        if (col.empty()) continue;
                        const Text& t = text[2 * static_cast<size_t>(h.target) + static_cast<size_t>(side)];
                        const long mine = static_cast<long>(t.own) - (static_cast<long>(t.out.size()) - static_cast<long>(col.size()));
                        const long at = side ? static_cast<long>(c) - L + mine : mine - 1 - c;       // in these letters, read outwards
                        if (at < 0 || at >= static_cast<long>(col.size())) continue;
                        const size_t q = y >> 2;
                        col[static_cast<size_t>(at)].add(side ? base : 3 - base, errorOf[q], rightOf[q], wrongOf[q]);
                    }
                }
            }
        }
    }
    // One place: a differing letter is a misreading, so one of the two letters rests on molecules that all misread it; how likely that is
    // the molecules behind it say, letter by letter; and where the letters agree, how likely it was that they would. Where no molecule is
    // counted (reads that lie at several places say nothing), the sample's rate of differing letters in confirmed overlaps stands, half of
    // it for each side. Two copies: both letters are true and differ as often as the two texts do (the rate that suits the copies best,
    // so the answer leans to two copies). Log odds of one place against two copies: below 0 where good molecules stand behind both
    // differing letters, above 0 where the texts differ only at poor letters and agree at good ones.
    const auto misread = [&](const Cand& c) {
        const string &A = text[static_cast<size_t>(c.a)].out, &B = text[static_cast<size_t>(c.b)].out;
        const vector<Column> &ca = shown[static_cast<size_t>(c.a)], &cb = shown[static_cast<size_t>(c.b)];
        const int la = static_cast<int>(A.size()), lb = static_cast<int>(B.size());
        const size_t beforeA = A.size() - ca.size(), beforeB = B.size() - cb.size();        // letters of the texts that are not counted
        if (ca.size() < static_cast<size_t>(c.o) || cb.size() < static_cast<size_t>(c.o)) return 0.0;
        const double none = sample.letterError / 2;
        // the letter of the text is not the true one: every other letter, as the molecules weigh it against the one written
        const auto wrong = [&](const Column& p, int top) {
            if (!p.n) return none;
            double sum = 0;
            for (int z = 0; z < 4; ++z) if (z != top) sum += std::exp(std::min(0.0, p.ll[static_cast<size_t>(z)] - p.ll[static_cast<size_t>(top)]));
            return sum;
        };
        double one = 0;
        int differ = 0, compared = 0;
        for (int t = 0; t < c.o; ++t) {
            const size_t ia = static_cast<size_t>(la - c.o + t), ib = static_cast<size_t>(lb - 1 - t);
            const int x = code(A[ia]), y = code(comp(B[ib]));                 // both on the strand of a's text
            if (x > 3 || y > 3) continue;
            ++compared;
            const Column &pa = ca[ia - beforeA], &pb = cb[ib - beforeB];                          // b's molecules are counted on b's strand: the complement
            if (x == y) { one += std::log(1 - std::min(0.75, wrong(pa, x) + wrong(pb, 3 - x))); continue; }
            ++differ;
            const double aAll = pa.n ? std::exp(std::min(0.0, pa.ll[static_cast<size_t>(y)] - pa.ll[static_cast<size_t>(x)])) : none / 3;
            const double bAll = pb.n ? std::exp(std::min(0.0, pb.ll[static_cast<size_t>(3 - x)] - pb.ll[static_cast<size_t>(3 - y)])) : none / 3;
            one += std::log(std::min(1.0, aAll + bAll));
        }
        if (!differ || differ >= compared) return 0.0;
        const double d = static_cast<double>(differ) / compared;       // and each differing letter is one of three others, as a misreading is
        return one - (differ * std::log(d / 3) + (compared - differ) * std::log(1 - d));
    };
    // the end texts as far as a molecule reaches, for an overlap longer than the end texts show
    const auto longText = [&](int e) { return leaveOf(e, own + reach) + text[static_cast<size_t>(e)].out.substr(static_cast<size_t>(text[static_cast<size_t>(e)].own)); };
    std::map<std::pair<int, int>, bool> leftOut;
    vector<int> limitOf;                                          // differing letters that misreading explains among n
    {
        size_t longest = 0;
        for (const Cand& c : cands) longest = std::max(longest, static_cast<size_t>(std::max(c.o, 0)));
        limitOf.assign(longest + 1, -1);
    }
    int arrays = 0;
    for (size_t i = 0; i < cands.size(); ++i) {
        const Cand& c = cands[i];
        ev::Candidate& k = C[i];
        k.a = c.a;
        k.b = c.b;
        k.gapKnown = c.o > 0;
        k.gap = c.o > 0 ? gapOf(c) : 0;
        k.shared = c.o > 0 ? c.o - c.unknown : 0;
        k.differ = c.differ;
        k.exact = c.o > 0 && c.differ == 0 && c.unknown == 0 && dead[static_cast<size_t>(c.a)] && dead[static_cast<size_t>(c.b)];
        if (c.o > 0) {                                            // the shared letters a second time in one of the two texts
            for (const int e : {c.a, c.b}) {
                const string& t = text[static_cast<size_t>(e)].out;
                if (static_cast<int>(t.size()) <= c.o) continue;
                const string tip = t.substr(t.size() - static_cast<size_t>(c.o));
                if (tip.find('N') == string::npos && t.find(tip) + static_cast<size_t>(c.o) < t.size()) ++k.echo;
            }
        }
        if (c.o >= kSeed) {                                       // the shared letters lie over themselves when shifted, as far as misreading goes
            const string& t = text[static_cast<size_t>(c.a)].out;
            const char* word = t.data() + (t.size() - static_cast<size_t>(c.o));
            bool lies = false;
            for (int shift = 1; shift + kSeed <= c.o && !lies; ++shift) {
                const int n = c.o - shift;
                if (limitOf[static_cast<size_t>(n)] < 0) limitOf[static_cast<size_t>(n)] = ev::binomialLimit(n, sample.letterError, ev::sure());
                int differ = 0, unknown = 0;
                for (int j = 0; j < n && differ <= limitOf[static_cast<size_t>(n)]; ++j) {
                    if (code(word[j]) > 3 || code(word[j + shift]) > 3) ++unknown;
                    else if (word[j] != word[j + shift]) ++differ;
                }
                lies = n - unknown >= kSeed && differ <= limitOf[static_cast<size_t>(n)];
            }
            k.little = lies;
        }
        k.otherA = c.otherA;
        k.otherB = c.otherB;
        if (c.o >= kSeed) {                                       // the same two ends at a longer overlap than the end texts show: one unit of a tandem more
            const string LA = longText(c.a), in = endstate::rc(longText(c.b));
            const int la = static_cast<int>(LA.size()), lb = static_cast<int>(in.size());
            const int seen = static_cast<int>(std::min(text[static_cast<size_t>(c.a)].out.size(), text[static_cast<size_t>(c.b)].out.size()));
            std::set<int> other;
            if (la >= kSeed && lb >= kSeed) {
                const string tipB = in.substr(0, static_cast<size_t>(kSeed)), tipA = LA.substr(static_cast<size_t>(la - kSeed));
                if (tipB.find('N') == string::npos) for (size_t p = LA.find(tipB); p != string::npos; p = LA.find(tipB, p + 1)) other.insert(la - static_cast<int>(p));
                if (tipA.find('N') == string::npos) for (size_t q = in.find(tipA); q != string::npos; q = in.find(tipA, q + 1)) other.insert(static_cast<int>(q) + kSeed);
            }
            for (const int o2 : other) {
                if (o2 <= seen || o2 > la || o2 > lb) continue;           // up to `seen` the overlap is a candidate of its own
                int differ = 0, unknown = 0;
                for (int t = 0; t < o2; ++t) {
                    const char x = LA[static_cast<size_t>(la - o2 + t)], y = in[static_cast<size_t>(t)];
                    if (code(x) > 3 || code(y) > 3) ++unknown;
                    else if (x != y) ++differ;
                }
                if (o2 - unknown >= kSeed && differ <= static_cast<int>(std::floor(kMostDiffer * (o2 - unknown)))) { ++k.echo; break; }
            }
        }
        if (c.o > 0 && c.differ > 0) k.misread = misread(c);
        done.third += k.otherA + k.otherB > 0;
        done.little += k.little;
        done.copies += k.misread < 0;
        done.misread += k.misread > 0;
        k.beyond = text[static_cast<size_t>(c.a)].beyond + text[static_cast<size_t>(c.b)].beyond;
        k.lengthA = s.length(c.a);
        k.lengthB = s.length(c.b);
        const std::pair<int, int> key{c.a, c.b};
        auto lo = leftOut.find(key);
        if (lo == leftOut.end()) lo = leftOut.emplace(key, behind(c.a, c.b) || twin(c.a, c.b)).first;
        k.behind = lo->second;
        const auto pt = pairsOf.find(key);
        if (pt != pairsOf.end()) {
            k.pairs = pt->second;
            const auto& fits = fitsOf[key];
            for (size_t j = 0; j < k.pairs.size(); ++j) k.pairs[j].fit = sample.fit[static_cast<size_t>(fits[j].first)] + sample.fit[static_cast<size_t>(fits[j].second)];
            const auto& odd = strangeOf[key];
            for (size_t j = 0; j < k.pairs.size(); ++j) k.pairs[j].fit += odd[j];
        }
        for (const Away& w : away[static_cast<size_t>(c.a)]) if (w.partner != c.b) k.awayA.push_back(w.x);
        for (const Away& w : away[static_cast<size_t>(c.b)]) if (w.partner != c.a) k.awayB.push_back(w.x);
    }
    // distances of one pair of ends that a tandem array cannot tell apart
    for (size_t i = 0; i < cands.size();) {
        size_t j = i;
        while (j < cands.size() && cands[j].a == cands[i].a && cands[j].b == cands[i].b) ++j;
        vector<size_t> rows;
        for (size_t r = i; r < j; ++r) if (cands[r].o > 0) rows.push_back(r);
        vector<size_t> up(rows.size());
        for (size_t r = 0; r < rows.size(); ++r) up[r] = r;
        const auto top = [&](size_t r) { while (up[r] != r) r = up[r]; return r; };
        for (size_t r = 0; r < rows.size(); ++r)
            for (size_t q = 0; q < r; ++q)
                if (ev::sameArray(sample, text[static_cast<size_t>(cands[i].a)].out, cands[rows[r]].o, cands[rows[q]].o)) up[top(r)] = top(q);
        std::map<size_t, vector<size_t>> groups;
        for (size_t r = 0; r < rows.size(); ++r) groups[top(r)].push_back(rows[r]);
        for (const auto& g : groups) {
            if (g.second.size() < 2) continue;
            for (const size_t r : g.second) C[r].array = arrays;
            ++arrays;
        }
        i = j;
    }
    const ev::State fixed = ev::fit(sample, C, 12, threads);
    done.pairs = leftOut.size();

    // ---- what is written: joins first, the surest first; then links at the ends that are still free
    enum class Way { Written, EndTaken, GraphGoesOn };
    struct Row { size_t i; bool join; double p; double mean, spread; int pairs; Way way = Way::Written; };
    const auto choose = [&](const vector<ev::Candidate>& of, size_t& sure, vector<char>& used) {
        vector<Row> rows;
        for (size_t i = 0; i < of.size();) {
            size_t j = i, bestRow = i;
            double mean = 0, square = 0, weight = 0;
            for (; j < of.size() && of[j].a == of[i].a && of[j].b == of[i].b; ++j) {
                if (of[j].p > of[bestRow].p) bestRow = j;
                const double g = of[j].gapKnown ? of[j].gap : of[j].gapMean, v = of[j].gapKnown ? 0 : of[j].gapSd * of[j].gapSd;
                if (of[j].p > 0 && std::isfinite(g)) { weight += of[j].p; mean += of[j].p * g; square += of[j].p * (g * g + v); }
            }
            const int n = static_cast<int>(of[i].pairs.size());
            for (size_t r = i; r < j; ++r) if (of[r].gapKnown && ev::accept(of[r].p, sample.price)) rows.push_back({r, true, of[r].p, static_cast<double>(of[r].gap), 0, n});
            if (!of[bestRow].behind && ev::accept(of[bestRow].pPair, sample.price) && weight > 0) {
                mean /= weight;
                rows.push_back({bestRow, false, of[bestRow].pPair, mean, std::sqrt(std::max(0.0, square / weight - mean * mean)), n});
                ++sure;
            }
            i = j;
        }
        ::steady::sort(rows.begin(), rows.end(), [&](const Row& x, const Row& y) {
            if (x.join != y.join) return x.join;
            if (x.p != y.p) return x.p > y.p;
            return std::tie(of[x.i].a, of[x.i].b, of[x.i].gap) < std::tie(of[y.i].a, of[y.i].b, of[y.i].gap);
        });
        for (Row& r : rows) {
            const size_t a = static_cast<size_t>(of[r.i].a), b = static_cast<size_t>(of[r.i].b);
            if (used[a] || used[b]) r.way = Way::EndTaken;
            else if (!dead[a] || !dead[b]) r.way = Way::GraphGoesOn;
            else used[a] = used[b] = 1;
        }
        return rows;
    };
    vector<char> used(static_cast<size_t>(E), 0);
    const vector<Row> rows = choose(C, done.sure, used);
    vector<Decision> made;
    std::set<std::pair<int, int>> counted;
    for (const Row& r : rows) {
        const ev::Candidate& k = C[r.i];
        const Cand& c = cands[r.i];
        if (r.way == Way::EndTaken) {
            if (!r.join && counted.insert({k.a, k.b}).second) ++done.taken;
            continue;
        }
        if (r.way == Way::GraphGoesOn) {
            if (!r.join) {
                ++done.fork;
                std::fprintf(stderr, "[evidence] left x=%s y=%s p=%.6f pairs=%d why=the graph goes on behind %s\n", along(k.a ^ 1).c_str(), along(k.b).c_str(), r.p, r.pairs,
                             !dead[static_cast<size_t>(k.a)] && !dead[static_cast<size_t>(k.b)] ? "both ends" : "one end");
            }
            continue;
        }
        counted.insert({k.a, k.b});
        Decision d;
        d.a = k.a;
        d.b = k.b;
        d.p = r.p;
        char why[160];
        if (r.join) {
            // Along the join a's last letter stands at 0 and b's first at gap + 1. a's text reaches to `ba`, b's inward text begins at gap - bb + 1:
            // where both stand they say the same or the letter is N; a letter that one of them does not know is the other one's.
            const Text &A = text[static_cast<size_t>(k.a)];
            const string in = inward(k.b);
            const int ba = A.beyond, bb = text[static_cast<size_t>(k.b)].beyond, gap = k.gap, first = gap - bb + 1;
            d.kind = Decision::Join;
            d.offReads = true;
            d.trimA = std::max(0, bb - gap);
            d.trimB = std::max(0, ba - gap);
            for (int p = 1 - d.trimA; p <= gap + d.trimB; ++p) {
                const int ia = A.own - 1 + p, ib = p - first;
                const char x = p <= ba && ia >= 0 ? A.out[static_cast<size_t>(ia)] : 0, y = ib >= 0 && ib < static_cast<int>(in.size()) ? in[static_cast<size_t>(ib)] : 0;
                d.text += !x ? (y ? y : 'N') : !y || y == 'N' || x == y ? x : x == 'N' ? y : 'N';
            }
            std::snprintf(why, sizeof(why), "evidence; shared=%d differ=%d beyond=%d,%d pairs=%d", k.shared, c.differ, ba, bb, r.pairs);
            ++done.madeJoins;
        } else {
            d.kind = Decision::Link;
            d.length = r.mean;
            d.spread = r.spread;
            std::snprintf(why, sizeof(why), "evidence; pairs=%d", r.pairs);
            ++done.madeLinks;
        }
        d.why = why;
        if (r.join)
            std::fprintf(stderr, "[evidence] join x=%s y=%s gap=%d cut=%d,%d text=%s p=%.6f why=%s\n", along(d.a ^ 1).c_str(), along(d.b).c_str(), endstate::between(d), d.trimA, d.trimB,
                         d.text.empty() ? "-" : d.text.c_str(), d.p, d.why.c_str());
        else
            std::fprintf(stderr, "[evidence] link x=%s y=%s distance=%.0f spread=%.0f p=%.6f why=%s\n", along(d.a ^ 1).c_str(), along(d.b).c_str(), d.length, d.spread, d.p, d.why.c_str());
        made.push_back(std::move(d));
    }
    // ---- the kinds of ends: what they were learned to be; and with 1, what they would change
    if (kinds) {
        vector<ev::Candidate> K;
        ev::Sample other;
        ev::State there;
        if (kinds == 1) {
            counts.deadEnd = kindOfEnd;
            other = ev::learnSample(counts);
            K = C;
            there = ev::fit(other, K, 12, threads);
        }
        const ev::Sample& q = kinds == 1 ? other : sample;
        const ev::State& f = kinds == 1 ? there : fixed;
        for (size_t k = ev::kKinds; k-- > 0;)
            std::fprintf(stderr, "[end-kinds] mode=%d dead_ends_of_the_two=%zu pairs_of_ends=%.0f neighbours=%.1f evenly_spread=%.1f too_long_seen=%.0f foretold=%.1f false_pairs_against_forecast=%.3f\n", kinds, k,
                         q.pairsOfKind[k], f.near[k], f.T[0] * q.pairsOfKind[k] / std::max(1.0, q.ends * q.ends / 2), q.falseSeen[k], q.falseForetold[k], q.falseOdds[k]);
        if (kinds == 1) {
            size_t sure = 0, more = 0, fewer = 0;
            vector<char> taken(static_cast<size_t>(E), 0);
            const vector<Row> would = choose(K, sure, taken);
            std::map<std::pair<int, int>, const Row*> now;
            for (const Row& r : rows) if (r.way == Way::Written) now[{C[r.i].a, C[r.i].b}] = &r;
            const auto say = [&](const char* what, const Row& r, const ev::Candidate& c, double before) {
                std::fprintf(stderr, "[end-kinds] %s %s x=%s y=%s gap=%.0f shared=%d pairs=%d lengths=%d,%d p=%.6f p_the_other_way=%.6f\n", what, r.join ? "join" : "link", along(c.a ^ 1).c_str(), along(c.b).c_str(),
                             r.mean, c.shared, r.pairs, c.lengthA, c.lengthB, r.p, before);
            };
            for (const Row& r : would) {
                if (r.way != Way::Written) continue;
                const auto it = now.find({K[r.i].a, K[r.i].b});
                const bool same = it != now.end() && it->second->join == r.join && (!r.join || it->second->i == r.i);
                if (it != now.end()) now.erase(it);
                if (!same) { ++more; say("more", r, K[r.i], r.join ? C[r.i].p : C[r.i].pPair); }
            }
            for (const Row& r : rows)
                if (r.way == Way::Written && now.count({C[r.i].a, C[r.i].b})) { ++fewer; say("fewer", r, C[r.i], r.join ? K[r.i].p : K[r.i].pPair); }
            std::fprintf(stderr, "[end-kinds] mode=1: %zu joins and links more, %zu fewer; written is what stands above\n", more, fewer);
        }
    }
    if (mode == 1 && !made.empty()) {
        vector<Decision> kept;
        kept.reserve(answer.d.size() + made.size());                          // no memory: the answer is as it was
        for (Decision& d : answer.d) if (d.kind != Decision::Open || !used[static_cast<size_t>(d.a)]) kept.push_back(std::move(d));
        for (Decision& d : made) kept.push_back(std::move(d));
        answer.d.swap(kept);
    }

    // ---- for measuring: the contigs as they were asked about, and every candidate with its answer
    if (const char* path = env::text("TESSERACT_EVIDENCE_DUMP")) {
        const string base = path;
        if (std::FILE* f = std::fopen((base + ".contigs.fasta").c_str(), "w")) {
            for (size_t c = 0; c < s.contigs.size(); ++c) std::fprintf(f, ">%zu\n%s\n", c + 1, textOf(c).c_str());   // the texts the stage read
            std::fclose(f);
        }
        if (std::FILE* f = std::fopen((base + ".ends.tsv").c_str(), "w")) {       // the text of every open end, read outwards
            std::fprintf(f, "end\tdead\town\tbeyond\treads\ttext\n");
            for (int e = 0; e < E; ++e)
                if (open[static_cast<size_t>(e)])
                    std::fprintf(f, "%d\t%d\t%d\t%d\t%.0f\t%s\n", e, dead[static_cast<size_t>(e)], text[static_cast<size_t>(e)].own, text[static_cast<size_t>(e)].beyond,
                                 counts.readsOfEnd[static_cast<size_t>(e)], text[static_cast<size_t>(e)].out.c_str());
            std::fclose(f);
        }
        if (std::FILE* f = std::fopen((base + ".pairs.tsv").c_str(), "w")) {
            std::fprintf(f, "a\tb\tx\ty\tfit_a\tfit_b\thang_a\thang_b\thold_a\thold_b\tout_a\tout_b\thome_a\thome_b\n");
            for (const Link& l : links)
                std::fprintf(f, "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\n", l.a, l.b, l.x, l.y, l.fitA, l.fitB, l.hangA, l.hangB, l.holdA, l.holdB, l.outA, l.outB, l.homeA, l.homeB);
            std::fclose(f);
        }
        if (std::FILE* f = std::fopen((base + ".candidates.tsv").c_str(), "w")) {
            std::fprintf(f, "a\tb\to\tgap\tshared\tdiffer\tbeyond_a\tbeyond_b\tpairs\taway_a\taway_b\tbehind\tarray\tcell\tlog_odds\tp\tp_pair\tgap_mean\tgap_sd\tdead_a\tdead_b\treads_a\treads_b\tlength_a\tlength_b\tpairs_inside\tletters\texact\techo\tmisread\tother_a\tother_b\tlittle\n");
            for (size_t i = 0; i < C.size(); ++i) {
                const ev::Candidate& k = C[i];
                std::fprintf(f, "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%zu\t%zu\t%zu\t%d\t%d\t%d\t%.6g\t%.9g\t%.9g\t%.2f\t%.2f\t%d\t%d\t%.0f\t%.0f\t%d\t%d\t%d\t%.6g\t%d\t%d\t%.4g\t%d\t%d\t%d\n", k.a, k.b, cands[i].o, k.gap, k.shared, k.differ,
                             text[static_cast<size_t>(k.a)].beyond, text[static_cast<size_t>(k.b)].beyond, k.pairs.size(), k.awayA.size(), k.awayB.size(), k.behind ? 1 : 0, k.array, k.cell, k.logOdds,
                             k.p, k.pPair, k.gapMean, k.gapSd, dead[static_cast<size_t>(k.a)], dead[static_cast<size_t>(k.b)], counts.readsOfEnd[static_cast<size_t>(k.a)],
                             counts.readsOfEnd[static_cast<size_t>(k.b)], k.lengthA, k.lengthB, insideOf.count({k.a, k.b}) ? insideOf.at({k.a, k.b}) : 0, k.letters, k.exact ? 1 : 0, k.echo, k.misread, k.otherA, k.otherB, k.little ? 1 : 0);
            }
            std::fclose(f);
        }
    }

    {
        string line;
        for (size_t L = 0; L < counts.exactPairs.size(); ++L)
            if (counts.exactPairs[L] > 0) {
                char b[96];
                std::snprintf(b, sizeof b, " %zu:%.0f/%.1f", L, counts.exactPairs[L], counts.exactFalse[L]);
                line += b;
            }
        std::fprintf(stderr, "[evidence] exact overlaps of dead ends, letters:pairs/false ones foretold%s; the graph sees from %d letters\n", line.c_str(), sample.exactSight);
    }
    done.seconds = time.elapsed();
    std::fprintf(stderr, "[evidence] fit of a read, log (true : false): no_letter_differs=%.2f one=%.2f two=%.2f more=%.2f several_places=%.2f cut_inside=%.2f; reads with a mate inside: %.0f %.0f %.0f %.0f %.0f %.0f\n",
                 sample.fit[1], sample.fit[2], sample.fit[3], sample.fit[4], sample.fit[5], sample.fit[6],
                 counts.fitInside[1], counts.fitInside[2], counts.fitInside[3], counts.fitInside[4], counts.fitInside[5], counts.fitInside[6]);
    {
        const auto share = [&](double odds) { return (static_cast<double>(std::upper_bound(homeOf.begin(), homeOf.end(), odds) - homeOf.begin()) + 1) / (homeReads + 1); };
        std::fprintf(stderr, "[evidence] reads at home (mate inside the same contig): %.0f; as strange as odds e-2: %.4f, e-5: %.4f, e-10: %.5f, e-20: %.5f of them; pairs across with a read that is not at home: %zu\n",
                     homeReads, share(-2), share(-5), share(-10), share(-20), done.strange);
    }
    std::fprintf(stderr, "[evidence] library reach=%d anchor=%d letter_error=%.5f strays_inside=%.5f false_end_pairs=%.1f seen=%.0f pile_up=%.3f; fixed point: neighbour_in_sight=%.3f "
                         "strays_at_joins=%.4f false_end_pairs=%.1f false_overlaps_with_pair=%.3f letters_do_not_meet=%.0f\n",
                 sample.reach, sample.anchor, sample.letterError, sample.straysInside, sample.falseEnds, sample.impossibleEnds, sample.pileUp, fixed.share, fixed.eps, fixed.falseEnds,
                 fixed.rho, fixed.T.empty() ? 0.0 : fixed.T[0]);
    {
        // what the reads at the ends say about stretches that stand at a second place: the odds that a molecule holding so many letters comes from there
        double clean = 0;
        for (const double v : counts.hangClean) clean += v;
        string line;
        for (int u = 10; u <= sample.strangerShown; u += 10) {
            char one[48];
            std::snprintf(one, sizeof(one), " %d:%.3g", u, ev::strangerOdds(sample, u));
            line += one;
        }
        std::fprintf(stderr, "[evidence] stretches reads_over_ends=%.0f cut_inside_as_well=%.0f shown_up_to=%d stranger_odds_by_letters_held=%s\n", clean, sample.strangerSeen,
                     sample.strangerShown, line.empty() ? " -" : line.c_str());
    }
    std::fprintf(stderr, "[evidence] overlaps: a third end shows the same letters %zu, the letters lie over themselves %zu; letters differ: two copies %zu, misread %zu\n",
                 done.third, done.little, done.copies, done.misread);
    std::fprintf(stderr, "[evidence] mode=%d ends=%zu open=%zu dead_ends=%zu reads=%zu single_read_letters=%d ends_read_beyond=%zu letters_beyond=%zu pairs_across=%zu candidates=%zu "
                         "pairs_of_ends=%zu sure=%zu graph_goes_on=%zu end_taken=%zu joins=%zu links=%zu seconds=%.1f price=%g not_asked=%zu shown_letters=%lld\n",
                 mode, done.ends, done.open, done.dead, done.reads, lone ? 1 : 0, done.shown, done.beyond, done.links, done.candidates, done.pairs, done.sure, done.fork, done.taken,
                 done.madeJoins, done.madeLinks, done.seconds, sample.price, done.left, done.lettersShown);
    return done;
}

}  // namespace evidencestage
}  // namespace ts
