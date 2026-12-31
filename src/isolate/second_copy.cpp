// See second_copy.h.
#include "second_copy.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <map>
#include <new>

#include "base_certainty.h"
#include "mosaic_open.h"
#include "p2_json.h"
#include "p2_kmer.h"
#include "records_copy.h"
#include "short_pieces.h"
#include "steady_sort.h"
#include "thin_organism.h"
#include "util.h"

namespace ts {
namespace secondcopy {

using std::pair;
using std::string;
using std::vector;

namespace {

constexpr double kHundredToOne = 2.326;                       // of a normal law: one in a hundred lies farther out on this side
constexpr size_t kFew = 1000;                                 // so many words tell how often the reads show the letters of a place

// Calls f(place, word) for every word of k letters, the same number for both strands, and f(place, 0) for a word with an open letter.
template <class F> void eachWord(const string& s, int k, F f) {
    constexpr uint64_t P = (uint64_t{1} << 61) - 1, B = 0x0f3a5c96b17d284bULL % P;
    const auto times = [](uint64_t a, uint64_t b) {
        const unsigned __int128 x = static_cast<unsigned __int128>(a) * b;
        const uint64_t y = static_cast<uint64_t>(x & P) + static_cast<uint64_t>(x >> 61);
        return y >= P ? y - P : y;
    };
    const auto plus = [](uint64_t a, uint64_t b) { const uint64_t y = a + b; return y >= P ? y - P : y; };
    const auto code = [](char c) { switch (c) { case 'A': case 'a': return 1; case 'C': case 'c': return 2; case 'G': case 'g': return 3; case 'T': case 't': return 4; default: return 0; } };
    if (s.size() < static_cast<size_t>(k)) return;
    const size_t K = static_cast<size_t>(k);
    uint64_t top = 1, back = 1, at = 1;                       // B^(k-1); 1/B; B^i for the first word
    for (size_t i = 1; i < K; ++i) top = times(top, B);
    for (uint64_t e = P - 2, b = B; e; e >>= 1, b = times(b, b)) if (e & 1) back = times(back, b);
    uint64_t one = 0, two = 0;                                // the word; the same of the other strand
    size_t open = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const uint64_t c = static_cast<uint64_t>(code(s[i])), d = 5 - c;
        if (i >= K) {
            const uint64_t gone = static_cast<uint64_t>(code(s[i - K]));
            one = plus(one, P - times(gone, top));
            two = times(plus(two, P - (5 - gone)), back);
            open -= gone == 0;
        }
        one = plus(times(one, B), c);
        two = plus(two, times(d, i < K ? at : top));
        at = times(at, B);
        open += c == 0;
        if (i + 1 >= K) f(i + 1 - K, open ? 0 : std::max<uint64_t>(1, std::min(one, two)));
    }
}

double middle(vector<pair<double, size_t>> v) { return thinorganism::middleDepth(std::move(v)); }

struct Word { uint64_t key; float depth; uint32_t times, contig, at; };       // of a thin contig; the deepest contig that has it, how many times it stands in contigs that are not thin, and where

struct Own { size_t from, to; long left, right, more; };      // [from, to) with its k - 1 letters; [left, right): the letters that are new; how many more of them than of others between

}  // namespace

Answer find(const vector<Contig>& contigs, int k, size_t reach, size_t least) {
    Answer a;
    vector<pair<double, size_t>> depths, away;
    for (const Contig& c : contigs) depths.push_back({c.depth, c.text->size()});
    a.main = middle(depths);
    if (a.main <= 0 || k < 1) return a;
    for (const auto& d : depths) away.push_back({std::fabs(std::log(std::max(d.first, 1e-9) / a.main)), d.second});
    a.spread = 1.4826 * middle(away);
    const double part = std::min(0.5, std::exp(-kHundredToOne * a.spread));
    a.thin = part * a.main;

    // The words of the thin contigs, and the deeper contigs that have them.
    vector<char> thin(contigs.size(), 0);
    vector<Word> words;
    for (size_t i = 0; i < contigs.size(); ++i) {
        const Contig& c = contigs[i];
        if (c.stays || c.depth <= 0 || c.depth >= a.thin || c.text->size() <= reach) continue;
        thin[i] = 1;
        ++a.asked;
        eachWord(*c.text, k, [&](size_t, uint64_t x) { if (x) words.push_back({x, 0.0F, 0, 0, 0}); });
    }
    if (a.asked == 0) return a;
    ::steady::sort(words.begin(), words.end(), [](const Word& x, const Word& y) { return x.key < y.key; });
    words.erase(std::unique(words.begin(), words.end(), [](const Word& x, const Word& y) { return x.key == y.key; }), words.end());
    const auto place = [&](uint64_t x) {
        const auto it = std::lower_bound(words.begin(), words.end(), x, [](const Word& w, uint64_t y) { return w.key < y; });
        return it != words.end() && it->key == x ? &*it : nullptr;
    };
    double thinnest = a.main;
    for (size_t i = 0; i < contigs.size(); ++i) if (thin[i]) thinnest = std::min(thinnest, contigs[i].depth);
    for (size_t i = 0; i < contigs.size(); ++i) {
        const Contig& c = contigs[i];
        if (part * c.depth <= thinnest) continue;             // deeper than none of them
        eachWord(*c.text, k, [&](size_t at, uint64_t x) {
            Word* w = x ? place(x) : nullptr;
            if (!w) return;
            w->times += !thin[i];
            if (static_cast<float>(c.depth) <= w->depth) return;
            w->depth = static_cast<float>(c.depth);
            w->contig = static_cast<uint32_t>(i);
            w->at = static_cast<uint32_t>(at);
        });
    }

    for (size_t i = 0; i < contigs.size(); ++i) {
        if (!thin[i]) continue;
        const Contig& c = contigs[i];
        const size_t n = c.text->size();
        Copy y;
        std::map<size_t, pair<size_t, size_t>> there;
        vector<Own> own;
        vector<pair<double, size_t>> beside;
        size_t run = 0, last = 0;                             // the own words in a row, and where the last one stands
        const auto close = [&] {
            if (run == 0) return;
            const size_t from = last + 1 - run, to = last + static_cast<size_t>(k);
            Own o{from, to, static_cast<long>(from + static_cast<size_t>(k)) - 1, static_cast<long>(last) + 1, 0};
            if (o.right <= o.left) o.right = o.left + 1;      // letters are missing here: one place that is new
            o.more = o.right - o.left;
            own.push_back(o);
            run = 0;
        };
        eachWord(*c.text, k, [&](size_t at, uint64_t x) {
            const Word* w = x ? place(x) : nullptr;
            const bool repeated = w && part * static_cast<double>(w->depth) > c.depth;
            if (repeated) beside.push_back({w->depth, 1});
            if (repeated && w->times == 1) {
                const size_t K = static_cast<size_t>(k);
                if (!y.here.empty() && at < y.here.back().second) y.here.back().second = at + K; else y.here.push_back({at, at + K});
                const auto it = there.insert({w->contig, {w->at, w->at + K}}).first;
                it->second = {std::min<size_t>(it->second.first, w->at), std::max<size_t>(it->second.second, w->at + K)};
            }
            if (!x || repeated) { close(); return; }
            ++run;
            last = at;
        });
        close();
        // What stands between two own stretches and is no longer than what is own in them stays with them. The shortest first.
        for (;;) {
            size_t best = own.size();
            long gap = 0;
            for (size_t j = 0; j + 1 < own.size(); ++j) {
                const long g = own[j + 1].left - own[j].right;
                if (own[j + 1].from > own[j].to && g > own[j].more + own[j + 1].more) continue;
                if (best == own.size() || g < gap) { best = j; gap = g; }
            }
            if (best == own.size()) break;
            Own& o = own[best];
            const Own& p = own[best + 1];
            o.more = std::max(0L, o.more + p.more - std::max(0L, gap));
            o.to = p.to;
            o.right = p.right;
            own.erase(own.begin() + static_cast<std::ptrdiff_t>(best) + 1);
        }
        if (!own.empty()) {                                   // and what stands between one of them and an end of the contig
            if (own.front().left <= own.front().more) { own.front().more -= own.front().left; own.front().from = 0; }
            if (static_cast<long>(n) - own.back().right <= own.back().more) own.back().to = n;
        }
        for (Own& o : own) {                                  // long enough for a contig
            if (o.to - o.from >= least) continue;
            const size_t more = std::min(n, least) - (o.to - o.from), right = std::min(n - o.to, std::max(more / 2, more - std::min(more, o.from)));
            o.to += right;
            o.from -= more - right;
        }
        for (size_t j = 1; j < own.size();) {
            if (own[j].from > own[j - 1].to) { ++j; continue; }
            own[j - 1].from = std::min(own[j - 1].from, own[j].from);
            own[j - 1].to = std::max(own[j - 1].to, own[j].to);
            own.erase(own.begin() + static_cast<std::ptrdiff_t>(j));
        }
        y.contig = i;
        for (const auto& t : there) y.there.push_back({t.first, t.second.first, t.second.second});
        y.repeated = n;
        for (const Own& o : own) { y.own.push_back({o.from, o.to}); y.repeated -= o.to - o.from; }
        if (y.repeated <= reach || y.repeated <= n - y.repeated || beside.empty()) continue;      // more of it stays than goes: a molecule with a text of its own
        y.beside = middle(beside);
        a.copies.push_back(std::move(y));
    }
    return a;
}

vector<Seen> look(const vector<Contig>& contigs, const Answer& a, const vector<certainty::Library>& libraries, int threads) {
    vector<vector<uint64_t>> here(a.copies.size()), beside(a.copies.size());
    p2::FixedCountTable table;
    for (size_t i = 0; i < a.copies.size(); ++i) {
        const Copy& c = a.copies[i];
        const auto add = [&](const string& s, size_t from, size_t to, vector<uint64_t>& of) {
            shortpieces::eachWord(s.substr(from, to - from), [&](uint64_t x) { of.push_back(x); }, [] {});
        };
        const string& text = *contigs[c.contig].text;
        for (const auto& t : c.here) add(text, t.first, t.second, here[i]);
        vector<uint64_t> all;                                 // of the thin contig: what stands beside is what it has not
        add(text, 0, text.size(), all);
        ::steady::sort(all.begin(), all.end());
        for (const Copy::Place& p : c.there) {                // as far on either side as the stretch is long
            const string& s = *contigs[p.contig].text;
            const size_t wide = p.to - p.from;
            add(s, p.from - std::min(p.from, wide), std::min(s.size(), p.to + wide), beside[i]);
        }
        const auto others = [&](vector<uint64_t>& of) { of.erase(std::remove_if(of.begin(), of.end(), [&](uint64_t x) { return std::binary_search(all.begin(), all.end(), x); }), of.end()); };
        others(beside[i]);
        if (beside[i].size() < kFew) {                        // it repeats a contig from end to end: then the genome, one word in 64
            for (const Contig& d : contigs)
                if (d.depth >= a.thin) shortpieces::eachWord(*d.text, [&](uint64_t x) { if (p2::mix64(x) % 64 == 0) beside[i].push_back(x); }, [] {});
            others(beside[i]);
        }
        for (const auto* of : {&here[i], &beside[i]}) for (const uint64_t x : *of) table.addKey(x);
    }
    vector<Seen> seen(a.copies.size());
    table.freeze(true, threads);
    const auto count = [&](uint64_t x) { table.hit(x); };
    if (table.size() == 0 || !certainty::eachPair(libraries, threads, 0, [&](size_t, const certainty::Read& one, const certainty::Read& two, int) {
            shortpieces::eachWord(one.seq, count, [] {});
            shortpieces::eachWord(two.seq, count, [] {});
        })) return seen;
    const auto often = [&](const vector<uint64_t>& of) {
        vector<pair<double, size_t>> v;
        for (const uint64_t x : of) v.push_back({table.count(x), 1});
        return middle(std::move(v));
    };
    for (size_t i = 0; i < seen.size(); ++i) seen[i] = {often(here[i]), often(beside[i])};
    return seen;
}

namespace {

Result ask(oneplace::Records& r, oneplace::Applied& rows, const vector<certainty::Library>& libraries, int threads, int mode, size_t reach, size_t least) {
    util::Timer time;
    Result out;
    out.mode = mode;
    const int k = r.graph->k();
    const oneplace::Written now = oneplace::written(r, certainty::smallLetters());
    vector<size_t> live;
    for (size_t i = 0; i < r.pieces->size(); ++i) if (!(*r.pieces)[i].drop) live.push_back(i);
    vector<Contig> contigs;
    for (size_t i = 0; i < live.size(); ++i)
        contigs.push_back({&now.texts[i], now.depths[i], now.finished[i] || (*r.pieces)[live[i]].tag.find("_plas") != string::npos});
    const Answer a = find(contigs, k, std::max(reach, least), least);
    out.main = a.main;
    vector<pair<double, size_t>> depths;
    vector<mosaic::Kept> kept;
    vector<Left> whole;
    vector<Seen> seen;
    if (!a.copies.empty()) { util::giveBackMemory(); seen = look(contigs, a, libraries, threads); }
    size_t stay = 0;
    for (size_t i = 0; i < a.copies.size(); ++i) {
        const Copy& c = a.copies[i];
        const string& text = now.texts[c.contig];
        const double depth = now.depths[c.contig];
        if (!seen[i].once(c, depth)) {
            std::fprintf(stderr, "[second-copy] contig length=%zu depth=%.1f repeated=%zu beside=%.1f reads_here=%.0f reads_beside=%.0f stays: this text may stand in the genome twice\n",
                         text.size(), depth, c.repeated, c.beside, seen[i].here, seen[i].beside);
            ++stay;
            continue;
        }
        std::fprintf(stderr, "[second-copy] contig length=%zu depth=%.1f repeated=%zu beside=%.1f reads_here=%.0f reads_beside=%.0f own_contigs=%zu\n",
                     text.size(), depth, c.repeated, c.beside, seen[i].here, seen[i].beside, c.own.size());
        out.letters += text.size();
        out.repeated += c.repeated;
        out.parts += c.own.size();
        depths.push_back({depth, text.size()});
        whole.push_back({text, depth});
        kept.push_back({live[c.contig], c.own});
    }
    out.contigs = whole.size();
    out.depth = middle(depths);
    std::fprintf(stderr, "[second-copy] mode=%d main_depth=%.1f spread=%.3f thin_below=%.1f molecule=%zu asked=%zu stay=%zu copy_depth=%.1f contigs=%zu letters=%zu repeated=%zu own_contigs=%zu seconds=%.1f\n",
                 mode, a.main, a.spread, a.thin, reach, a.asked, stay, out.depth, out.contigs, out.letters, out.repeated, out.parts, time.elapsed());
    if (mode != 1 || whole.empty()) return out;
    RecordsCopy other(r);
    oneplace::Applied followed = rows;
    out.moved = mosaic::part({}, {}, other.rec, kept).moved;
    oneplace::follow(followed, out.moved);
    std::stable_sort(whole.begin(), whole.end(), [](const Left& x, const Left& y) { return x.text.size() != y.text.size() ? x.text.size() > y.text.size() : x.text < y.text; });
    out.whole = std::move(whole);
    other.moveTo(r);
    std::swap(rows, followed);
    return out;
}

}  // namespace

Result run(oneplace::Records& r, oneplace::Applied& rows, const vector<certainty::Library>& libraries, int threads, int mode, size_t reach, size_t least) {
    Result none;
    none.mode = mode;
    if (mode == 0 || !r.graph) return none;
    string why;
    try {
        return ask(r, rows, libraries, threads, mode, reach, least);
    } catch (const std::bad_alloc&) {
        why = "not enough memory";
    } catch (const std::exception& e) {
        why = e.what();
    }
    util::leftOut("second-copy", why);                        // the contigs are what they were
    std::fprintf(stderr, "[second-copy] mode=%d idle=%s\n", mode, why.c_str());
    return none;
}

vector<string> names(const Result& r) {
    vector<string> v;
    for (const Left& x : r.whole) {
        char name[128];
        std::snprintf(name, sizeof(name), "COPY_%zu_length_%zu_cov_%.4f", v.size() + 1, x.text.size(), x.depth);
        v.emplace_back(name);
    }
    return v;
}

string json(const Result& r) {
    if (!r.wrote()) return "";
    p2::JsonObj j;
    j.u("contigs", r.contigs).u("letters", r.letters).u("repeated", r.repeated).u("own_contigs", r.parts);
    return j.done();
}

string html(const Result& r) {
    if (!r.wrote()) return "";
    const auto n = [](size_t v) { return util::commify(static_cast<long long>(v)); };
    char depth[96];
    std::snprintf(depth, sizeof(depth), "%.1f, where the genome has %.1f", r.depth, r.main);
    return n(r.contigs) + (r.contigs == 1 ? " thin contig" : " thin contigs") + " (depth " + depth + ") repeated " + n(r.repeated) + " bases of the other contigs: probably a second, closely related strain in the sample. " +
           "They stand whole in second_copies.fasta; what only they have is also in contigs.fasta.";
}

}  // namespace secondcopy
}  // namespace ts
