// See crossed_joins.h.
#include "crossed_joins.h"

#include <algorithm>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "envflags.h"
#include "rule_count.h"
#include "second_layer_witness.h"

namespace ts {
namespace crossed {

using endstate::Decision;
using std::string;
using std::vector;

bool on() { return env::on("TESSERACT_CROSSED_JOINS", false); }

bool edit(const endstate::State& s, Decision& d, int more, int at) {
    if (d.guess.empty()) d.guess = d.text;
    if (at < 0) {                                             // in letters that both ends have: they are given up to there on either side
        if (!d.text.empty()) return false;
        d.trimA -= at;
        d.trimB += at;
        at = 0;
        if (d.trimB < 0) return false;
    }
    const int size = static_cast<int>(d.text.size());
    if (at > size) return false;
    if (more > 0) {
        d.text.insert(static_cast<size_t>(at), static_cast<size_t>(more), 'N');
        d.guess.insert(static_cast<size_t>(at), static_cast<size_t>(more), 'N');
    } else {
        const int here = std::min(-more, size - at);
        d.text.erase(static_cast<size_t>(at), static_cast<size_t>(here));
        d.guess.erase(static_cast<size_t>(at), static_cast<size_t>(here));
        d.trimB += -more - here;
    }
    return d.trimA < s.length(d.a) && d.trimB < s.length(d.b);
}

namespace {

using secondlayer::Witnesses;
using Outside = Witnesses::Outside;
constexpr int kWord = 23;                                     // letters that a mate needs on a contig to be found there (end_state.cpp)
constexpr uint64_t kAll = (uint64_t(1) << (2 * kWord)) - 1;
int code(char c) { switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2; case 'T': case 't': return 3; } return 4; }

// The last word before a join, or the first behind it, that has no open letter; `from`: letters between it and the untrimmed end. -1: there is none near.
int wordAt(const string& t, int cut, int most, uint64_t& word) {     // t: from the untrimmed end of the contig inwards
    for (int from = cut; from + kWord <= std::min(static_cast<int>(t.size()), cut + most); ++from) {
        int i = 0;
        for (word = 0; i < kWord && code(t[static_cast<size_t>(from + i)]) < 4; ++i) word = word << 2 | static_cast<uint64_t>(code(t[static_cast<size_t>(from + i)]));
        if (i == kWord) return from;
        from += i;
    }
    return -1;
}
uint64_t turned(uint64_t w) { uint64_t r = 0; for (int i = 0; i < kWord; ++i, w >>= 2) r = r << 2 | (3 - (w & 3)); return r; }

// By decision: the reads that hold the words on both sides, and that the state does not have at these ends.
std::map<size_t, vector<Outside>> elsewhere(const endstate::State& s, const endstate::Answer& a, const vector<size_t>& ask, const std::function<oneplace::PairSource()>& open, Counts& n) {
    struct Laid { bool right, rev; int at; };                 // a read that the state has at one of the two ends, along the join: from the end of a, or from that of b
    struct Place { size_t decision; int fromA, fromB, gap; std::multimap<std::pair<uint32_t, int>, Laid> known; };
    struct Named { size_t place; bool right; };
    vector<Place> place;
    std::unordered_map<uint64_t, vector<Named>> named;
    vector<bool> maybe(size_t(1) << 22, false);               // most words of the reads are none of these
    const auto bit = [](uint64_t w) { return static_cast<size_t>((w * 0x9e3779b97f4a7c15ULL) >> 42); };
    for (const size_t i : ask) {
        const Decision& d = a.d[i];
        if (!d.offReads) continue;
        uint64_t left = 0, right = 0;                         // along the join
        Place p{i, 0, 0, endstate::between(d), {}};
        p.fromA = wordAt(s.enter(d.a, d.trimA + s.lib.readMax), d.trimA, s.lib.readMax, left);
        p.fromB = wordAt(s.enter(d.b, d.trimB + s.lib.readMax), d.trimB, s.lib.readMax, right);
        if (p.fromA < 0 || p.fromB < 0 || p.fromA + p.gap + p.fromB + 2 * kWord > s.lib.readMax) continue;
        left = turned(left);                                  // it was read from the end inwards
        for (const int e : {d.a, d.b})
            for (const uint32_t k : s.atEnd[static_cast<size_t>(e)]) {
                const endstate::Fragment& f = s.fragments[k];
                for (int m = 0; m < 2; ++m)
                    for (int h = 0; h < s.onContigs(f, m); ++h) {
                        const endstate::Hit& x = s.hit(f, m)[h];
                        if (x.target != (e >> 1)) continue;
                        const bool right = e == d.b, turn = right == ((e & 1) != 0);         // the contig stands the other way round along the join
                        const int size = s.length(e), at = turn ? size - x.pos - s.reads.length(f.id, m) : x.pos;
                        p.known.insert({{f.id, m}, {right, (x.rev != 0) != turn, right ? at : at - size}});
                    }
            }
        for (const bool r : {false, true}) { named[r ? right : left].push_back({place.size(), r}); maybe[bit(r ? right : left)] = true; }
        place.push_back(std::move(p));
    }
    std::map<size_t, vector<Outside>> out;
    if (place.empty()) return out;
    struct Found { int gap; Outside read; };
    vector<vector<Found>> found(place.size());
    vector<std::set<string>> molecules(place.size());
    oneplace::PairSource next = open();
    oneplace::Pair pair;
    for (uint32_t id = 0; next && next(pair); ++id) {
        for (int m = 0; m < 2; ++m) {
            const string& t = pair.seq[m];
            const int size = static_cast<int>(t.size());
            for (const bool rev : {false, true}) {
                std::map<size_t, std::pair<vector<int>, vector<int>>> at;     // by place: where its left word begins, where its right one does
                uint64_t w = 0;
                for (int i = 0, run = 0; i < size; ++i) {
                    const int c = code(t[static_cast<size_t>(rev ? size - 1 - i : i)]);
                    if (c > 3) { run = 0; continue; }
                    w = (w << 2 | static_cast<uint64_t>(rev ? 3 - c : c)) & kAll;
                    if (++run < kWord || !maybe[bit(w)]) continue;
                    const auto q = named.find(w);
                    if (q == named.end()) continue;
                    for (const Named& x : q->second) { auto& z = at[x.place]; (x.right ? z.second : z.first).push_back(i - kWord + 1); }
                }
                for (const auto& z : at) {
                    const Place& p = place[z.first];
                    int l = -1, r = -1;
                    bool written = false;
                    for (const int i : z.second.first)
                        for (const int k : z.second.second)
                            if (const bool w = (k - p.fromB) - (i + kWord + p.fromA) == p.gap; l < 0 || (w && !written)) { l = i; r = k; written = w; }
                    if (l < 0 || (!written && z.second.first.size() * z.second.second.size() > 1)) continue;      // a word that stands twice in the read says no clear distance
                    const auto here = p.known.equal_range({id, m});
                    const int fromA = -p.fromA - kWord - l, fromB = p.fromB - r;
                    if (std::any_of(here.first, here.second, [&](const auto& k) { return k.second.rev == rev && k.second.at == (k.second.right ? fromB : fromA); })) continue;
                    if (!molecules[z.first].insert(pair.seq[0].substr(0, 2 * kWord) + ' ' + pair.seq[1].substr(0, 2 * kWord)).second) continue;      // its other mate, or a duplicate
                    Found f;
                    f.gap = (r - p.fromB) - (l + kWord + p.fromA);
                    f.read.at = fromA;
                    f.read.rev = rev;
                    for (int i = 0; i < size; ++i) {
                        const int c = code(t[static_cast<size_t>(i)]), y = static_cast<size_t>(i) < pair.qual[m].size() ? std::max(1, std::min(63, pair.qual[m][static_cast<size_t>(i)] - 33)) : 1;
                        f.read.letters.push_back(c > 3 ? 0 : static_cast<uint8_t>(y << 2 | c));
                    }
                    found[z.first].push_back(std::move(f));
                }
            }
        }
    }
    for (size_t i = 0; i < place.size(); ++i) {
        const bool written = std::any_of(found[i].begin(), found[i].end(), [&](const Found& f) { return f.gap == place[i].gap; });
        vector<Outside> say;
        for (Found& f : found[i]) if (written ? f.gap == place[i].gap : std::abs(f.gap - place[i].gap) <= Witnesses::most()) say.push_back(std::move(f.read));
        if (found[i].size()) {
            std::map<int, int> by;
            for (const Found& f : found[i]) ++by[f.gap];
            string t;
            for (const auto& x : by) t += " " + std::to_string(x.first) + ":" + std::to_string(x.second);
            const Decision& d = a.d[place[i].decision];
            std::fprintf(stderr, "[crossed-joins] copy x=%d%c y=%d%c gap=%d reads by gap:%s\n", (d.a >> 1) + 1, d.a & 1 ? '+' : '-', (d.b >> 1) + 1, d.b & 1 ? '-' : '+', place[i].gap, t.c_str());
        }
        if (say.empty()) continue;
        ++n.copies;
        out[place[i].decision] = std::move(say);
    }
    return out;
}

}  // namespace

Counts decide(const endstate::State& s, endstate::Answer& a, double bar, const std::function<oneplace::PairSource()>& open, int threads) {
    Counts n;
    vector<size_t> ask;
    for (size_t i = 0; i < a.d.size(); ++i) if (a.d[i].kind == Decision::Join) ask.push_back(i);
    n.asked = ask.size();
    if (ask.empty()) return n;
    secondlayer::Witnesses witnesses(s, threads);
    const vector<Decision> before = a.d;
    std::map<size_t, vector<Outside>> outside;                // by decision
    // Every change makes the reads likelier by the bar at least, so no length comes back; as many rounds as letters a read can be off by both ways are more than enough.
    for (int round = 0; !ask.empty(); ++round) {
        vector<secondlayer::Join> joins;
        for (const size_t i : ask) {
            const Decision& d = a.d[i];
            secondlayer::Join j;
            j.a = d.a;
            j.b = d.b;
            j.gap = endstate::between(d);
            j.trimA = d.trimA;
            j.trimB = d.trimB;
            j.text = d.text;
            j.exact = true;
            j.p = d.p;
            joins.push_back(std::move(j));
        }
        const auto theirs = [&] { vector<vector<Outside>> v; for (const size_t i : ask) v.push_back(outside.count(i) ? outside.at(i) : vector<Outside>()); return v; };
        vector<secondlayer::Proof> proof = witnesses.crossing(joins, theirs());
        if (!round && open) {
            vector<size_t> unseen;                            // a text that a read of these ends shows is not held against the reads of a copy
            for (size_t k = 0; k < ask.size(); ++k) if (!proof[k].shown) unseen.push_back(ask[k]);
            outside = elsewhere(s, a, unseen, open, n);
            if (!outside.empty()) proof = witnesses.crossing(joins, theirs());
        }
        vector<size_t> again;
        for (size_t k = 0; k < ask.size(); ++k) {
            Decision& d = a.d[ask[k]];
            const secondlayer::Proof& p = proof[k];
            const Decision& old = before[ask[k]];
            const int by = p.length.more;
            const bool other = by && p.length.odds >= bar, unknown = by && !other && p.length.reads && p.length.odds * bar > 1;
            if (round) {                                      // the letters that nobody has proven, as the reads that cross say
                for (size_t i = 0; i < d.text.size() && i < p.said.size(); ++i) if (d.text[i] == 'N' && p.said[i] != 'N') d.guess[i] = p.said[i];
            }
            Decision next = d;
            if (other && round < 16 && edit(s, next, by, p.length.at)) {
                next.offReads = true;
                d = next;
                again.push_back(ask[k]);
                continue;
            }
            if (other || unknown) {                           // nobody knows how many letters stand here
                Decision link;
                link.kind = Decision::Link;
                link.a = d.a;
                link.b = d.b;
                link.p = std::min(d.p, bar / (1 + bar));
                link.length = endstate::between(old);
                link.spread = std::max(1, std::abs(by));
                link.why = d.why + "; the reads across do not settle its length";
                d = link;
                ++n.open;
            } else if (round) {
                d.why += "; length by the reads across";
                ++n.changed;
            } else continue;
            std::fprintf(stderr, "[crossed-joins] %s x=%d%c y=%d%c gap=%d -> %d text=%s -> %s guess=%s odds=%.3g molecules=%d outside=%zu\n", d.kind == Decision::Link ? "open" : "changed", (d.a >> 1) + 1, d.a & 1 ? '+' : '-', (d.b >> 1) + 1,
                         d.b & 1 ? '-' : '+', endstate::between(old), endstate::between(d), old.text.empty() ? "-" : old.text.c_str(), d.text.empty() ? "-" : d.text.c_str(), d.guess.empty() ? "-" : d.guess.c_str(), p.length.odds, p.length.reads, outside.count(ask[k]) ? outside.at(ask[k]).size() : size_t(0));
        }
        ask.swap(again);
    }
    fired::add(fired::CrossedJoins, n.changed + n.open);
    std::fprintf(stderr, "[crossed-joins] asked=%zu other length=%zu open=%zu; asked of reads that lie at a copy=%zu\n", n.asked, n.changed, n.open, n.copies);
    return n;
}

}  // namespace crossed
}  // namespace ts
