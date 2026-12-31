// See second_layer_apply.h.
#include "second_layer_apply.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <cstdio>
#include <memory>
#include <new>
#include <stdexcept>
#include <tuple>
#include <utility>

#include "end_state.h"
#include "ledger.h"
#include "mosaic_open.h"
#include "p2_json.h"
#include "records_copy.h"
#include "rule_count.h"
#include "second_layer.h"
#include "util.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {

using std::string;
using std::vector;

namespace {

constexpr char kPlaceholder = 'A';       // stands in the records where the file shows N (as in end_stage.cpp)

string name(int end) { return std::to_string((end >> 1) + 1) + ((end & 1) ? "R" : "L"); }     // by its number in the order of the scaffolds
string read(const string& s, int oriented) { return (oriented & 1) ? endstate::rc(s) : s; }
bool plainOverlap(const Join& j) { return j.text.empty() && j.gap < 0 && (j.trimA == 0 || j.trimB == 0); }

// The record in the words of one_place, which writes it: y follows x, both read along the join. `letters`: the contigs without N, but for places
// where no letter is known; `shown`: with.
oneplace::Join spelled(const Join& j, const vector<string>& letters, const vector<string>& shown) {
    oneplace::Join o;
    o.x = j.a ^ 1;
    o.y = j.b;
    o.road = oneplace::Road::Ends;
    o.p = j.p;
    o.gap = j.gap;
    if (!j.exact) {
        o.gap = o.distance = j.written();
        o.apart = j.was;
        if (j.was.length == 0) {
            o.apart.kind = j.gap >= 1 ? GapNote::Length::Estimated : GapNote::Length::Unknown;
            o.apart.measured = true;
            o.apart.estimate = j.gap;
            o.apart.spread = j.spread;
        }
        o.link = o.first = true;
        o.open = "no text";
        return o;
    }
    if (!plainOverlap(j)) {
        o.lostX = j.trimA;
        o.lostY = j.trimB;
        o.junction = o.plain = j.text;
        for (size_t i = 0; i < o.plain.size(); ++i) if (o.plain[i] == 'N') { o.plain[i] = kPlaceholder; o.unknown.push_back(i); }
        return o;
    }
    // One copy of the shared letters goes. Where the two contigs differ, neither letter is proven; where one is in doubt, the other counts.
    const string x = read(letters[o.x >> 1], o.x), y = read(letters[o.y >> 1], o.y);
    const string xs = read(shown[o.x >> 1], o.x), ys = read(shown[o.y >> 1], o.y);
    const size_t both = static_cast<size_t>(-j.gap);
    o.lostX = o.lostY = -j.gap;
    for (size_t i = 0; i < both; ++i) {
        const size_t u = x.size() - both + i;
        const bool sureX = xs[u] != 'N', sureY = ys[i] != 'N';
        o.plain += sureX || !sureY ? x[u] : y[i];
        if (o.plain.back() == 'N') o.plain.back() = y[i];     // only a placeholder stands in x
        if (o.plain.back() == 'N') { o.plain.back() = kPlaceholder; o.unknown.push_back(i); }
        o.junction += (sureX || sureY) && (x[u] == y[i] || sureX != sureY) ? o.plain.back() : 'N';
    }
    return o;
}

// The letters of a join that a single molecule bears out, by their place in what was written: the join itself, or its other strand.
// Which of the two the joiner tells: a text like GAATTC reads the same both ways.
std::map<size_t, Lone> loneLetters(const Join& j, bool other, const string& written) {
    std::map<size_t, Lone> r;
    if (j.lone.empty() || written.size() != j.text.size()) return r;
    const Join k = other ? turned(j) : j;
    for (size_t i = 0; i < k.text.size(); ++i) if (k.text[i] != 'N' && k.text[i] != written[i]) return r;
    for (const Lone& q : k.lone) r[static_cast<size_t>(q.at)] = q;
    return r;
}

// The new letters against the library: what the reads contradict or leave in doubt is N. Where this look lays no read, the letter stands on
// the molecules that the vote found there; the table names it as unseen, as it does everywhere in the contigs. The letters beside the join
// belong to the steps before and keep the judgement they have.
void judgeLetters(const oneplace::Applied& done, const vector<char>& guessed, oneplace::Records& r, const vector<certainty::Library>& libraries, int threads, Books& b) {
    using certainty::Action;
    using certainty::Site;
    vector<Site>& sites = *r.uncertain;
    const auto less = [](const Site& x, const Site& y) { return std::tie(x.record, x.position) < std::tie(y.record, y.position); };
    vector<Site> fresh;
    bool ask = false;                                         // the reads were asked what stands at a place that no letter was known for
    const bool agreed = oneplace::agreedLetters();
    if (certainty::mode() == 1) {
        vector<Site> held = certainty::smallLetters() == 2 || agreed ? certainty::heldPlaces(sites) : vector<Site>();
        if (agreed) {                                         // and the letters of an overlap on which its two contigs differ
            for (const oneplace::Applied::Spot& t : done.spots) {
                const EmitPiece& p = (*r.pieces)[t.piece];
                Site key;
                key.record = p.scaffold;
                key.position = p.objBegin + p.cutFrontSeq.size() + t.at;
                const size_t to = key.position + t.length;
                for (auto y = std::lower_bound(sites.begin(), sites.end(), key, less); y != sites.end() && y->record == key.record && y->position < to; ++y)
                    if (!y->placeholder && y->action == Action::Mask && y->best == 'N') held.push_back(*y);
            }
            ::steady::sort(held.begin(), held.end(), less);
        }
        vector<certainty::Stretch> only;                      // the only places where the answer is looked at: the joins, and the last letter of a stub that grew
        for (const oneplace::Applied::Spot& t : done.spots) {
            const EmitPiece& p = (*r.pieces)[t.piece];
            const size_t at = p.objBegin + p.cutFrontSeq.size() + t.at;
            only.push_back({p.scaffold, at - std::min<size_t>(1, t.at), at + t.length + 1});
        }
        certainty::SitesAway away(r.uncertain, true);         // the records are a copy, and without memory the layer is left out (run())
        const certainty::Stats st = certainty::run(*r.scaffolds, libraries, threads, 1, fresh, nullptr, nullptr, nullptr, held.empty() ? nullptr : &held, agreed, &only);
        if (!away.back()) throw std::bad_alloc();
        if (!st.idle.empty()) std::fprintf(stderr, "[second-layer] letters not judged: %s\n", st.idle.c_str());
        ask = st.idle.empty() && !held.empty();
    }
    vector<Site> add;
    vector<std::ptrdiff_t> answered;                          // the sites whose letter is known now
    for (const oneplace::Applied::Spot& t : done.spots) {
        const EmitPiece& p = (*r.pieces)[t.piece];
        const size_t base = p.objBegin + p.cutFrontSeq.size();
        const Join& j = b.entries[t.join].join;
        std::map<size_t, Lone> lone = j.grows ? std::map<size_t, Lone>() : loneLetters(j, t.turned, p.seq.substr(t.at, t.length));
        size_t from = t.at, to = t.at + t.length;
        if (j.grows) {                                        // the last letter stands in the stub
            const bool right = to + 1 == p.seq.size();
            for (const Lone& q : j.lone) lone[right ? static_cast<size_t>(q.at) : t.length - static_cast<size_t>(q.at)] = q;
            if (right) ++to; else --from;
        }
        for (size_t at = from; at < to; ++at) {
            Site key;
            key.record = p.scaffold;
            key.position = base + at;
            const auto own = std::lower_bound(sites.begin(), sites.end(), key, less);
            const auto now = std::lower_bound(fresh.begin(), fresh.end(), key, less);
            const bool open = own != sites.end() && !less(key, *own), told = now != fresh.end() && !less(key, *now);
            if (open && own->closed) continue;                // two molecules said it at an earlier join
            if (open) {                                       // N already; the table names the letter that the reads show there, if they show one
                if (agreed && ask && told && certainty::agreed(*now)) {
                    char& stands = (*r.pieces)[t.piece].seq[at];
                    stands = (*r.scaffolds)[p.scaffold][base + at] = (*r.judged)[p.scaffold][base + at] = now->best;
                    certainty::closeSite(*own, *now);
                    ++b.agreed;
                    continue;
                }
                if (ask && !agreed && own->placeholder && !told) { answered.push_back(own - sites.begin()); continue; }      // the reads show the very letter that held the place, beyond doubt
                if (ask && own->placeholder) {                // applyMask() shows it only if a read does
                    if (told && now->action != Action::Unseen) { own->wrong = now->wrong; own->forWritten = now->forWritten; }
                } else if (!guessed[t.join]) own->written = 'N';
                if (told && now->action != Action::Unseen) { own->best = now->best; own->fragments = now->fragments; own->forBest = now->forBest; own->chance = now->chance; }
            } else {
                const auto one = lone.find(at - from);
                const bool known = told && certainty::sure(*now);              // one molecule shows it, and it is as good as other letters: shown small, no open one
                if ((!told || known || now->action == Action::Keep) && one != lone.end()) {      // it stays, and the table says on how little it stands
                    key.action = Action::Doubt;
                    key.written = p.seq[at];
                    key.wrong = one->second.wrong;
                    key.fragments = key.forWritten = 1;
                    key.oneMolecule = !one->second.count;
                    if (one->second.count) {                      // one molecule alone says how many there are: an uncertain letter
                        key.action = Action::Mask;
                        key.best = key.written;
                        add.push_back(key);
                        b.blanks.push_back({t.piece, at, true});
                        ++b.doubted;
                        continue;
                    }
                    add.push_back(key);
                    ++b.lone;
                    continue;
                }
                if (!told || now->action == Action::Mixed || now->action == Action::Keep) continue;
                add.push_back(*now);
                if (now->action == Action::Unseen) { ++b.unseen; continue; }
                if (known) { ++b.lone; continue; }
                add.back().action = Action::Mask;
                ++b.doubted;
            }
            b.blanks.push_back({t.piece, at});
        }
    }
    ::steady::sort(answered.begin(), answered.end());
    answered.erase(std::unique(answered.begin(), answered.end()), answered.end());
    for (size_t i = answered.size(); i-- > 0;) sites.erase(sites.begin() + answered[i]);
    if (certainty::longList(sites)) {                         // without a second list, where every place has one row
        vector<Site> inOrder = add;
        ::steady::sort(inOrder.begin(), inOrder.end(), less);
        const auto once = [&](const vector<Site>& list) { return std::adjacent_find(list.begin(), list.end(), [&](const Site& x, const Site& y) { return !less(x, y); }) == list.end(); };
        if (once(inOrder) && once(sites)) return certainty::addSites(sites, std::move(inOrder));
    }
    sites.insert(sites.end(), add.begin(), add.end());        // two joins speak of one letter: both rows stay
    ::steady::sort(sites.begin(), sites.end(), less);
}

Decided voted(const oneplace::Written& now, const oneplace::Records& r, const vector<certainty::Library>& libraries, int threads) {
    const auto own = static_cast<size_t>(std::count_if(r.pieces->begin(), r.pieces->end(), [](const EmitPiece& p) { return !p.drop; }));     // the short pieces stand behind them
    certainty::SitesAway away(r.uncertain);
    Decided d = solve(now.texts, now.finished, oneplace::fromUnitigs(*r.graph), [&] { return oneplace::readPairs(libraries); }, threads, Care(), nullptr, false, own);
    if (away.back()) return d;
    d = Decided();
    away.backOrEnd();
    throw std::bad_alloc();                                   // the layer is left out (run())
}

string oneLine(string s) {               // a reason inside a table
    for (char& c : s) if (c == '\t' || c == '\n' || c == '\r') c = ' ';
    return s;
}

}  // namespace

Voter& voter() {
    static Voter s = voted;
    return s;
}

string misfit(const Join& j, const vector<size_t>& lengths, const vector<char>& closed) {
    const int ends = 2 * static_cast<int>(lengths.size());
    if (j.a < 0 || j.b < 0 || j.a >= ends || j.b >= ends) return "no such contig end";
    if ((j.a >> 1) == (j.b >> 1)) return "both ends are of one contig";      // a circle is proven elsewhere, or stays linear
    if (closed[j.a >> 1] || closed[j.b >> 1]) return "a finished molecule";
    if (!j.exact) return "";
    const long la = static_cast<long>(lengths[j.a >> 1]), lb = static_cast<long>(lengths[j.b >> 1]);
    if (j.trimA < 0 || j.trimB < 0 || j.trimA >= la || j.trimB >= lb) return "it gives up a whole contig";
    if (static_cast<long>(j.text.size()) != static_cast<long>(j.gap) + j.trimA + j.trimB) return "text and distance do not agree";
    if (-static_cast<long>(j.gap) >= std::min(la, lb)) return "the overlap is as long as a contig";
    if (j.text.find_first_not_of("ACGTN") != string::npos) return "other letters than A C G T N";
    if (j.text.find(string(kShortestRun, 'N')) != string::npos) return "a gap in the text of a join";
    return "";
}

Decided throughPieces(const Decided& d, const vector<string>& texts, size_t contigs, Books& b) {
    Decided r = throughPieces(d, texts, contigs);
    b.through += r.through;
    b.stopped += r.stopped;
    return r;
}

namespace {

// The written joins and links beside which the molecules show two texts, by their number among the entries, with the reason.
std::vector<std::pair<size_t, string>> twoTexts(const Books& b, const oneplace::Records& r, const vector<certainty::Library>& libraries, int threads) {
    vector<mosaic::Spot> joins, links;
    for (size_t i = 0; i < b.entries.size(); ++i) {
        const Entry& e = b.entries[i];
        if (!e.open.empty() || e.join.grows) continue;
        if (e.join.exact) { joins.push_back({e.piece, e.at, e.length, i}); continue; }
        const EmitPiece &p = (*r.pieces)[e.piece], &q = (*r.pieces)[e.piece + 1];
        links.push_back({p.scaffold, p.objEnd, q.objBegin - p.objEnd, i});
    }
    std::vector<std::pair<size_t, string>> out;
    for (const bool link : {false, true}) {
        const vector<mosaic::Spot>& spots = link ? links : joins;
        if (spots.empty()) continue;
        const mosaic::Refused x = link ? mosaic::twoTextsInScaffolds(spots, r, libraries, threads) : mosaic::twoTexts(spots, r, libraries, threads);
        std::fprintf(stderr, "[mosaic] %s=%zu refused=%zu%s%s\n", link ? "links" : "joins", spots.size(), x.joins.size(), x.idle.empty() ? "" : " idle=", x.idle.c_str());
        for (const auto& y : x.joins)
            out.push_back({y.first, "two texts meet there: leave=" + std::to_string(y.second.leave) + " come=" + std::to_string(y.second.come) + " tie=" + std::to_string(y.second.tie) +
                                        " odds=" + std::to_string(static_cast<int>(y.second.odds))});
    }
    return out;
}

}  // namespace

Books apply(const Decided& d, const oneplace::Written& now, oneplace::Records& r, oneplace::Applied& before,
            const vector<certainty::Library>& libraries, int threads) {
    util::Timer time;
    Books b;
    b.contigs = now.texts.size();
    vector<string> letters;
    vector<size_t> lengths;
    std::map<size_t, vector<size_t>> held;                    // small letters 2: places without a known letter, by scaffold
    if (r.uncertain && certainty::smallLetters() == 2) for (const certainty::Site& y : *r.uncertain) if (y.placeholder) held[y.record].push_back(y.position);
    for (const EmitPiece& p : *r.pieces) {
        if (p.drop) continue;
        letters.push_back(p.seq);
        lengths.push_back(p.seq.size());
        const size_t base = p.objBegin + p.cutFrontSeq.size();
        if (const auto h = held.find(p.scaffold); h != held.end()) for (const size_t at : h->second) if (at >= base && at < base + p.seq.size()) letters.back()[at - base] = 'N';
    }

    // ---- what can be written: every end once, joins before links; two records at one end speak against each other
    for (const vector<Join>* v : {&d.joins, &d.links})
        for (const Join& j : *v) {
            Entry e;
            e.join = j.a <= j.b ? j : turned(j);              // told from either side, in any order: the same records
            e.open = j.exact != (v == &d.joins) ? "neither a join nor a link" : !j.exact && !r.links ? "links are not asked for" : misfit(j, lengths, now.finished);
            b.entries.push_back(std::move(e));
        }
    std::stable_sort(b.entries.begin(), b.entries.end(), [](const Entry& x, const Entry& y) {
        return std::make_tuple(!x.join.exact, x.join.a, x.join.b) < std::make_tuple(!y.join.exact, y.join.a, y.join.b);
    });
    vector<int> joinsAt(2 * lengths.size(), 0), linksAt(2 * lengths.size(), 0);
    const auto counts = [&](vector<int>& at, bool exact) {
        for (const Entry& e : b.entries) if (e.open.empty() && e.join.exact == exact) { ++at[e.join.a]; ++at[e.join.b]; }
    };
    counts(joinsAt, true);
    for (Entry& e : b.entries) if (e.open.empty() && e.join.exact && std::max(joinsAt[e.join.a], joinsAt[e.join.b]) > 1) e.open = "two joins at one end";
    counts(linksAt, false);
    for (Entry& e : b.entries)
        if (e.open.empty() && !e.join.exact) {
            if (joinsAt[e.join.a] + joinsAt[e.join.b] > 0) e.open = "a join has its end";
            else if (std::max(linksAt[e.join.a], linksAt[e.join.b]) > 1) e.open = "two links at one end";
        }
    vector<oneplace::Join> joins;
    for (const Entry& e : b.entries) {
        joins.push_back(e.open.empty() ? spelled(e.join, letters, now.texts) : oneplace::Join());
        if (!e.open.empty()) { joins.back().open = "left out"; joins.back().link = false; }
    }
    // A contig between two joins: what they give up must not meet, unless both give up only letters that they share with it.
    vector<vector<size_t>> takers(lengths.size());
    for (size_t i = 0; i < joins.size(); ++i) if (joins[i].made()) { takers[joins[i].x >> 1].push_back(i); takers[joins[i].y >> 1].push_back(i); }
    for (size_t c = 0; c < takers.size(); ++c) {
        if (takers[c].size() < 2) continue;
        long given = 0;
        bool shared = true;
        for (const size_t i : takers[c]) {
            given += (joins[i].x >> 1) == static_cast<int>(c) ? joins[i].fromX() : joins[i].fromY();
            shared &= plainOverlap(b.entries[i].join);
        }
        if (shared || given < static_cast<long>(lengths[c])) continue;
        const size_t weaker = b.entries[takers[c][1]].join.p < b.entries[takers[c][0]].join.p ? takers[c][1] : takers[c][0];
        joins[weaker].open = "left out";
        b.entries[weaker].open = "the contig is too short for both of its joins";
    }

    // ---- into the records
    vector<char> drop;
    for (const EmitPiece& p : *r.pieces) drop.push_back(p.drop != 0);
    const oneplace::Applied done = oneplace::apply(joins, r);
    for (size_t i = 0; i < b.entries.size(); ++i)             // until found among the written ones
        if (b.entries[i].open.empty()) b.entries[i].open = b.entries[i].join.exact ? "it would close a ring" : "a ring, or a piece that is not written stands behind the end";
    for (const oneplace::Applied::Spot& t : done.spots) {
        Entry& e = b.entries[t.join];
        e.open.clear();
        e.piece = t.piece;
        e.at = t.at;
        e.length = t.length;
        b.letters += t.length;
    }
    if (!done.linked.empty()) {
        vector<size_t> pieceOf;                               // contig -> its piece now
        for (size_t i = 0; i < drop.size(); ++i) if (!drop[i]) pieceOf.push_back(done.moved[i].piece);
        for (const size_t i : done.linked) {
            Entry& e = b.entries[i];
            e.open.clear();
            const size_t x = pieceOf[e.join.a >> 1], y = pieceOf[e.join.b >> 1];
            e.piece = (*r.pieces)[x].ordinal < (*r.pieces)[y].ordinal ? x : y;
        }
    }
    size_t tied = 0;
    for (const Entry& e : b.entries) {
        if (!e.open.empty() || !e.join.grows) continue;
        if (!e.join.exact) { ++tied; continue; }
        ++b.grown;
        b.grownLetters += e.join.text.size() + 1;
        b.letters -= e.length;
    }
    b.joins = done.joins - b.grown;
    b.links = done.links - tied;
    for (const Entry& e : b.entries) b.leftOut += !e.open.empty();
    b.records = done.records;
    b.gapsClosed = done.gapsClosed;
    b.gapsRenewed = done.renewed;
    b.gapsGivenUp = done.gapsCut + done.displaced - tied;     // the gap behind an end that grew is there still, and shorter
    if (b.wrote()) {
        vector<char> guessed(b.entries.size(), 0);            // the letter under the N is one of a contig, not a placeholder
        for (size_t i = 0; i < b.entries.size(); ++i) guessed[i] = plainOverlap(b.entries[i].join);
        judgeLetters(done, guessed, r, libraries, threads, b);
        b.open = b.blanks.size();
        vector<vector<oneplace::Applied::Moved>> moved;
        for (const oneplace::Applied::Moved& m : done.moved) moved.push_back({m});
        b.moved = done.moved;
        oneplace::follow(before, moved);
        for (const Entry& e : b.entries) {
            if (!e.open.empty() || !e.join.exact) continue;
            char row[160];
            // The outermost letter of an end that grew is the stub it was joined to: the first of the contig, or the last.
            if (e.join.grows) std::snprintf(row, sizeof(row), "SL\tgrown:p=%.4f%s\t%zu\t%zu\t%zu", e.join.p, madeBy(e.join), e.at == 1 ? 0 : e.at, e.at + e.length + (e.at != 1), e.length + 1);
            else std::snprintf(row, sizeof(row), "SL\tjoin:gap=%d:p=%.4f:price=%ld%s\t%zu\t%zu\t%zu", e.join.gap, e.join.p, price(e.join), madeBy(e.join), e.at, e.at + e.length, e.length);
            before.editRows.emplace_back(row);
            before.editPieces.push_back(e.piece);
        }
        before.joins += b.joins;
        before.links += b.links;
    }
    if (b.agreed) std::fprintf(stderr, "[second-layer] open letters that two molecules or more agree on: %zu written\n", b.agreed);
    b.seconds = time.elapsed();
    return b;
}

namespace {
// An end that grows is written as a join with a stub: a record of its own that holds the last letter of the text. So all tables follow as they do
// for any join. A gap of the scaffold behind the end is tied anew between the stubs, shorter by what grew into it, and so is a link of `d`.
// Returns the end behind which each stub stands, by the outer end of the stub.
std::map<int, int> addStubs(Decided& d, oneplace::Written& now, oneplace::Records& r) {
    std::map<int, int> grownAt;
    if (d.grown.empty()) return grownAt;
    const size_t contigs = now.texts.size();
    vector<size_t> live;
    vector<int> number(r.pieces->size(), -1);
    for (size_t i = 0; i < r.pieces->size(); ++i) if (!(*r.pieces)[i].drop) { number[i] = static_cast<int>(live.size()); live.push_back(i); }
    vector<char> taken(2 * contigs, 0);                       // 1 by a link, 2 by a join
    for (const auto* list : {&d.links, &d.joins}) for (const Join& j : *list) for (const int e : {j.a, j.b}) if (e >= 0 && static_cast<size_t>(e) < taken.size()) taken[static_cast<size_t>(e)] = list == &d.joins ? 2 : 1;
    // The end that a gap of the scaffold sets behind this one: -1 none, -2 one that has to stay as it is.
    const auto behind = [&](int e, long& gap) {
        const size_t i = live[static_cast<size_t>(e >> 1)], q = (e & 1) ? i + 1 : i - 1;
        const vector<EmitPiece>& P = *r.pieces;
        if (q >= number.size() || P[q].scaffold != P[i].scaffold) return -1;
        if (!((e & 1) ? P[i].cutBackSeq : P[i].cutFrontSeq).empty() || !((e & 1) ? P[q].cutFrontSeq : P[q].cutBackSeq).empty() || number[q] < 0 || !r.links) return -2;
        const int other = 2 * number[q] + !(e & 1);
        gap = static_cast<long>((e & 1) ? P[q].objBegin - P[i].objEnd : P[i].objBegin - P[q].objEnd);
        return taken[static_cast<size_t>(other)] ? -1 : other;    // what is decided there puts the gap aside
    };
    std::map<int, int> stubOf;                                // end -> outer end of its stub
    std::map<int, long> letters;
    for (const Growth& g : d.grown) {
        if (g.end < 0 || static_cast<size_t>(g.end) >= taken.size() || taken[static_cast<size_t>(g.end)] == 2 || g.text.size() < 2 || now.finished[static_cast<size_t>(g.end >> 1)] || stubOf.count(g.end)) continue;
        const EmitPiece host = (*r.pieces)[live[static_cast<size_t>(g.end >> 1)]];
        long gap = 0;
        if (!((g.end & 1) ? host.cutBackSeq : host.cutFrontSeq).empty() || behind(g.end, gap) == -2) continue;
        EmitPiece stub;
        stub.scaffold = r.scaffolds->size();
        stub.objEnd = 1;
        stub.seq = g.text.back();
        stub.tag = host.tag;
        stub.cov = host.cov;
        Join j;
        j.a = g.end;
        j.b = 2 * static_cast<int>(now.texts.size());
        j.text = g.text.substr(0, g.text.size() - 1);
        j.trimA = g.trim;
        j.gap = static_cast<int>(j.text.size()) - g.trim;
        j.exact = j.grows = true;
        j.p = 1 - g.wrong;
        j.lone = g.lone;
        j.reason = g.known ? string(kEndPiece) + ", with the letters before it" : "letters behind an open end, shown by molecules whose other mate stands in the contig alone";
        stubOf[g.end] = j.b + 1;
        letters[g.end] = static_cast<long>(g.text.size()) - g.trim;
        const auto more = [&](auto& list, const auto& x) { if (list.size() == stub.scaffold) list.push_back(x); };      // a list that is not kept stays empty
        more(*r.scaffolds, stub.seq);
        more(*r.judged, stub.seq);
        more(*r.paths, GfaPath());
        if (r.tags->size() == stub.scaffold) r.tags->push_back(string((*r.tags)[host.scaffold]));
        if (r.covs->size() == stub.scaffold) r.covs->push_back(double((*r.covs)[host.scaffold]));
        if (r.blocks->size() == stub.scaffold) r.blocks->push_back(size_t((*r.blocks)[host.scaffold]));
        if (r.phases->size() == stub.scaffold) r.phases->push_back(int((*r.phases)[host.scaffold]));
        if (r.recordStage) {
            p2::RecordRow row;
            row.piece = r.pieces->size();
            row.lenBefore = row.lenAfter = 1;
            r.recordStage->rows.push_back(row);
        }
        r.pieces->push_back(std::move(stub));
        now.texts.push_back(g.text.substr(g.text.size() - 1));
        now.finished.push_back(0);
        now.depths.push_back(host.cov);
        d.joins.push_back(std::move(j));
    }
    const auto left = [&](long gap, long grown) { return static_cast<int>(std::max<long>(static_cast<long>(kShortestRun), gap - grown)); };
    for (Join& j : d.links)
        for (int* e : {&j.a, &j.b})
            if (const auto s = stubOf.find(*e); s != stubOf.end()) { j.gap = left(j.gap, letters[*e]); *e = s->second; }
    for (const auto& s : stubOf) {
        grownAt[s.second] = s.first;
        if (taken[static_cast<size_t>(s.first)]) continue;    // its link puts the gap of the scaffold aside
        long gap = 0;
        const int other = behind(s.first, gap);
        if (other < 0 || (stubOf.count(other) && other < s.first)) continue;    // none, or told from the other side
        const auto o = stubOf.find(other);
        Join j;
        j.a = s.second;
        j.b = o == stubOf.end() ? other : o->second;
        const long grown = letters[s.first] + (o == stubOf.end() ? 0 : letters[other]);
        j.gap = left(gap, grown);
        const GapNotes& known = (*r.pieces)[live[static_cast<size_t>(s.first >> 1)] + (s.first & 1)].gap;    // of the gap: the piece behind it has them
        j.was = notesTogether(known, static_cast<size_t>(gap));
        if (known.empty()) { j.was.kind = GapNote::Length::Estimated; j.was.measured = true; j.was.estimate = static_cast<int>(gap); }   // letters, counted
        j.was.estimate -= static_cast<int>(grown);
        if (j.was.kind == GapNote::Length::Overlap || (j.was.kind == GapNote::Length::Estimated && j.was.estimate < 1)) j.was.kind = GapNote::Length::Unknown;
        j.grows = true;
        j.exact = false;
        j.reason = "the gap that was there, shorter by what grew into it";
        d.links.push_back(std::move(j));
    }
    return grownAt;
}

// The first letter of a grown end, counted outwards, that the reads leave open; -1 none. A row that one molecule counted is not one: what comes
// behind it is known, and so it is up to the end of a piece that the end took with it (`known` letters).
int firstOpen(const Books& b, const Entry& e, const oneplace::Records& r, int known) {
    const bool right = e.at + e.length + 1 == (*r.pieces)[e.piece].seq.size();
    int first = -1;
    for (const Letter& t : b.blanks) {
        if (t.count || t.piece != e.piece || t.at + 1 < e.at || t.at > e.at + e.length) continue;
        const int i = static_cast<int>(right ? static_cast<long>(t.at) - static_cast<long>(e.at) : static_cast<long>(e.at + e.length) - 1 - static_cast<long>(t.at));
        if (i >= 0 && (i >= known || i == static_cast<int>(e.length)) && (first < 0 || i < first)) first = i;
    }
    return first;
}
}  // namespace

Books run(oneplace::Records& r, const vector<string>& pieces, const vector<certainty::Library>& libraries, int threads, int mode, oneplace::Applied& before, const Step& step) {
    util::Timer time;
    Books b, ways;
    Decided d;
    double asked = 0;
    // The assembly is there already. Whatever goes wrong here, a read file that ends early or too little memory, leaves it as it was: all is
    // done on a copy, which takes the place of the records at the very end.
    const auto stage = [&] {
        const oneplace::Written now = oneplace::written(r);
        oneplace::Written all = now;
        all.texts.insert(all.texts.end(), pieces.begin(), pieces.end());
        all.finished.resize(all.texts.size(), 0);
        if (!r.graph) d.idle = "no graph";
        else if (!oneplace::readPairs(libraries)) d.idle = "no read pairs";
        else d = throughPieces((step.voter ? step.voter : voter())(all, r, libraries, threads), all.texts, now.texts.size(), ways);
        asked = time.elapsed();
        vector<Entry> refused;
        for (;;) {
            RecordsCopy other(r);
            oneplace::Applied rows = before;
            Decided all = d;
            oneplace::Written with = now;
            const std::map<int, int> grownAt = addStubs(all, with, other.rec);
            b = apply(all, with, other.rec, rows, libraries, threads);
            b.contigs = now.texts.size();
            for (Entry& e : b.entries) {                     // a link between two ends that grew is still the link between those ends
                if (e.join.grows || e.join.exact) continue;
                int a = e.join.a, z = e.join.b;
                for (int* x : {&a, &z}) if (const auto s = grownAt.find(*x); s != grownAt.end()) *x = s->second;
                for (const Join& j : d.links) if (std::minmax(j.a, j.b) == std::minmax(a, z)) e.join = j.a <= j.b ? j : turned(j);
            }
            // An open letter says nothing at the end of a contig: the end grows up to the last one that stands. And no stub may be left alone.
            bool again = false;
            const auto endOf = [&](int e) {                  // the end that grows by this stub, or itself
                for (const Entry& x : b.entries) if (x.join.grows && x.join.exact && (std::max(x.join.a, x.join.b) >> 1) == (e >> 1)) return std::min(x.join.a, x.join.b);
                return e;
            };
            const auto shorten = [&](int end, size_t to) {
                for (Growth& g : d.grown) if (g.end == end && g.text.size() > to) {
                    g.text.resize(to);
                    while (!g.lone.empty() && (static_cast<size_t>(g.lone.back().at) >= g.text.size() || (g.lone.back().count && static_cast<size_t>(g.lone.back().at) + 1 == g.text.size()))) {
                        g.text.resize(std::min(g.text.size(), static_cast<size_t>(g.lone.back().at)));      // no open letter at the very end
                        g.lone.pop_back();
                    }
                    again = true;
                }
            };
            for (const Entry& e : b.entries) {
                if (!e.join.grows) continue;
                if (!e.open.empty()) { shorten(endOf(e.join.a), 0); shorten(endOf(e.join.b), 0); continue; }
                const auto g = std::find_if(d.grown.begin(), d.grown.end(), [&](const Growth& x) { return x.end == std::min(e.join.a, e.join.b); });
                const int open = e.join.exact ? firstOpen(b, e, other.rec, g == d.grown.end() ? 0 : g->known) : -1;
                if (open >= 0) shorten(std::min(e.join.a, e.join.b), static_cast<size_t>(open));
            }
            if (again) continue;
            if (b.wrote() && (mosaic::mode() & 1)) {
                const auto against = twoTexts(b, other.rec, libraries, threads);
                const auto same = [](const Join& x, const Join& y) { return x.exact == y.exact && std::minmax(x.a, x.b) == std::minmax(y.a, y.b); };
                for (const auto& x : against) {
                    Entry e = b.entries[x.first];
                    e.open = x.second;
                    vector<Join>& list = e.join.exact ? d.joins : d.links;
                    list.erase(std::remove_if(list.begin(), list.end(), [&](const Join& j) { return same(j, e.join); }), list.end());
                    refused.push_back(std::move(e));
                }
                if (!against.empty()) continue;               // the others once more, without them
            }
            if (mode == 1) { other.moveTo(r); std::swap(before, rows); }
            break;
        }
        b.twoTexts = refused.size();
        b.leftOut += refused.size();
        b.entries.insert(b.entries.end(), refused.begin(), refused.end());
    };
    const auto idle = [&](const string& why) {
        b = ways = Books();
        d = Decided();
        d.idle = why;
        util::leftOut(step.name, why);
        b.contigs = static_cast<size_t>(std::count_if(r.pieces->begin(), r.pieces->end(), [](const EmitPiece& p) { return !p.drop; }));
    };
    try {
        stage();
    } catch (const std::bad_alloc&) {
        idle("not enough memory");
    } catch (const std::exception& e) {
        idle(e.what());
    }
    b.mode = mode;
    b.idle = d.idle;
    if (b.idle.empty() && !b.wrote()) b.quiet = !d.quiet.empty() ? d.quiet : "what the reads show cannot be written between two contigs";
    b.pieces = pieces.size();
    b.through = ways.through;
    b.stopped = ways.stopped;
    for (const string& l : d.log) std::fprintf(stderr, "[%s] %s\n", step.name, l.c_str());
    const char* verb = mode == 1 ? "" : "would_be_";
    for (const Entry& e : b.entries) {
        const Join& j = e.join;
        if (j.grows && !j.exact) continue;
        if (j.grows) {
            std::fprintf(stderr, "[%s] %s%s a=%s letters=%zu text=%s p=%.6f%s%s%s%s\n", step.name, e.open.empty() ? verb : "", e.open.empty() ? "grown" : "left_out", name(j.a).c_str(), j.text.size() + 1, j.text.c_str(), j.p, *madeBy(j) ? " " : "", *madeBy(j) ? madeBy(j) + 1 : "", e.open.empty() ? "" : " why=", e.open.c_str());
            if (e.open.empty()) fired::add(fired::LayerGrow);
            continue;
        }
        std::fprintf(stderr, "[%s] %s%s a=%s b=%s gap=%d", step.name, e.open.empty() ? verb : "", !e.open.empty() ? "left_out" : j.exact ? "joined" : "linked",
                     j.a < 0 ? "-" : name(j.a).c_str(), j.b < 0 ? "-" : name(j.b).c_str(), j.gap);
        if (j.exact) std::fprintf(stderr, " cut=%d,%d text=%s", j.trimA, j.trimB, j.text.empty() ? "-" : j.text.c_str());
        else std::fprintf(stderr, " spread=%.0f", j.spread);
        std::fprintf(stderr, " p=%.6f", j.p);
        if (j.exact) std::fprintf(stderr, " price=%ld%s%s", price(j), *madeBy(j) ? " " : "", *madeBy(j) ? madeBy(j) + 1 : "");
        std::fprintf(stderr, "%s%s\n", e.open.empty() ? "" : " why=", e.open.c_str());
    }
    std::fprintf(stderr, "[%s] mode=%d contigs=%zu short_pieces=%zu joins=%zu links=%zu through_short_pieces=%zu stopped_in_one=%zu left_out=%zu joined_contigs=%zu letters=%zu open_letters=%zu of_one_molecule=%zu not_borne_out=%zu unseen=%zu "
                         "scaffold_gaps closed=%zu renewed=%zu given_up=%zu seconds asked=%.1f written=%.1f%s%s%s%s%s%s\n",
                 step.name, mode, b.contigs, b.pieces, b.joins, b.links, b.through, b.stopped, b.leftOut, b.records, b.letters, b.open, b.lone, b.doubted, b.unseen, b.gapsClosed, b.gapsRenewed, b.gapsGivenUp, asked,
                 b.seconds, (b.grown ? " grown_ends=" + std::to_string(b.grown) + " grown_letters=" + std::to_string(b.grownLetters) : string()).c_str(), b.twoTexts ? (" two_texts=" + std::to_string(b.twoTexts)).c_str() : "", b.idle.empty() ? "" : " idle=", b.idle.c_str(), b.quiet.empty() ? "" : " quiet=", b.quiet.c_str());
    if (mode != 1) {                                          // nothing of it has happened
        Books none;
        none.mode = mode;
        none.idle = b.idle;
        none.contigs = b.contigs;
        none.pieces = b.pieces;
        return none;
    }
    return b;
}

void follow(Books& b, const Books& later) {
    if (later.moved.empty() || !b.wrote()) return;
    vector<Letter> blanks;
    for (const Letter& t : b.blanks) {
        const oneplace::Applied::Moved& m = later.moved[t.piece];
        const long at = static_cast<long>(t.at);
        if (m.piece != SIZE_MAX && at >= m.from && at < m.to) blanks.push_back({m.piece, static_cast<size_t>(m.sign * at + m.shift), t.count});
    }
    b.blanks.swap(blanks);
    vector<Entry> left;
    for (Entry e : b.entries) {
        if (!e.open.empty()) { left.push_back(std::move(e)); continue; }
        const oneplace::Applied::Moved& m = later.moved[e.piece];
        if (!e.join.exact) { if (m.piece != SIZE_MAX) e.piece = m.piece; left.push_back(std::move(e)); continue; }
        // As its row of the edit table (oneplace::follow); that of an end that grew holds the outermost letter, too.
        const long more = e.join.grows ? 1 : 0, start = static_cast<long>(e.at) - (more && e.at == 1), end = start + static_cast<long>(e.length) + more;
        const long from = std::max(start, m.from), to = std::min(end, m.to);
        if (m.piece == SIZE_MAX || (start < end ? from >= to : start < m.from || start > m.to)) {
            if (e.join.grows) { --b.grown; b.grownLetters -= e.length + 1; } else --b.joins;
            e.open = "a later step gave these letters up";
            left.push_back(std::move(e));
            continue;
        }
        if (e.join.grows) b.grownLetters -= static_cast<size_t>((end - start) - (to - from));
        e.piece = m.piece;
        e.at = static_cast<size_t>(m.sign > 0 ? from + m.shift : m.shift - to + 1);
        e.length = static_cast<size_t>(std::max(0L, to - from));
        left.push_back(std::move(e));
    }
    b.entries.swap(left);
}

string json(const Books& b) {
    if (b.mode != 1) return "";                               // what 2 found stands in the log alone
    p2::JsonObj o;
    o.u("mode", static_cast<unsigned long long>(b.mode));
    if (!b.idle.empty()) o.str("idle", b.idle);
    if (!b.quiet.empty()) o.str("quiet", b.quiet);
    o.u("contigs_before", b.contigs).u("short_pieces", b.pieces).u("joins", b.joins).u("links", b.links).u("through_short_pieces", b.through).u("left_out", b.leftOut).u("joined_contigs", b.records);
    o.u("letters", b.letters).u("open_letters", b.open).u("letters_of_one_molecule", b.lone).u("scaffold_gaps_closed", b.gapsClosed).u("scaffold_gaps_renewed", b.gapsRenewed);
    o.u("scaffold_gaps_given_up", b.gapsGivenUp);
    if (b.lessSure()) o.u("joins_less_sure_than_100_to_1", b.lessSure());
    if (b.twoTexts) o.u("two_texts", b.twoTexts);
    if (b.grown) o.u("grown_ends", b.grown).u("grown_letters", b.grownLetters);
    return o.done();
}

string html(const Books& b) {
    if (b.mode != 1) return "";
    if (!b.idle.empty()) return "the open contig ends were not looked at again (" + b.idle + ").";
    const auto n = [](size_t v) { return util::commify(static_cast<long long>(v)); };
    if (!b.quiet.empty()) return "a second look at the contig ends that were still open joined nothing: " + b.quiet + ". What was seen at each end stands in assembly.log.";
    return "a second look at the contig ends that were still open made " + n(b.joins) + " joins in contigs.fasta (" + n(b.letters) + " bases, " + n(b.open) +
           " of them written N because the reads do not prove them, " + n(b.lone) + " borne out by a single molecule and listed in base_certainty.tsv). " +
           (b.lessSure() ? n(b.lessSure()) + " of these joins are less sure than 100 to 1, most often in the number of bases between the two contigs: p2_edits.tsv gives the place, the probability and the price of each join. " : "") + n(b.links) + " pairs of neighbours have an estimated distance and stand in " +
           "scaffolds.fasta alone, with N between them; " + n(b.gapsRenewed) + " of these were known before and have a new distance.";
}

void toLedger(const Books& b, const vector<EmitPiece>& pieces, int k, const std::function<string(const string&, size_t, size_t)>& place, const char* kind) {
    if (!ledger::enabled()) return;
    for (const Entry& e : b.entries) {
        const Join& j = e.join;
        if (j.grows) {
            if (j.exact) ledger::join(k, kind, -1, j.a & 1, -1, ledger::kNA, ledger::kNA, ledger::kNA, -1, ledger::kNA, -1,
                                      "in=" + place(pieces[e.piece].name, e.at, e.at + e.length) + ";before=" + name(j.a) + ";letters=" + std::to_string(j.text.size() + 1), "accept", oneLine(j.reason));
            continue;
        }
        string where = "before=" + (j.a < 0 ? string("-") : name(j.a)) + ">" + (j.b < 0 ? string("-") : name(j.b)) + ";gap=" + std::to_string(j.gap);
        if (e.open.empty() && j.exact) where = "in=" + place(pieces[e.piece].name, e.at, e.at + e.length) + ";" + where;
        ledger::join(k, kind, -1, j.a < 0 ? -1 : j.a & 1, -1, j.b < 0 ? -1 : j.b & 1, ledger::kNA, ledger::kNA, -1, ledger::kNA, -1, where,
                     !e.open.empty() ? "refuse" : j.exact ? "accept" : "link", oneLine(e.open.empty() ? j.reason : e.open));
    }
}

}  // namespace secondlayer
}  // namespace ts
