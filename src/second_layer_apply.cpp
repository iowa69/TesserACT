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
#include "second_layer.h"
#include "util.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {

using std::string;
using std::vector;

namespace {

constexpr char kPlaceholder = 'A';       // stands in the records where the file shows N (as in end_stage.cpp)

string name(int end) { return std::to_string((end >> 1) + 1) + ((end & 1) ? "R" : "L"); }     // as contigs.fasta would have numbered it
string read(const string& s, int oriented) { return (oriented & 1) ? endstate::rc(s) : s; }
bool plainOverlap(const Join& j) { return j.text.empty() && j.gap < 0 && (j.trimA == 0 || j.trimB == 0); }

// The record in the words of one_place, which writes it: y follows x, both read along the join. `letters`: the contigs without N, `shown`: with.
oneplace::Join spelled(const Join& j, const vector<string>& letters, const vector<string>& shown) {
    oneplace::Join o;
    o.x = j.a ^ 1;
    o.y = j.b;
    o.road = oneplace::Road::Ends;
    o.p = j.p;
    o.gap = j.gap;
    if (!j.exact) {
        o.gap = o.distance = j.written();
        o.link = o.first = true;
        o.open = "no text";
        return o;
    }
    if (!plainOverlap(j)) {
        o.lostX = j.trimA;
        o.lostY = j.trimB;
        o.junction = o.plain = j.text;
        std::replace(o.plain.begin(), o.plain.end(), 'N', kPlaceholder);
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
        o.junction += (sureX || sureY) && (x[u] == y[i] || sureX != sureY) ? o.plain.back() : 'N';
    }
    return o;
}

// The letters of a join that a single molecule bears out, by their place in what was written: the join itself, or its other strand.
std::map<size_t, double> loneLetters(const Join& j, const string& written) {
    std::map<size_t, double> r;
    if (j.lone.empty() || written.size() != j.text.size()) return r;
    const auto same = [&](const string& t) {
        for (size_t i = 0; i < t.size(); ++i) if (t[i] != 'N' && t[i] != written[i]) return false;
        return true;
    };
    const Join k = same(j.text) ? j : turned(j);
    if (same(k.text)) for (const Lone& q : k.lone) r[static_cast<size_t>(q.at)] = q.wrong;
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
    if (certainty::mode() == 1) {
        const certainty::Stats st = certainty::run(*r.scaffolds, libraries, threads, 1, fresh);
        if (!st.idle.empty()) std::fprintf(stderr, "[second-layer] letters not judged: %s\n", st.idle.c_str());
    }
    vector<Site> add;
    for (const oneplace::Applied::Spot& t : done.spots) {
        const EmitPiece& p = (*r.pieces)[t.piece];
        const size_t base = p.objBegin + p.cutFrontSeq.size();
        const std::map<size_t, double> lone = loneLetters(b.entries[t.join].join, p.seq.substr(t.at, t.length));
        for (size_t at = t.at; at < t.at + t.length; ++at) {
            Site key;
            key.record = p.scaffold;
            key.position = base + at;
            const auto own = std::lower_bound(sites.begin(), sites.end(), key, less);
            const auto now = std::lower_bound(fresh.begin(), fresh.end(), key, less);
            const bool open = own != sites.end() && !less(key, *own), told = now != fresh.end() && !less(key, *now);
            if (open) {                                       // N already; the table names the letter that the reads show there, if they show one
                if (!guessed[t.join]) own->written = 'N';
                if (told && now->action != Action::Unseen) { own->best = now->best; own->fragments = now->fragments; own->forBest = now->forBest; }
            } else {
                const auto one = lone.find(at - t.at);
                if ((!told || now->action == Action::Keep) && one != lone.end()) {      // it stays, and the table says on how little it stands
                    key.action = Action::Doubt;
                    key.written = p.seq[at];
                    key.wrong = one->second;
                    key.fragments = key.forWritten = 1;
                    add.push_back(key);
                    ++b.lone;
                    continue;
                }
                if (!told || now->action == Action::Mixed || now->action == Action::Keep) continue;
                add.push_back(*now);
                if (now->action == Action::Unseen) { ++b.unseen; continue; }
                add.back().action = Action::Mask;
                ++b.doubted;
            }
            b.blanks.push_back({t.piece, at});
        }
    }
    sites.insert(sites.end(), add.begin(), add.end());
    ::steady::sort(sites.begin(), sites.end(), less);
}

Decided voted(const oneplace::Written& now, const oneplace::Records& r, const vector<certainty::Library>& libraries, int threads) {
    const auto own = static_cast<size_t>(std::count_if(r.pieces->begin(), r.pieces->end(), [](const EmitPiece& p) { return !p.drop; }));     // the short pieces stand behind them
    return solve(now.texts, now.finished, oneplace::fromUnitigs(*r.graph), [&] { return oneplace::readPairs(libraries); }, threads, Care(), nullptr, false, own);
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
        if (!e.open.empty()) continue;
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
    for (const EmitPiece& p : *r.pieces) if (!p.drop) { letters.push_back(p.seq); lengths.push_back(p.seq.size()); }

    // ---- what can be written: every end once, joins before links; two records at one end speak against each other
    for (const vector<Join>* v : {&d.joins, &d.links})
        for (const Join& j : *v) {
            Entry e;
            e.join = j.a <= j.b ? j : turned(j);              // told from either side, in any order: the same records
            e.open = j.exact != (v == &d.joins) ? "neither a join nor a link" : misfit(j, lengths, now.finished);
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
    b.joins = done.joins;
    b.links = done.links;
    for (const Entry& e : b.entries) b.leftOut += !e.open.empty();
    b.records = done.records;
    b.gapsClosed = done.gapsClosed;
    b.gapsRenewed = done.renewed;
    b.gapsGivenUp = done.gapsCut + done.displaced;
    if (b.wrote()) {
        vector<char> guessed(b.entries.size(), 0);            // the letter under the N is one of a contig, not a placeholder
        for (size_t i = 0; i < b.entries.size(); ++i) guessed[i] = plainOverlap(b.entries[i].join);
        judgeLetters(done, guessed, r, libraries, threads, b);
        b.open = b.blanks.size();
        vector<vector<oneplace::Applied::Moved>> moved;
        for (const oneplace::Applied::Moved& m : done.moved) moved.push_back({m});
        oneplace::follow(before, moved);
        for (const Entry& e : b.entries) {
            if (!e.open.empty() || !e.join.exact) continue;
            char row[160];
            std::snprintf(row, sizeof(row), "SL\tjoin:gap=%d:p=%.4f\t%zu\t%zu\t%zu", e.join.gap, e.join.p, e.at, e.at + e.length, e.length);
            before.editRows.emplace_back(row);
            before.editPieces.push_back(e.piece);
        }
        before.joins += done.joins;
        before.links += done.links;
    }
    b.seconds = time.elapsed();
    return b;
}

Books run(oneplace::Records& r, const vector<string>& pieces, const vector<certainty::Library>& libraries, int threads, int mode, oneplace::Applied& before) {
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
        else d = throughPieces(voter()(all, r, libraries, threads), all.texts, now.texts.size(), ways);
        asked = time.elapsed();
        vector<Entry> refused;
        for (;;) {
            RecordsCopy other(r);
            oneplace::Applied rows = before;
            b = apply(d, now, other.rec, rows, libraries, threads);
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
    for (const string& l : d.log) std::fprintf(stderr, "[second-layer] %s\n", l.c_str());
    const char* verb = mode == 1 ? "" : "would_be_";
    for (const Entry& e : b.entries) {
        const Join& j = e.join;
        std::fprintf(stderr, "[second-layer] %s%s a=%s b=%s gap=%d", e.open.empty() ? verb : "", !e.open.empty() ? "left_out" : j.exact ? "joined" : "linked",
                     j.a < 0 ? "-" : name(j.a).c_str(), j.b < 0 ? "-" : name(j.b).c_str(), j.gap);
        if (j.exact) std::fprintf(stderr, " cut=%d,%d text=%s", j.trimA, j.trimB, j.text.empty() ? "-" : j.text.c_str());
        else std::fprintf(stderr, " spread=%.0f", j.spread);
        std::fprintf(stderr, " p=%.6f%s%s\n", j.p, e.open.empty() ? "" : " why=", e.open.c_str());
    }
    std::fprintf(stderr, "[second-layer] mode=%d contigs=%zu short_pieces=%zu joins=%zu links=%zu through_short_pieces=%zu stopped_in_one=%zu left_out=%zu joined_contigs=%zu letters=%zu open_letters=%zu of_one_molecule=%zu not_borne_out=%zu unseen=%zu "
                         "scaffold_gaps closed=%zu renewed=%zu given_up=%zu seconds asked=%.1f written=%.1f%s%s%s%s%s\n",
                 mode, b.contigs, b.pieces, b.joins, b.links, b.through, b.stopped, b.leftOut, b.records, b.letters, b.open, b.lone, b.doubted, b.unseen, b.gapsClosed, b.gapsRenewed, b.gapsGivenUp, asked,
                 b.seconds, b.twoTexts ? (" two_texts=" + std::to_string(b.twoTexts)).c_str() : "", b.idle.empty() ? "" : " idle=", b.idle.c_str(), b.quiet.empty() ? "" : " quiet=", b.quiet.c_str());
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

string json(const Books& b) {
    if (b.mode != 1) return "";                               // what 2 found stands in the log alone
    p2::JsonObj o;
    o.u("mode", static_cast<unsigned long long>(b.mode));
    if (!b.idle.empty()) o.str("idle", b.idle);
    if (!b.quiet.empty()) o.str("quiet", b.quiet);
    o.u("contigs_before", b.contigs).u("short_pieces", b.pieces).u("joins", b.joins).u("links", b.links).u("through_short_pieces", b.through).u("left_out", b.leftOut).u("joined_contigs", b.records);
    o.u("letters", b.letters).u("open_letters", b.open).u("letters_of_one_molecule", b.lone).u("scaffold_gaps_closed", b.gapsClosed).u("scaffold_gaps_renewed", b.gapsRenewed);
    o.u("scaffold_gaps_given_up", b.gapsGivenUp);
    if (b.twoTexts) o.u("two_texts", b.twoTexts);
    return o.done();
}

string html(const Books& b) {
    if (b.mode != 1) return "";
    if (!b.idle.empty()) return "the open contig ends were not looked at again (" + b.idle + ").";
    const auto n = [](size_t v) { return util::commify(static_cast<long long>(v)); };
    if (!b.quiet.empty()) return "a second look at the contig ends that were still open joined nothing: " + b.quiet + ". What was seen at each end stands in assembly.log.";
    return "a second look at the contig ends that were still open made " + n(b.joins) + " joins in contigs.fasta (" + n(b.letters) + " bases, " + n(b.open) +
           " of them written N because the reads do not prove them, " + n(b.lone) + " borne out by a single molecule and listed in base_certainty.tsv). " + n(b.links) + " pairs of neighbours have an estimated distance and stand in " +
           "scaffolds.fasta alone, with N between them; " + n(b.gapsRenewed) + " of these were known before and have a new distance.";
}

void toLedger(const Books& b, const vector<EmitPiece>& pieces, int k) {
    if (!ledger::enabled()) return;
    for (const Entry& e : b.entries) {
        const Join& j = e.join;
        string where = "before=" + (j.a < 0 ? string("-") : name(j.a)) + ">" + (j.b < 0 ? string("-") : name(j.b)) + ";gap=" + std::to_string(j.gap);
        if (e.open.empty() && j.exact) where = "in=" + pieces[e.piece].name + ":" + std::to_string(e.at) + "-" + std::to_string(e.at + e.length) + ";" + where;
        ledger::join(k, "second_layer", -1, j.a < 0 ? -1 : j.a & 1, -1, j.b < 0 ? -1 : j.b & 1, ledger::kNA, ledger::kNA, -1, ledger::kNA, -1, where,
                     !e.open.empty() ? "refuse" : j.exact ? "accept" : "link", oneLine(e.open.empty() ? j.reason : e.open));
    }
}

}  // namespace secondlayer
}  // namespace ts
