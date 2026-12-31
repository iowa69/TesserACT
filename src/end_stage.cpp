// See end_stage.h.
#include "end_stage.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <stdexcept>
#include <string>

#include "copy_bases.h"
#include "crossed_joins.h"
#include "end_solver.h"
#include "envflags.h"
#include "evidence_stage.h"
#include "mosaic_open.h"
#include "reads_place.h"
#include "steady_sort.h"
#include "texts_away.h"
#include "util.h"
#include "whole_way.h"
#include "program.h"

namespace ts {
namespace endstage {

using endstate::Answer;
using endstate::Decision;
using oneplace::Join;
using std::string;
using std::vector;

int mode() { return static_cast<int>(env::integer("TESSERACT_END_SOLVER", 0)); }

namespace {

constexpr int kNear = 150;              // two estimates of one distance may differ by so much
constexpr double kOther = 0.02;         // share of other letters in a contig that still is the same sequence (copies of a repeat)

// Contigs by their number before joining, in the order of the scaffolds, read along the join as in the lines of one_place.
string name(int o) { return std::to_string((o >> 1) + 1) + ((o & 1) ? "-" : "+"); }
string read(const string& s, int o) { return (o & 1) ? endstate::rc(s) : s; }

void log(const Asked& q, int mode) {
    size_t joins = 0, links = 0, open = 0;
    for (const Decision& d : q.answer.d) {
        if (d.kind == Decision::Open) { ++open; continue; }
        ++(d.kind == Decision::Join ? joins : links);
        std::fprintf(stderr, "[end-solver] %s x=%s y=%s lengths=%d,%d ", d.kind == Decision::Join ? "join" : "link", name(d.a ^ 1).c_str(), name(d.b).c_str(),
                     static_cast<int>(q.contigs.texts[d.a >> 1].size()), static_cast<int>(q.contigs.texts[d.b >> 1].size()));
        if (d.kind == Decision::Join)
            std::fprintf(stderr, "gap=%d cut=%d,%d text=%s ", endstate::between(d), d.trimA, d.trimB, d.text.empty() ? "-" : d.text.c_str());
        else std::fprintf(stderr, "distance=%.0f spread=%.0f ", d.length, d.spread);
        std::fprintf(stderr, "p=%.6f why=%s\n", d.p, d.why.c_str());
    }
    std::fprintf(stderr, "[end-solver] mode=%d contigs=%zu joins=%zu links=%zu open=%zu seconds=%.1f%s%s\n", mode, q.contigs.texts.size(), joins, links,
                 open, q.seconds, q.idle.empty() ? "" : " idle=", q.idle.c_str());
}

// One statement of the solver, walked over in one of its two directions.
struct Hop { int to = -1, gap = 0, slack = 0; size_t id = 0; };

struct Walk {
    enum Kind { Silent, Same, Beyond, Against } kind = Silent;
    vector<size_t> ids;
    struct Stop { int contig; long from; int slack; };        // the contigs passed: oriented, their first base behind the end
    vector<Stop> passed;
    long at = 0;                                              // where the last contig ends
    int slack = 0;
};

// From the end of x along the solver's chain: does it reach y, `gap` bases behind?
Walk follow(const vector<Hop>& hops, const vector<string>& letters, int x, int y, long gap, int slack, int overlap) {
    Walk w;
    for (int o = x; hops[o].to >= 0;) {
        const Hop& h = hops[o];
        const long from = w.at + h.gap;
        w.ids.push_back(h.id);
        w.slack += h.slack;
        if (h.to == y) { w.kind = std::labs(from - gap) <= slack + w.slack ? Walk::Same : Walk::Against; return w; }
        w.at = from + static_cast<long>(letters[h.to >> 1].size());
        w.passed.push_back({h.to, from, w.slack});
        if ((h.to >> 1) == (y >> 1) || w.at - gap > overlap + slack + w.slack || w.ids.size() > letters.size()) { w.kind = Walk::Against; return w; }
        o = h.to;
        w.kind = Walk::Beyond;
    }
    return w;
}

// The text of a made join with both contigs, read along it; base 0 is the first one behind the end of x.
class Text {
public:
    Text(const Join& j, const vector<string>& letters) : j_(j), x_(read(letters[j.x >> 1], j.x)), y_(read(letters[j.y >> 1], j.y)) {}
    long inJoin(long p) const { return p < -j_.fromX() || p >= j_.gap + j_.fromY() ? -1 : j_.cut + p + j_.fromX(); }      // its place in Join::plain
    char at(long p) const {
        if (p < -j_.fromX()) { const long i = static_cast<long>(x_.size()) + p; return i < 0 ? 'N' : x_[i]; }
        if (const long i = inJoin(p); i >= 0) return j_.plain[static_cast<size_t>(i)];
        const size_t i = static_cast<size_t>(p - j_.gap);
        return i < y_.size() ? y_[i] : 'N';
    }
    bool holds(const string& s, long from) const {
        size_t other = 0;
        const size_t most = std::max<size_t>(1, static_cast<size_t>(kOther * static_cast<double>(s.size())));
        for (size_t i = 0; i < s.size() && other <= most; ++i) { const char c = at(from + static_cast<long>(i)); other += c != 'N' && c != s[i]; }
        return other <= most;
    }

private:
    const Join& j_;
    string x_, y_;
};

bool said(const Join& j) { return j.made() || j.link; }
bool claimed(const Join& j) { return !j.bare && (j.x >> 1) != (j.y >> 1) && (said(j) || j.odds >= oneplace::kLossRatio); }
void drop(Join& j, const string& why) { j.open = why; j.link = false; }
bool plainOverlap(const Join& j) { return j.gap < 0 && j.fromX() == -j.gap && j.fromY() == -j.gap; }

}  // namespace

// TESSERACT_ENDS_LETTERS: who reads the letters that one molecule alone shows and none contradicts, however often such a letter is wrong
// (certainty::kForEnds). 0: nobody, 1: the solver and the stage behind it, 2: that stage alone, whose model pays for them.
namespace {
int endsLetters() { return kMeta && certainty::smallLetters() ? static_cast<int>(env::integer("TESSERACT_ENDS_LETTERS", 0)) : 0; }
}  // namespace

Asked ask(const oneplace::Records& r, const vector<certainty::Library>& libraries, int threads) {
    util::Timer time;
    Asked q;
    const int letters = endsLetters();
    q.contigs = oneplace::written(r, letters == 1 ? certainty::kForEnds : certainty::kForSteps);
    if (!oneplace::readPairs(libraries)) q.idle = "no read pairs";
    else if (!r.graph) q.idle = "no graph";
    else {
        certainty::SitesAway away;
        TextsAway mine;                                       // the letters of the records: `q.contigs` has those that are read
        try {
            const auto open = [&] { return oneplace::readPairs(libraries); };
            const int evidence = evidencestage::mode();
            const oneplace::Graph graph = oneplace::fromUnitigs(*r.graph);
            // --meta: a part that finds no room is left out, and what the others have said stays. The list of the letters in doubt stays away until the
            // state is gone, so the texts that need it are written before.
            const bool lean = memplan::lean();
            const auto room = [&](double bytes, const char* step) {
                util::giveBackMemory();
                readsplace::again(libraries, bytes, 0, step);
                std::fprintf(stderr, "[memory] %s: %.0f MB, in use %.0f MB, free %.0f MB\n", step, bytes / 1048576, static_cast<double>(util::currentMemoryBytes()) / 1048576,
                             static_cast<double>(util::freeMemoryBytes()) / 1048576);
                if (readsplace::possible(bytes)) return true;
                util::leftOut(step, "not enough memory");
                return false;
            };
            vector<string> shown;
            if (lean && evidence && letters == 2) shown = oneplace::written(r, certainty::kForEnds).texts;
            away.lay(r.uncertain);                            // the solver needs the room
            mine.lay(textsOf(r));
            readsplace::again(libraries, memplan::Work::Ends, "the contig ends");
            if (lean && !readsplace::possible(readsplace::needed(libraries, memplan::Work::Ends))) throw std::bad_alloc();
            endstate::State s = endstate::makeState(q.contigs.texts, q.contigs.finished, graph, open, threads);
            // TESSERACT_EVIDENCE: a sample without a contig long enough to teach the library learns it from the longest contigs it has
            if (evidence && evidencestage::blind(s)) {
                endstate::Learning way;
                way.shortContigs = true;
                s = endstate::makeState(q.contigs.texts, q.contigs.finished, graph, open, threads, way);
                std::fprintf(stderr, "[evidence] no contig long enough to teach the library: learned from the longest contigs, reach=%d\n", s.lib.reach);
            }
            q.reach = s.lib.reach;
            endsolver::Params params;
            if constexpr (kMeta) if (env::on("TESSERACT_END_RELATIVES", false)) params.relatives = evidencestage::price();
            if (lean) {
                params.room = room;
                std::fprintf(stderr, "[memory] the contig ends: %d ends, %zu molecules, in use %.0f MB, free %.0f MB\n", s.ends(), s.fragments.size(),
                             static_cast<double>(util::currentMemoryBytes()) / 1048576, static_cast<double>(util::freeMemoryBytes()) / 1048576);
            }
            q.answer = endsolver::solve(s, threads, params);
            // TESSERACT_EVIDENCE: the ends that are still open, asked once more with all that stands at them (evidence_stage.h)
            const char* const last = "evidence at the open contig ends";
            if (!lean && !away.back()) throw std::bad_alloc();
            if (evidence && (!lean || room(evidencestage::needs(s), last))) {
                if (!lean && letters == 2) shown = oneplace::written(r, certainty::kForEnds).texts;
                try {
                    evidencestage::ask(s, q.answer, evidence, {}, threads, letters == 2 ? &shown : nullptr);
                } catch (const std::bad_alloc&) {
                    if (!lean) throw;
                    util::leftOut(last, "not enough memory");
                }
            }
            // TESSERACT_WHOLE_WAY: is the whole way through a shared piece walked that a join closes (whole_way.h)?
            if constexpr (kMeta) if (const int whole = lean ? static_cast<int>(env::integer("TESSERACT_WHOLE_WAY", 0)) : 0; whole != 0) {
                wholeway::Setting how;
                how.act = whole == 2;
                how.trace = env::on("TESSERACT_JOIN_TRACE", false);
                how.price = evidencestage::price() / (evidencestage::price() + 1);
                const double odds = static_cast<double>(env::integer("TESSERACT_WHOLE_WAY_ODDS", 0));
                how.bar = odds > 0 ? odds / (odds + 1) : how.price;
                how.threads = threads;
                how.room = room;
                try {
                    wholeway::logStats(wholeway::check(s, q.answer, [&](const wholeway::Take& take) {
                        certainty::eachPair(libraries, threads, 0, [&](size_t, const certainty::Read& a, const certainty::Read& b, int worker) { take(a.seq, b.seq, worker); });
                    }, how), how.act);
                } catch (const std::bad_alloc&) {
                    util::leftOut("the whole ways through shared pieces", "not enough memory");
                }
            }
            // TESSERACT_CROSSED_JOINS: a text whose length the reads across contradict is not written as it is (crossed_joins.h)
            if (crossed::on()) crossed::decide(s, q.answer, evidencestage::price(), open, threads);
        } catch (const std::bad_alloc&) {
            q.answer = Answer();
            q.idle = "not enough memory";
        } catch (const std::runtime_error& e) {
            q.answer = Answer();
            q.idle = e.what();
        }
        mine.back();
        away.backOrEnd();                                     // where something was thrown: what the solver had is gone now
        if (!q.idle.empty()) util::leftOut("end-solver", q.idle);
    }
    q.seconds = time.elapsed();
    return q;
}

vector<Join> asJoins(const Answer& a, const vector<string>& letters, const vector<string>& masked) {
    vector<Join> out;
    for (const Decision& d : a.d) {
        if (d.kind == Decision::Open) continue;
        Join j;
        j.x = d.a ^ 1;                                        // left through its last base
        j.y = d.b;
        j.road = oneplace::Road::Ends;
        j.p = d.p;
        j.way = d.way;
        j.letter = d.letter;
        j.openAt = d.open;
        // --meta (TESSERACT_BEST_LETTER) does not ask for the lengths of the joins, but its open letters come from the same reads: laid by their mates at one of the two ends, with
        // whatever they are there. On the first full sample 38 such letters stood in six contigs: 31 in a text that no segment has, 30 of these in no read either.
        j.offReads = d.offReads && (crossed::on() || certainty::bestLetter());
        if (d.kind == Decision::Link) {
            j.gap = j.distance = static_cast<int>(std::lround(d.length));
            j.link = true;
            j.open = "no text";
            j.expected = d.spread;
            out.push_back(std::move(j));
            continue;
        }
        const string x = read(letters[j.x >> 1], j.x), y = read(letters[j.y >> 1], j.y);
        const string xn = read(masked[j.x >> 1], j.x), yn = read(masked[j.y >> 1], j.y);
        j.gap = endstate::between(d);
        const size_t both = d.text.empty() && (d.trimA == 0) != (d.trimB == 0) ? static_cast<size_t>(d.trimA + d.trimB) : 0;
        if (both > 0 && both <= x.size() && both <= y.size()) {
            // One copy of an overlap is cut away. Its bases are those of the contig that keeps them, or of the other one where they are in
            // doubt; the judgement of the joined text sees all of them.
            j.lostX = j.lostY = static_cast<int>(both);
            for (size_t i = 0; i < both; ++i) {
                const size_t u = x.size() - both + i;
                const bool first = d.trimA == 0, sureX = xn[u] != 'N', sureY = yn[i] != 'N';
                j.plain += (first ? sureX || !sureY : !sureY && sureX) ? x[u] : y[i];
                j.junction += sureX || sureY ? j.plain.back() : 'N';
            }
        } else {
            j.lostX = d.trimA;
            j.lostY = d.trimB;
            j.junction = d.text;
            j.plain = d.guess.empty() ? d.text : d.guess;
        }
        for (size_t i = 0; i < j.plain.size(); ++i) if (j.plain[i] == 'N') { j.plain[i] = 'A'; j.junction[i] = 'N'; j.unknown.push_back(i); }   // records hold no N
        out.push_back(std::move(j));
    }
    return out;
}

Settled settle(vector<Join>& ends, vector<Join>& place, const vector<string>& letters, int overlap, int reach) {
    Settled out;
    vector<Hop> hops;
    auto index = [&] {
        hops.assign(2 * letters.size(), Hop());
        for (size_t i = 0; i < ends.size(); ++i) {
            const Join& j = ends[i];
            if (!said(j)) continue;
            const int slack = j.link ? std::max(kNear, static_cast<int>(3 * j.expected)) : 0;
            hops[j.x] = {j.y, j.gap, slack, i};
            hops[j.y ^ 1] = {j.x ^ 1, j.gap, slack, i};
        }
    };
    const string against = "contradicts one_place", contrary = "contradicts the solver for ends";
    // Read off one claim. The first round finds the contradictions, until none is left; the last one writes the plan.
    auto look = [&](Join& c, bool act) {
        // Both name the same two ends and the solver has no more than a link: its partner is sure, its distance is not (of 18 links on finished
        // genomes none had the wrong partner, four were off by three spreads and more). It does not speak against a text made from reads.
        if (c.made() && hops[c.x].to == c.y && ends[hops[c.x].id].link) {
            if (act) { drop(ends[hops[c.x].id], "one_place has the text"); ++out.same; }
            return true;
        }
        const int slack = c.made() ? 0 : c.link ? kNear : std::max(reach, kNear);
        const long gap = c.made() || !c.link ? c.gap : c.distance;
        const Walk there = follow(hops, letters, c.x, c.y, gap, slack, overlap), back = follow(hops, letters, c.y ^ 1, c.x ^ 1, gap, slack, overlap);
        if (there.kind == Walk::Silent && back.kind == Walk::Silent) return true;
        bool contradicts = there.kind == Walk::Against || back.kind == Walk::Against;
        const bool same = there.kind == Walk::Same;
        if (!contradicts && !same) contradicts = there.at + back.at - gap > overlap + slack + there.slack + back.slack;
        vector<size_t> ids = there.ids;
        if (!same) ids.insert(ids.end(), back.ids.begin(), back.ids.end());
        bool all = true;                                      // joins only, no link
        for (const size_t i : ids) all &= ends[i].made();
        if (!contradicts && c.made() && !(same && all)) {     // its text has to show every contig that the chain puts there
            const Text text(c, letters);
            auto shown = [&](int o, long from, int near) {
                const string s = read(letters[o >> 1], o);
                for (int d = 0; d <= near; ++d) if (text.holds(s, from + d) || (d && text.holds(s, from - d))) return true;
                return false;
            };
            for (const Walk::Stop& s : there.passed) contradicts |= !shown(s.contig, s.from, s.slack);
            if (!same) for (const Walk::Stop& s : back.passed)
                contradicts |= !shown(s.contig ^ 1, gap - s.from - static_cast<long>(letters[s.contig >> 1].size()), s.slack);
        }
        if (contradicts) {
            if (c.open.compare(0, contrary.size(), contrary) != 0) drop(c, contrary);
            for (const size_t i : ids) drop(ends[i], against + ": " + name(c.x) + " " + name(c.y));
            ++out.against;
            return false;
        }
        if (!act) return true;
        if (same && all) { drop(c, "said by the solver for ends"); ++out.same; return true; }
        if (same) {
            if (c.made()) for (const size_t i : ids) drop(ends[i], "one_place has the text");
            else drop(c, "said by the solver for ends");
            ++out.same;
            return true;
        }
        if (!said(c)) return true;                            // only its neighbour is proven: nothing to write
        if (c.made() && !all) { for (const size_t i : ids) drop(ends[i], "one_place has the text"); ++out.beyond; return true; }
        ++out.beyond;
        const int x = there.passed.empty() ? c.x : there.passed.back().contig, y = back.passed.empty() ? c.y : back.passed.back().contig ^ 1;
        const long from = there.at, to = gap - back.at;
        if (c.link) { c.x = x; c.y = y; c.distance = c.gap = static_cast<int>(to - from); return true; }
        const Text text(c, letters);
        string t, shown;                                      // what the join leaves open stays open
        vector<size_t> unknown;
        for (long p = std::min(from, to); p < std::max(from, to); ++p) {
            const long i = text.inJoin(p);
            t += text.at(p);
            shown += i < 0 ? t.back() : c.junction[static_cast<size_t>(i)];
            if (shown.back() == 'N' && to < from) {           // the two contigs overlap here, and they have the letter
                const string s = read(letters[x >> 1], x);
                if (const long at = static_cast<long>(s.size()) - (from - p); at >= 0 && s[static_cast<size_t>(at)] != 'N') { t.back() = shown.back() = s[static_cast<size_t>(at)]; continue; }
            }
            if (t.back() == 'N' || (i >= 0 && std::find(c.unknown.begin(), c.unknown.end(), static_cast<size_t>(i)) != c.unknown.end())) {
                if (t.back() == 'N') t.back() = 'A';          // records hold no N
                shown.back() = 'N';
                unknown.push_back(t.size() - 1);
            }
        }
        c.x = x;
        c.y = y;
        c.gap = static_cast<int>(to - from);
        c.lostX = c.lostY = -1;
        c.cut = 0;
        c.junction = shown;
        c.plain = t;
        c.unknown = unknown;
        return true;
    };
    vector<char> claim(place.size(), 0);
    for (size_t i = 0; i < place.size(); ++i) claim[i] = claimed(place[i]);
    for (bool again = true; again;) {
        again = false;
        index();
        for (size_t i = 0; i < place.size(); ++i) if (claim[i] && !look(place[i], false)) { claim[i] = 0; again = true; }
    }
    index();
    for (size_t i = 0; i < place.size(); ++i) if (claim[i]) look(place[i], true);

    // Claims that were moved to the end of a chain: an end still takes one of them, a join before a link.
    for (const bool joins : {true, false}) {
        vector<vector<Join*>> takers(2 * letters.size());
        for (vector<Join>* v : {&ends, &place})
            for (Join& j : *v) if (said(j) && (joins ? j.made() : true)) { takers[j.x].push_back(&j); takers[j.y ^ 1].push_back(&j); }
        for (const vector<Join*>& t : takers)
            if (t.size() > 1) for (Join* j : t) if (j->road != oneplace::Road::Ends && (joins || !j->made())) drop(*j, "another join has its end");
    }

    // A short contig between two joins: both may take the overlap they share with it, but nothing else may be cut twice.
    vector<Join*> at(2 * letters.size(), nullptr);            // the join behind each oriented contig
    for (vector<Join>* v : {&ends, &place}) for (Join& j : *v) if (j.made()) { at[j.x] = &j; at[j.y ^ 1] = &j; }
    for (size_t c = 0; c < letters.size(); ++c) {
        Join *a = at[2 * c + 1], *b = at[2 * c];
        if (!a || !b || a == b || !a->made() || !b->made()) continue;
        const long front = a->y == static_cast<int>(2 * c) ? a->fromY() : a->fromX(), behind = b->x == static_cast<int>(2 * c) ? b->fromX() : b->fromY();
        const long length = static_cast<long>(letters[c].size());
        if (front + behind <= length || (plainOverlap(*a) && plainOverlap(*b) && front <= length && behind <= length)) continue;
        const auto rank = [](const Join& j) { return std::make_pair(j.road == oneplace::Road::Ends, j.p); };
        drop(rank(*a) < rank(*b) ? *a : *b, "the contig is too short for both of its joins");
        ++out.narrow;
    }
    return out;
}

oneplace::Applied run(oneplace::Records& r, const vector<certainty::Library>& libraries, int threads, int mode, int onePlace) {
    Asked q = ask(r, libraries, threads);
    log(q, mode);
    if (mode != 1 || q.answer.d.empty()) return onePlace ? oneplace::run(r, libraries, threads, onePlace) : oneplace::Applied();

    util::Timer time;
    vector<string> letters;
    for (const EmitPiece& p : *r.pieces) if (!p.drop) letters.push_back(p.seq);
    vector<Join> ends = asJoins(q.answer, letters, q.contigs.texts);
    oneplace::Answer other;
    if (onePlace == 1) {
        const TextsAway away(textsOf(letters));
        other = oneplace::ask(r, q.contigs, libraries, threads);
    }
    const double asked = time.elapsed();
    const Settled s = settle(ends, other.joins, letters, std::max(0, r.graph->k() - 1), q.reach);
    for (const Join& j : ends)
        if (!said(j)) std::fprintf(stderr, "[end-solver] left out x=%s y=%s gap=%d p=%.6f why=%s\n", name(j.x).c_str(), name(j.y).c_str(), j.gap, j.p, j.open.c_str());

    const vector<int> lengths = oneplace::lengthsOf(q.contigs);
    if (memplan::lean()) {                                    // the judgements below need the room
        q.contigs = oneplace::Written();
        vector<string>().swap(letters);
    }

    vector<Join> all = ends;
    all.insert(all.end(), other.joins.begin(), other.joins.end());
    size_t letter = 0;
    // The letters of repeat copies, asked for once more in the contigs that hold a join.
    const auto own = [&](oneplace::Applied& done) {
        if (copybases::mode() != 1) return;
        vector<string> texts = *r.scaffolds;
        vector<copybases::Change> changes, mine;
        certainty::SitesAway away(r.uncertain);
        TextsAway theirs(textsOf(r));
        const copybases::Stats cs = copybases::run(texts, libraries, threads, true, changes);
        theirs.back();
        if (!away.back()) {
            vector<string>().swap(texts);
            vector<copybases::Change>().swap(changes);
            away.backOrEnd();
            return util::leftOut("letters of copies in joined contigs", "not enough memory");
        }
        vector<char> joined(r.pieces->size(), 0);
        for (const oneplace::Applied::Spot& t : done.spots) joined[t.piece] = 1;
        for (const copybases::Change& c : changes)
            for (size_t i = 0; i < r.pieces->size(); ++i) {
                EmitPiece& p = (*r.pieces)[i];
                if (!joined[i] || p.scaffold != c.record || c.position < p.objBegin + p.cutFrontSeq.size() || c.position >= p.objEnd - p.cutBackSeq.size()) continue;
                const size_t at = c.position - p.objBegin - p.cutFrontSeq.size();
                p.seq[at] = (*r.scaffolds)[c.record][c.position] = c.to;
                if (r.judged && c.record < r.judged->size() && c.position < (*r.judged)[c.record].size()) (*r.judged)[c.record][c.position] = c.to;
                if (r.uncertain) for (certainty::Site& y : *r.uncertain) if (y.record == c.record && y.position == c.position) y.written = c.to;
                done.changed.push_back({i, at});
                mine.push_back(c);
                break;
            }
        letter = mine.size();
        copybases::log(cs, mine, true);
    };
    oneplace::Review checked;
    oneplace::Applied done = oneplace::carry(all, r, libraries, threads, std::max(q.reach, other.rates.reach), checked, own);
    for (size_t i = 0; i < other.joins.size(); ++i) other.joins[i] = all[ends.size() + i];
    // The joins whose text stands and whose way does not (whole_way.h): the contig is opened again, and every letter stays with the arm that it belongs to.
    if constexpr (kMeta) {
        size_t least = SIZE_MAX, opened = 0;                  // no part is shorter than the shortest contig
        for (const int l : lengths) least = std::min(least, static_cast<size_t>(l));
        struct Row { size_t piece, at; double way; };
        vector<mosaic::Opening> cuts;
        vector<Row> rows;
        for (const oneplace::Applied::Spot& t : done.spots) {
            const Join& j = all[t.join];
            if (j.openAt.empty()) continue;
            ++opened;
            vector<size_t> at;
            for (const int o : j.openAt) {
                const size_t in = std::min(static_cast<size_t>(std::max(0, o)), t.length), place = t.turned ? t.at + t.length - in : t.at + in;
                if (place > 0 && place < (*r.pieces)[t.piece].seq.size()) at.push_back(place);
            }
            if (at.empty()) continue;
            ::steady::sort(at.begin(), at.end());
            mosaic::Opening c{t.piece, at[0]};
            for (size_t i = 1; i < at.size(); ++i) {
                if (at[i] == at[i - 1]) continue;
                if (at[i] - c.at < least) { c.behind = at[i] - c.at; continue; }      // too short for a contig: it belongs to neither
                cuts.push_back(c);
                rows.push_back({c.piece, c.at, j.way});
                c = {t.piece, at[i]};
            }
            cuts.push_back(c);
            rows.push_back({c.piece, c.at, j.way});
        }
        if (!cuts.empty()) {
            const mosaic::Parted parted = mosaic::part(cuts, {}, r);
            oneplace::follow(done, parted.moved);
            size_t told = 0;
            for (const Row& w : rows) for (const bool left : {true, false}) {              // one row at the end of each part
                const oneplace::Applied::Moved* side = nullptr;
                const long at = static_cast<long>(w.at);
                for (const oneplace::Applied::Moved& m : parted.moved[w.piece])
                    if (m.piece != SIZE_MAX && (left ? m.to <= at && (!side || m.to > side->to) : m.from >= at && (!side || m.from < side->from))) side = &m;
                if (!side) continue;
                char text[96];
                const long stands = (left ? side->to : side->from) + side->shift;
                std::snprintf(text, sizeof text, "OP\topen:ends:way=%.4f\t%ld\t%ld\t0", w.way, stands, stands);
                done.editRows.push_back(text);
                done.editPieces.push_back(side->piece);
                ++told;
            }
            done.spots.clear();
            done.changed.clear();
            std::fprintf(stderr, "[whole-way] written and opened again: joins=%zu places=%zu rows=%zu\n", opened, cuts.size(), told);
        }
    }
    size_t written = 0, links = 0, refused = 0;
    for (size_t i = 0; i < ends.size(); ++i) {
        written += all[i].made();
        links += all[i].link;
        if (!ends[i].made() || all[i].made()) continue;
        ++refused;
        std::fprintf(stderr, "[end-solver] refused x=%s y=%s gap=%d p=%.6f why=%s\n", name(all[i].x).c_str(), name(all[i].y).c_str(), all[i].gap, all[i].p, all[i].open.c_str());
    }
    std::fprintf(stderr, "[end-solver] written joins=%zu links=%zu refused=%zu; one_place says the same=%zu goes on behind=%zu contradicts=%zu; too short for two joins=%zu; "
                         "letters of other copies=%zu; seconds asked=%.1f written=%.1f\n",
                 written, links, refused, s.same, s.beyond, s.against, s.narrow, letter, asked, time.elapsed() - asked);
    if (onePlace == 1) oneplace::log(other, lengths, done, 1, time.elapsed());
    else if (onePlace) oneplace::run(r, libraries, threads, onePlace);
    return done;
}

}  // namespace endstage
}  // namespace ts
