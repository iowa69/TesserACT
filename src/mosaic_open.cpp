// See mosaic_open.h.
#include "mosaic_open.h"

#include <algorithm>
#include <cstdio>
#include <map>
#include <new>
#include <set>
#include <stdexcept>
#include <tuple>

#include "envflags.h"
#include "p2_json.h"
#include "reads_place.h"
#include "records_copy.h"
#include "short_pieces.h"
#include "steady_sort.h"
#include "util.h"

namespace ts {
namespace mosaic {

using std::string;
using std::vector;
using oneplace::Applied;
using oneplace::Records;

namespace {

size_t startOf(const EmitPiece& p) { return p.objBegin + p.cutFrontSeq.size(); }     // of its letters in the scaffold

vector<size_t> livePieces(const Records& r) {                // contig number -> piece
    vector<size_t> live;
    for (size_t i = 0; i < r.pieces->size(); ++i) if (!(*r.pieces)[i].drop) live.push_back(i);
    return live;
}

string linearTag(const string& tag) { return p2::dropGroup(p2::dropCircular(tag)); }

struct Scaffold {
    size_t old = 0, from = 0, to = 0;                         // [from, to) of the scaffold `old`
    bool whole = true;
    vector<EmitPiece> pieces;
    vector<std::pair<size_t, Applied::Moved>> parts;          // of each: the old piece, and which of its letters
    string text, tag;
    size_t block = 0;
    int phase = 1;
};

}  // namespace

Parted part(vector<Opening> cuts, const vector<Change>& letters, Records& r, const vector<Kept>& kept) {
    Parted out;
    vector<EmitPiece>& P = *r.pieces;
    const size_t nScaffolds = r.scaffolds->size();
    vector<char> touched(nScaffolds, 0), parted(nScaffolds, 0);
    vector<vector<Opening>> cutsOf(P.size());
    vector<vector<size_t>> ofScaffold(nScaffolds);
    ::steady::sort(cuts.begin(), cuts.end(), [](const Opening& a, const Opening& b) { return std::tie(a.piece, a.at, a.before, a.behind) < std::tie(b.piece, b.at, b.before, b.behind); });
    for (const Opening& c : cuts) {
        if (c.piece >= P.size() || P[c.piece].drop || c.at == 0 || c.at >= P[c.piece].seq.size()) throw std::logic_error("no such place in a contig");
        vector<Opening>& of = cutsOf[c.piece];
        if (!of.empty() && of.back().at == c.at) of.pop_back();
        of.push_back(c);
        touched[P[c.piece].scaffold] = parted[P[c.piece].scaffold] = 1;
    }
    for (const Change& c : letters) {
        if (c.piece >= P.size() || P[c.piece].drop || c.at >= P[c.piece].seq.size()) throw std::logic_error("no such letter in a contig");
        touched[P[c.piece].scaffold] = 1;
    }
    std::map<size_t, const vector<std::pair<size_t, size_t>>*> only;          // piece -> what stays of it
    for (const Kept& x : kept) {
        size_t end = 0;
        bool good = x.piece < P.size() && !P[x.piece].drop && cutsOf[x.piece].empty() && only.emplace(x.piece, &x.parts).second;
        for (const auto& t : x.parts) { good = good && t.first >= end && t.first < t.second; end = t.second; }
        if (!good || end > P[x.piece].seq.size()) throw std::logic_error("no such part of a contig");
        touched[P[x.piece].scaffold] = parted[P[x.piece].scaffold] = 1;
    }
    for (size_t i = 0; i < P.size(); ++i) ofScaffold[P[i].scaffold].push_back(i);

    // ---- the walk of every contig in a scaffold that is parted, as long as the scaffold tells it
    if (r.graph && r.paths->size() == nScaffolds) {
        vector<GfaPath> paths(nScaffolds);
        for (size_t s = 0; s < nScaffolds; ++s) if (parted[s]) paths[s] = (*r.paths)[s];
        vector<EmitPiece> named = P;
        for (size_t i = 0; i < named.size(); ++i) named[i].name = std::to_string(i);
        AgpGfaStats ignored;
        for (GfaPath& w : contigPathsV2(*r.scaffolds, paths, *r.graph, named, ignored)) P[std::stoul(w.name)].walk = std::move(w.oriented);
        for (size_t s = 0; s < nScaffolds; ++s) if (parted[s]) (*r.paths)[s] = GfaPath();
    }

    // ---- the bases in doubt of the touched scaffolds, by their place in the text as it stands now
    const bool sites = r.uncertain && r.judged && r.judged->size() == nScaffolds;
    std::set<std::pair<size_t, size_t>> renewed;              // a judgement on another letter
    for (const Change& c : letters) renewed.insert({P[c.piece].scaffold, startOf(P[c.piece]) + c.at});
    if (sites) {
        vector<certainty::Site>& all = *r.uncertain;
        size_t stay = 0;
        for (size_t each = 0; each < all.size(); ++each) {
            certainty::Site y = all[each];
            if (y.record >= nScaffolds) continue;
            if (!touched[y.record]) { all[stay++] = y; continue; }
            const string& old = (*r.judged)[y.record];
            for (const size_t i : ofScaffold[y.record]) {
                const EmitPiece& p = P[i];
                if (y.position < p.objBegin || y.position >= p.objEnd) continue;
                if (old.compare(p.objBegin, p.objEnd - p.objBegin, p.cutFrontSeq + p.seq + p.cutBackSeq) != 0) {   // edited since
                    const size_t q = certainty::locate(p.seq, old, y.position, startOf(p));
                    if (q == string::npos) break;
                    y.position = startOf(p) + q;
                }
                if (!renewed.count({y.record, y.position})) all[stay++] = y;
                break;
            }
        }
        all.resize(stay);
        for (size_t s = 0; s < nScaffolds; ++s) if (touched[s]) (*r.judged)[s] = (*r.scaffolds)[s];
    }
    for (const Change& c : letters) {
        EmitPiece& p = P[c.piece];
        p.seq[c.at] = (*r.scaffolds)[p.scaffold][startOf(p) + c.at] = c.letter;
        if (sites) (*r.judged)[p.scaffold][startOf(p) + c.at] = c.letter;
    }

    // No contig begins or ends with N: where a cut lies beside an unknown letter (the records hold an A there), that letter belongs to neither part.
    std::set<std::pair<size_t, size_t>> unknown;
    if (sites) for (const certainty::Site& y : *r.uncertain) if (parted[y.record] && y.placeholder && y.action == certainty::Action::Mask) unknown.insert({y.record, y.position});
    const auto isUnknown = [&](const EmitPiece& p, size_t at) { return unknown.count({p.scaffold, startOf(p) + at}) > 0; };

    // ---- the scaffolds and their contigs, parted
    vector<Scaffold> S;
    for (size_t s = 0; s < nScaffolds; ++s) {
        Scaffold x;
        x.old = s;
        x.tag = (*r.tags)[s];
        x.block = (*r.blocks)[s];
        x.phase = (*r.phases)[s];
        x.to = (*r.scaffolds)[s].size();
        if (!parted[s]) {
            for (const size_t i : ofScaffold[s]) {
                x.parts.push_back({i, {0, 1, 0, 0, static_cast<long>(P[i].seq.size())}});
                x.pieces.push_back(P[i]);
            }
            S.push_back(std::move(x));
            continue;
        }
        out.circles += x.tag.find("_circular") != string::npos;
        x.whole = false;
        x.tag = linearTag(x.tag);
        if (x.block >= 1 && x.block <= r.groups) x.block = r.groups + 1;
        const auto holds = [&] {                              // without a contig that is written it is none
            return only.empty() ? !x.pieces.empty() : std::any_of(x.pieces.begin(), x.pieces.end(), [](const EmitPiece& p) { return !p.drop; });
        };
        auto close = [&](size_t at, size_t then) {            // the scaffold ends before letter `at`, the next one begins at `then`
            Scaffold next;
            next.old = s; next.from = then; next.to = x.to;
            next.whole = false;
            next.tag = x.tag; next.block = x.block; next.phase = x.phase;
            x.to = at;
            if (holds()) S.push_back(std::move(x));
            x = std::move(next);
        };
        bool behind = false;                                  // the contig before was not kept to its end: here a scaffold begins
        for (const size_t i : ofScaffold[s]) {
            const EmitPiece& p = P[i];
            if (behind && p.drop) continue;                   // too short for a contig, and the scaffold that showed it ends before
            if (behind) x.from = p.objBegin;
            const auto stays = only.find(i);
            if (stays != only.end()) {
                size_t end = 0;                               // of the part before
                for (const auto& t : *stays->second) {
                    size_t a = t.first, b = t.second;
                    while (a + 1 < b && a > 0 && isUnknown(p, a)) ++a;
                    while (a + 1 < b && b < p.seq.size() && isUnknown(p, b - 1)) --b;
                    if (a > 0) {
                        if (x.pieces.empty()) x.from = startOf(p) + a;
                        else close(end > 0 ? startOf(p) + end : x.from + x.pieces.back().objEnd, startOf(p) + a);
                    }
                    EmitPiece q = p;
                    q.tag = linearTag(p.tag);
                    q.seq = p.seq.substr(a, b - a);
                    q.walk.clear();
                    if (a > 0) q.cutFrontSeq.clear();
                    if (x.pieces.empty()) q.gap.clear();
                    if (b < p.seq.size()) q.cutBackSeq.clear();
                    q.objBegin = (a > 0 ? startOf(p) + a : p.objBegin) - x.from;
                    q.objEnd = (b < p.seq.size() ? startOf(p) + b : p.objEnd) - x.from;
                    x.parts.push_back({i, {0, 1, -static_cast<long>(a), static_cast<long>(a), static_cast<long>(b)}});
                    x.pieces.push_back(std::move(q));
                    end = b;
                }
                behind = end < p.seq.size();
                if (behind && !x.pieces.empty()) close(x.from + x.pieces.back().objEnd, p.objEnd);
                continue;
            }
            size_t from = 0;
            for (size_t k = 0; k <= cutsOf[i].size(); ++k) {
                const bool last = k == cutsOf[i].size();
                size_t to = last ? p.seq.size() : cutsOf[i][k].at, then = to;
                if (!last) {                                  // of every part one letter stays
                    const size_t next = k + 1 < cutsOf[i].size() ? cutsOf[i][k + 1].at : p.seq.size();
                    to = std::max(from + 1, to - std::min(to, cutsOf[i][k].before));
                    then = std::min(next - 1, then + cutsOf[i][k].behind);
                    while (to > from + 1 && isUnknown(p, to - 1)) --to;
                    while (then + 1 < next && isUnknown(p, then)) ++then;
                }
                EmitPiece q = p;
                q.tag = linearTag(p.tag);
                if (!cutsOf[i].empty()) { q.seq = p.seq.substr(from, to - from); q.walk.clear(); }
                if (from > 0) { q.cutFrontSeq.clear(); q.gap.clear(); }
                if (!last) q.cutBackSeq.clear();
                if (behind) { q.gap.clear(); behind = false; }
                q.objBegin = (from > 0 ? startOf(p) + from : p.objBegin) - x.from;
                q.objEnd = (last ? p.objEnd : startOf(p) + to) - x.from;
                x.parts.push_back({i, {0, 1, -static_cast<long>(from), static_cast<long>(from), static_cast<long>(to)}});
                x.pieces.push_back(std::move(q));
                if (!last) close(startOf(p) + to, startOf(p) + then);
                from = then;
            }
        }
        if (holds()) S.push_back(std::move(x));
    }
    for (const size_t s : parted) out.scaffolds += s != 0;

    // ---- plasmid groups by size, and the order of the file: the rules of one_place.cpp
    for (Scaffold& x : S) x.text = (*r.scaffolds)[x.old].substr(x.from, x.to - x.from);
    std::map<size_t, size_t> size;
    for (const Scaffold& x : S) if (x.block >= 1 && x.block <= r.groups) size[x.block] += x.text.size();
    vector<std::pair<size_t, size_t>> bySize(size.begin(), size.end());
    ::steady::sort(bySize.begin(), bySize.end(), [](const auto& a, const auto& b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
    vector<size_t> groupNow(r.groups + 1, 0);
    for (size_t i = 0; i < bySize.size(); ++i) groupNow[bySize[i].first] = i + 1;
    for (Scaffold& x : S) {
        if (x.block > r.groups) x.block = x.block - r.groups + bySize.size();
        else if (x.block) {
            x.block = groupNow[x.block];
            x.tag = oneplace::withGroup(x.tag, x.block);
            for (EmitPiece& p : x.pieces) p.tag = oneplace::withGroup(p.tag, x.block);
        }
    }
    r.groups = bySize.size();
    std::stable_sort(S.begin(), S.end(), [](const Scaffold& a, const Scaffold& b) {
        if (a.block != b.block) return a.block < b.block;
        if (a.phase != b.phase) return a.phase < b.phase;
        if (a.phase == 0) return std::tie(a.old, a.from) < std::tie(b.old, b.from);
        if (a.text.size() != b.text.size()) return a.text.size() > b.text.size();
        return a.text < b.text;
    });

    // ---- write everything back
    vector<EmitPiece> pieces;
    vector<string> scaffolds, tags, judged;
    vector<double> covs;
    vector<GfaPath> paths;
    vector<size_t> blocks;
    vector<int> phases;
    vector<vector<size_t>> now(nScaffolds);                   // old scaffold -> the new ones
    vector<size_t> oldOf;                                     // new piece -> old piece
    out.moved.resize(P.size());
    for (size_t s = 0; s < S.size(); ++s) {
        Scaffold& x = S[s];
        now[x.old].push_back(s);
        for (size_t k = 0; k < x.pieces.size(); ++k) {
            EmitPiece& p = x.pieces[k];
            p.scaffold = s;
            p.ordinal = k;
            p.piecesInScaffold = x.pieces.size();
            x.parts[k].second.piece = pieces.size();
            out.moved[x.parts[k].first].push_back(x.parts[k].second);
            oldOf.push_back(x.parts[k].first);
            pieces.push_back(std::move(p));
        }
        tags.push_back(x.tag);
        covs.push_back((*r.covs)[x.old]);
        paths.push_back(x.whole && x.old < r.paths->size() ? (*r.paths)[x.old] : GfaPath());
        blocks.push_back(x.block);
        phases.push_back(x.phase);
        if (sites) judged.push_back(x.whole ? (*r.judged)[x.old] : x.text);
        scaffolds.push_back(std::move(x.text));
    }
    for (auto& m : out.moved) ::steady::sort(m.begin(), m.end(), [](const Applied::Moved& a, const Applied::Moved& b) { return a.from < b.from; });
    if (sites) {
        for (certainty::Site& y : *r.uncertain) {
            bool stands = false;
            for (const size_t s : now[y.record]) {
                const Scaffold& x = S[s];
                if (!x.whole && (y.position < x.from || y.position >= x.to)) continue;
                y.record = s;
                stands = true;
                if (x.whole) break;
                y.position -= x.from;
                if (((x.from > 0 && y.position == 0) || (y.position + 1 == scaffolds[s].size() && x.to < (*r.scaffolds)[x.old].size())) && y.action == certainty::Action::Mask)
                    y.action = certainty::Action::Doubt;      // no contig ends with N
                break;
            }
            if (!stands) y.record = UINT32_MAX;                // left out beside a cut
        }
        r.uncertain->erase(std::remove_if(r.uncertain->begin(), r.uncertain->end(), [](const certainty::Site& y) { return y.record == UINT32_MAX; }), r.uncertain->end());
        certainty::sortSites(*r.uncertain);
        r.judged->swap(judged);
    }
    if (r.recordStage) {                                      // one row per written piece, in their order
        p2::RecordStageResult& stage = *r.recordStage;
        vector<const p2::RecordRow*> rowOf(P.size(), nullptr);
        for (const p2::RecordRow& x : stage.rows) if (x.piece < P.size()) rowOf[x.piece] = &x;
        vector<p2::RecordRow> rows;
        for (size_t i = 0; i < pieces.size(); ++i) {
            if (pieces[i].drop) continue;
            const p2::RecordRow* old = rowOf[oldOf[i]];
            p2::RecordRow row;
            if (old && cutsOf[oldOf[i]].empty() && !only.count(oldOf[i])) row = *old;
            else {
                if (old) { row.oldTag = old->oldTag; row.phixFrac = old->phixFrac; row.spikein = old->spikein; }
                row.verdict = "-";
                row.topology = "linear";
                row.edit = "opened";
                row.lenBefore = old ? old->lenAfter : pieces[i].seq.size();
                row.lenAfter = pieces[i].seq.size();
            }
            row.piece = i;
            rows.push_back(std::move(row));
        }
        stage.rows.swap(rows);
        for (size_t k = 0; k < out.circles && stage.st.writtenCircular > 0; ++k) { --stage.st.writtenCircular; ++stage.st.writtenLinear; }
        if (!only.empty())                                    // no row of letters that are gone
            stage.edits.erase(std::remove_if(stage.edits.begin(), stage.edits.end(), [&](const p2::EditRow& e) {
                if (e.piece >= P.size() || !only.count(e.piece)) return false;
                for (const Applied::Moved& m : out.moved[e.piece]) if (static_cast<long>(e.start) <= m.to && static_cast<long>(e.end) >= m.from) return false;
                return true;
            }), stage.edits.end());
        for (p2::EditRow& e : stage.edits) {
            if (e.piece >= P.size() || out.moved[e.piece].empty()) continue;
            const vector<Applied::Moved>& m = out.moved[e.piece];
            const Applied::Moved* to = &m[0];                 // the part that holds the start of the edit
            for (const Applied::Moved& x : m) if (e.bases > 0 && static_cast<long>(e.start) >= x.from) to = &x;
            e.piece = to->piece;
            if (e.bases > 0 && m.size() > 1) {
                const long l = to->to - to->from;
                e.start = static_cast<size_t>(std::min(l, std::max(0L, static_cast<long>(e.start) + to->shift)));
                e.end = static_cast<size_t>(std::min(l, std::max(0L, static_cast<long>(e.end) + to->shift)));
            }
        }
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

// The part of an old piece that ends before its letter `at`, or begins behind it. Letters between the two belong to neither.
const Applied::Moved* beside(const vector<Applied::Moved>& parts, long at, bool left) {
    const Applied::Moved* next = nullptr;
    for (const Applied::Moved& m : parts) if (left ? m.to <= at && (!next || m.to > next->to) : m.from >= at && (!next || m.from < next->from)) next = &m;
    return next;
}

// Where a join wrote letters (rows "OP"), by piece.
std::map<size_t, vector<std::pair<size_t, size_t>>> joinedBy(const Applied& rows) {
    std::map<size_t, vector<std::pair<size_t, size_t>>> joined;
    for (size_t i = 0; i < rows.editRows.size(); ++i) {
        const string& row = rows.editRows[i];
        if (row.compare(0, 3, "OP\t") != 0) continue;
        const size_t a = row.find('\t', 3) + 1, b = row.find('\t', a) + 1;
        joined[rows.editPieces[i]].push_back({std::stoul(row.substr(a)), std::stoul(row.substr(b))});
    }
    return joined;
}

// The letters at the opened ends that a join wrote (rows "OP"), that no read shows now, and whose word, from the letter inwards, stands in no
// segment of the graph. They are taken into the cuts. back: cuts that would leave less than `least` of a part. False: there are no such letters.
bool leaveOut(vector<Opening>& cuts, std::set<size_t>& back, const Parted& done, const Applied& rows, const Records& r, const vector<certainty::Site>& fresh, size_t least) {
    if (!r.graph) return false;                               // nobody can say that a letter comes from nowhere
    std::map<size_t, vector<std::pair<size_t, size_t>>> joined = joinedBy(rows);
    std::set<std::pair<size_t, size_t>> unseen;               // scaffold, place in it
    for (const certainty::Site& y : fresh) if (y.action == certainty::Action::Unseen && y.fragments == 0) unseen.insert({y.record, y.position});

    struct End { size_t cut, piece; bool left; vector<uint64_t> words; };      // words: of its loose letters, from the end inwards
    vector<End> ends;
    std::map<uint64_t, bool> known;                           // ... and whether the graph has them
    for (size_t c = 0; c < cuts.size(); ++c)
        for (const bool left : {true, false}) {
            const Applied::Moved* m = beside(done.moved[cuts[c].piece], static_cast<long>(cuts[c].at), left);
            if (!m || !joined.count(m->piece)) continue;
            const EmitPiece& p = (*r.pieces)[m->piece];
            const auto& of = joined[m->piece];
            End e{c, m->piece, left, {}};
            for (size_t n = 0; n + shortpieces::kWord <= p.seq.size(); ++n) {
                const size_t at = left ? p.seq.size() - 1 - n : n;
                if (!unseen.count({p.scaffold, startOf(p) + at}) || !std::any_of(of.begin(), of.end(), [&](const auto& x) { return at >= x.first && at < x.second; })) break;
                uint64_t word = ~uint64_t{0};                 // none: another letter than ACGT lies in it
                shortpieces::eachWord(p.seq.substr(left ? at + 1 - shortpieces::kWord : at, shortpieces::kWord), [&](uint64_t w) { word = w; }, [] {});
                e.words.push_back(word);
                known[word] = false;
            }
            if (!e.words.empty()) ends.push_back(std::move(e));
        }
    if (ends.empty()) return false;
    for (const Unitig& u : r.graph->nodes)
        if (!u.deleted) shortpieces::eachWord(u.seq, [&](uint64_t w) { const auto it = known.find(w); if (it != known.end()) it->second = true; }, [] {});

    std::map<size_t, size_t> gone;                            // by piece: a part between two cuts loses letters at both ends
    bool any = false;
    for (const End& e : ends) {
        const size_t n = static_cast<size_t>(std::find_if(e.words.begin(), e.words.end(), [&](uint64_t w) { return known[w]; }) - e.words.begin());
        if (n == 0) continue;
        any = true;
        gone[e.piece] += n;
        if ((*r.pieces)[e.piece].seq.size() < least + gone[e.piece]) back.insert(e.cut);
        Opening& c = cuts[e.cut];
        const long at = static_cast<long>(c.at);
        const Applied::Moved* m = beside(done.moved[c.piece], at, e.left);
        (e.left ? c.before : c.behind) = n + static_cast<size_t>(e.left ? at - m->to : m->from - at);
    }
    return any;
}

}  // namespace

Opened open(Records& r, Applied& before, const vector<certainty::Library>& libraries, int threads, int mode, size_t least, const vector<Held>& held) {
    util::Timer time;
    Opened o;
    Done d;
    certainty::SitesAway away;
    const auto stage = [&] {
        oneplace::Written now = oneplace::written(r);
        o.contigs = now.texts.size();
        vector<string> texts = now.texts;
        away.lay(r.uncertain);
        TextsAway mine(textsOf(r));
        TextsAway asWritten(textsOf(now.texts));
        readsplace::again(libraries, memplan::Work::Ends, "the places of the contigs");
        d = run(texts, least, libraries, threads, mode, held);
        asWritten.back();
        mine.back();
        if (!away.back()) throw std::bad_alloc();
        o.reach = d.reach;
        o.idle = d.idle;
        if (mode == 2) return;                                // it only writes the log
        if (r.recordStage && env::on("TESSERACT_RING_TIED", false) && !d.untied.empty()) {      // the claim of a circle has to hold at every place
            const vector<size_t> live = livePieces(r);
            for (const Place& k : d.untied)
                for (p2::RecordRow& x : r.recordStage->rows)
                    if (x.piece == live[static_cast<size_t>(k.contig)] && k.odds > x.untiedOdds) { x.untied = k.q + 1; x.untiedOdds = k.odds; }
        }
        if (d.opened + d.rewritten == 0) return;
        const vector<size_t> live = livePieces(r);
        vector<string> whole(texts.begin(), texts.begin() + static_cast<long>(now.texts.size()));     // rewritten, not opened
        for (size_t i = texts.size(); i-- > now.texts.size();) whole[d.origin[i]] += texts[i];        // the parts were taken off from the back
        vector<Change> letters;
        for (const Rewrite& w : d.rewrites)
            for (size_t at = w.from; at <= w.to; ++at)
                if (whole[w.contig][at] != now.texts[w.contig][at]) letters.push_back({live[w.contig], at, whole[w.contig][at]});
        vector<Opening> cuts;
        for (const Cut& c : d.cuts) cuts.push_back({live[c.contig], c.at});
        for (vector<string>* v : {&texts, &whole, &now.texts}) vector<string>().swap(*v);      // what was found is in `letters` and `cuts`

        for (;;) {                                            // once more where the judge finds letters that nothing holds at an opened end
            RecordsCopy other(r);
            Applied rows = before;
            const Parted done = part(cuts, letters, other.rec);
            oneplace::follow(rows, done.moved);
            oneplace::Zones zones;
            const auto near = [&](size_t old, long from, long to) {     // letters [from, to) of an old piece, where they stand now
                for (const Applied::Moved& m : done.moved[old]) {
                    const long a = std::max(from, m.from), b = std::min(to, m.to);
                    if (a >= b) continue;
                    const EmitPiece& p = other.pieces[m.piece];
                    zones[p.scaffold].push_back({startOf(p) + static_cast<size_t>(a + m.shift), startOf(p) + static_cast<size_t>(b + m.shift)});
                }
            };
            size_t leftOut = 0;
            const auto row = [&](size_t old, long at, bool left, const string& text) {
                const Applied::Moved* m = beside(done.moved[old], at, left);
                if (!m) return;
                const long n = left ? at - m->to : m->from - at;
                const string stands = "\t" + std::to_string((left ? m->to : m->from) + m->shift);
                rows.editRows.push_back(text + (n ? ":left_out=" + std::to_string(n) : "") + stands + stands + "\t0");
                rows.editPieces.push_back(m->piece);
                leftOut += static_cast<size_t>(n);
            };
            for (const Cut& c : d.cuts) {
                const size_t old = live[c.contig];
                const long at = static_cast<long>(c.at);
                near(old, at - d.reach, at + d.reach);
                char text[160];
                std::snprintf(text, sizeof(text), "MO\topen:leave=%d:come=%d:tie=%d:odds=%.1f", c.place.leave, c.place.come, c.place.tie, c.place.odds);
                row(old, at, true, text);
                row(old, at, false, text);
            }
            for (const Rewrite& w : d.rewrites) {
                const size_t old = live[w.contig];
                near(old, static_cast<long>(w.from) - d.reach, static_cast<long>(w.to) + 1 + d.reach);
                for (const Applied::Moved& m : done.moved[old]) {
                    if (static_cast<long>(w.from) < m.from || static_cast<long>(w.from) >= m.to) continue;
                    const long a = static_cast<long>(w.from) + m.shift, b = std::min(static_cast<long>(w.to) + 1, m.to) + m.shift;
                    rows.editRows.push_back("MO\trewrite:letters=" + std::to_string(w.letters) + "\t" + std::to_string(a) + "\t" + std::to_string(b) + "\t" + std::to_string(b - a));
                    rows.editPieces.push_back(m.piece);
                }
            }
            if (certainty::mode() == 1 && r.uncertain && r.judged && r.judged->size() == r.scaffolds->size()) {
                vector<certainty::Site> fresh;
                const bool guessed = oneplace::joinLetters() || oneplace::agreedLetters();
                const vector<certainty::Site> held = guessed ? certainty::guessedPlaces(other.uncertain) : certainty::smallLetters() == 2 ? certainty::heldPlaces(other.uncertain) : vector<certainty::Site>();
                vector<certainty::Stretch> only = oneplace::stretchesOf(zones);        // the only places where the answer is looked at: here, and in leaveOut()
                for (const auto& piece : joinedBy(rows)) for (const auto& x : piece.second) if (piece.first < other.pieces.size()) {
                    const EmitPiece& p = other.pieces[piece.first];
                    only.push_back({p.scaffold, startOf(p) + x.first, startOf(p) + x.second});
                }
                certainty::SitesAway its(&other.uncertain, true);
                TextsAway unread(textsOf(other.rec, kJudged | kPieces));      // the judge reads the scaffolds
                readsplace::again(libraries, memplan::Work::Mosaic, "a judgement of the opened contigs");
                const certainty::Stats st = certainty::run(other.scaffolds, libraries, threads, 1, fresh, nullptr, nullptr, nullptr, guessed || !held.empty() ? &held : nullptr, oneplace::agreedLetters(), &only);
                unread.back();
                if (!its.back()) throw std::bad_alloc();
                if (st.idle.empty()) {
                    std::set<size_t> back;
                    if (leaveOut(cuts, back, done, rows, other.rec, fresh, least)) {
                        for (auto it = back.rbegin(); it != back.rend(); ++it) {
                            cuts.erase(cuts.begin() + static_cast<std::ptrdiff_t>(*it));
                            d.cuts.erase(d.cuts.begin() + static_cast<std::ptrdiff_t>(*it));
                            --d.opened;
                            ++d.left;
                        }
                        if (!d.cuts.empty() || !letters.empty()) continue;
                        o.left = d.left;
                        return;                               // nothing is left to write
                    }
                    oneplace::Review v;
                    if (oneplace::agreedLetters()) fresh = oneplace::answered(zones, std::move(fresh), other.rec, v);
                    oneplace::renew(zones, fresh, other.uncertain, v, oneplace::joinLetters());
                    o.judged = v.sites;
                    o.masked = v.masked;
                } else std::fprintf(stderr, "[mosaic] letters not judged: %s\n", st.idle.c_str());
            }
            o.opened = d.opened; o.rewritten = d.rewritten; o.letters = d.letters; o.left = d.left;
            o.scaffolds = done.scaffolds;
            o.circles = done.circles;
            o.leftOut = leftOut;
            other.moveTo(r);
            std::swap(before, rows);
            return;
        }
    };
    const auto idle = [&](const string& why) {
        const size_t contigs = o.contigs;
        o = Opened();
        o.contigs = contigs;
        o.idle = why;
        util::leftOut("mosaic", why);
        std::fprintf(stderr, "[mosaic] mode=%d idle=%s\n", mode, why.c_str());
    };
    try {
        stage();
    } catch (const std::bad_alloc&) {
        idle("not enough memory");
    } catch (const std::exception& e) {
        idle(e.what());
    }
    away.backOrEnd();                                         // where something was thrown: what the step had is gone now
    o.mode = mode;
    o.seconds = time.elapsed();
    if (o.wrote())
        std::fprintf(stderr, "[mosaic] written opened=%zu rewritten=%zu letters=%zu scaffolds_parted=%zu circles_opened=%zu judged_again=%zu written_n=%zu left_out=%zu seconds=%.1f\n",
                     o.opened, o.rewritten, o.letters, o.scaffolds, o.circles, o.judged, o.masked, o.leftOut, o.seconds);
    return o;
}

namespace {

// `against`: does this place, on this text, speak against that spot?
template <class Fn> Refused asked(const vector<string>& texts, const vector<Spot>& joins, const vector<certainty::Library>& libraries, int threads, Fn against) {
    const Answer a = ask(texts, [&] { return oneplace::readPairs(libraries); }, threads, mode() == 3);
    std::map<size_t, Place> out;
    for (const Place& m : shown(a.places))
        for (const Spot& s : joins) {
            if (!against(m, s, a.lib.reach)) continue;
            const auto it = out.find(s.join);
            if (it == out.end()) out[s.join] = m;
            else if (m.odds > it->second.odds) it->second = m;
        }
    Refused x;
    x.joins.assign(out.begin(), out.end());
    x.idle = a.idle;
    return x;
}

}  // namespace

Refused twoTexts(const vector<Spot>& joins, const Records& r, const vector<certainty::Library>& libraries, int threads) {
    const vector<size_t> live = livePieces(r);
    return asked(oneplace::written(r).texts, joins, libraries, threads, [&](const Place& m, const Spot& s, int reach) {
        return s.piece == live[static_cast<size_t>(m.contig)] && static_cast<long>(s.at) <= m.p + reach && m.q <= static_cast<long>(s.at + s.length) + reach;
    });
}

Refused twoTextsInScaffolds(const vector<Spot>& links, const Records& r, const vector<certainty::Library>& libraries, int threads) {
    vector<string> texts = *r.scaffolds;
    if (r.uncertain && r.judged)
        for (size_t s = 0; s < texts.size(); ++s) certainty::applyMask(texts[s], "", *r.judged, *r.uncertain, s, 0, nullptr, certainty::kForSteps);
    return asked(texts, links, libraries, threads, [](const Place& m, const Spot& s, int) {
        return s.piece == static_cast<size_t>(m.contig) && m.q < static_cast<long>(s.at) && m.p >= static_cast<long>(s.at + s.length);
    });
}

string json(const Opened& o) {
    if (!(o.mode & 1)) return "";                             // what 2 found stands in the log alone
    p2::JsonObj j;
    j.u("mode", static_cast<unsigned long long>(o.mode));
    if (!o.idle.empty()) j.str("idle", o.idle);
    j.u("contigs_before", o.contigs).u("opened", o.opened).u("rewritten", o.rewritten).u("letters", o.letters).u("left", o.left);
    j.u("scaffolds_parted", o.scaffolds).u("circles_opened", o.circles).u("judged_again", o.judged).u("masked", o.masked).u("left_out", o.leftOut);
    return j.done();
}

string html(const Opened& o) {
    if (!(o.mode & 1)) return "";
    if (!o.idle.empty()) return "the contigs were not searched for places where two parts of the genome meet (" + o.idle + ").";
    const auto n = [](size_t v) { return util::commify(static_cast<long long>(v)); };
    return "the read pairs were asked whether every contig stays in one place of the genome. " + n(o.opened) + " contigs that ran from one place into another were opened there, and " +
           n(o.letters) + " bases in " + n(o.rewritten) + " places got the letter of their own copy of a repeat.";
}

}  // namespace mosaic
}  // namespace ts
