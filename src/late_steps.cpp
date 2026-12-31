// See late_steps.h.
#include "late_steps.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <tuple>

#include "envflags.h"
#include "label_depth.h"
#include "last_links.h"
#include "program.h"
#include "records_copy.h"
#include "second_layer.h"
#include "short_pieces.h"
#include "steady_sort.h"
#include "util.h"

namespace ts {
namespace late {

Modes modes() {
    return {mosaic::mode(), secondlayer::mode(), static_cast<int>(env::integer("TESSERACT_RING_PROOF", 0)), lastlinks::mode(), static_cast<int>(env::integer("TESSERACT_SECOND_COPY", 0)), kMeta ? static_cast<int>(env::integer("TESSERACT_DEPTH_FLOOR", 0)) : 0};
}

double shown(double depth) {
    char text[64];
    std::snprintf(text, sizeof(text), "%.4f", depth);
    return std::strtod(text, nullptr);
}

UnitigGraph shown(const UnitigGraph& g, const LabelDepth* label) {
    UnitigGraph s;
    s.setK(g.k());
    s.nodes = g.nodes;
    for (Unitig& n : s.nodes) {
        if (n.deleted) { n = Unitig(); n.deleted = true; continue; }
        n.coverage = shown(label ? (*label)(n.seq, n.coverage) : n.coverage);
        for (std::vector<Link>& side : n.ends) {
            side.erase(std::remove_if(side.begin(), side.end(), [&](const Link& l) { return g.nodes[l.to].deleted; }), side.end());
            ::steady::sort(side.begin(), side.end(), [](const Link& a, const Link& b) { return std::tie(a.to, a.toEnd) < std::tie(b.to, b.toEnd); });
        }
    }
    return s;
}

namespace {

void asShown(RecordsCopy& c, const LabelDepth* label) {
    const auto printed = [&](const std::string& s, double depth) { return shown(label ? (*label)(s, depth) : depth); };
    for (EmitPiece& p : c.pieces) p.cov = printed(p.seq, p.cov);
    for (size_t s = 0; s < c.scaffolds.size(); ++s) c.covs[s] = printed(c.scaffolds[s], c.covs[s]);
    // base_certainty.tsv has no row for a base that stays without a doubt. A letter that is shown small because the reads show two real ones is in doubt.
    c.uncertain.erase(std::remove_if(c.uncertain.begin(), c.uncertain.end(), [](const certainty::Site& y) {
        return (y.action == certainty::Action::Keep && !y.closed && !y.weak) || (y.action == certainty::Action::Mixed && !y.settled);
    }), c.uncertain.end());
    // Nor does it say more of a base that no read shows than its letter, or call the first and the last letter of a contig masked.
    std::set<std::pair<size_t, size_t>> ends;
    for (const EmitPiece& p : c.pieces) {
        if (p.drop || p.seq.empty()) continue;
        const size_t a = p.objBegin + p.cutFrontSeq.size();
        ends.insert({p.scaffold, a});
        ends.insert({p.scaffold, a + p.seq.size() - 1});
    }
    for (certainty::Site& y : c.uncertain) {
        if (y.action == certainty::Action::Unseen) y.best = y.written;
        else if (y.action == certainty::Action::Mask && ends.count({y.record, y.position})) y.action = certainty::Action::Doubt;
    }
}

std::vector<std::string> textsOf(const oneplace::Records& r, const std::vector<Piece>& behind) {
    std::vector<std::string> t = oneplace::written(r).texts;
    for (const Piece& p : behind) t.push_back(p.text);
    return t;
}

// A contig that got the letters of its own copy no longer shows those of the other one. Where that copy stands in no other record, a segment of
// the graph that is too short for one still has it. Segments that show nothing of what was lost are not asked: where a contig differs from them,
// it was corrected on purpose. Nor are those that were left out before (`out`, Task::out).
void addLost(std::vector<Piece>& pieces, const std::vector<std::string>& before, const oneplace::Records& r, const std::vector<char>& out, size_t least, int threads) {
    if (!r.graph) return;
    p2::FixedCountTable had, has;                             // the words of these segments in the texts before and now
    const auto each = [&](const auto& fn) {
        for (size_t u = 0; u < r.graph->nodes.size(); ++u) {
            const Unitig& n = r.graph->nodes[u];
            if (!n.deleted && n.seq.size() < least && !(u < out.size() && out[u])) fn(n);
        }
    };
    if (memplan::lean()) {
        size_t most = 0;
        each([&](const Unitig& n) { most += n.seq.size(); });
        had.expect(most);
        has.expect(most);
    }
    each([&](const Unitig& n) { shortpieces::eachWord(n.seq, [&](uint64_t x) { had.addKey(x); has.addKey(x); }, [] {}); });
    const auto look = [&](p2::FixedCountTable& t, const std::vector<std::string>& texts) {
        t.freeze(true, threads);
        secondlayer::parallel(texts.size(), threads, [&](size_t i) { shortpieces::eachWord(texts[i], [&](uint64_t x) { t.hit(x); }, [] {}); });
    };
    look(had, before);
    look(has, textsOf(r, pieces));
    each([&](const Unitig& n) {
        bool shows = false;
        shortpieces::eachWord(n.seq, [&](uint64_t x) { shows = shows || (had.count(x) && !has.count(x)); }, [] {});
        if (shows) pieces.push_back({n.seq, n.coverage});
    });
}

// Those of the short pieces that still show something new.
void keepNeeded(std::vector<Piece>& pieces, const oneplace::Records& r, int threads) {
    std::vector<std::string> texts;
    for (const Piece& p : pieces) texts.push_back(p.text);
    std::vector<Piece> now;
    for (const size_t i : shortpieces::missing(oneplace::written(r).texts, texts, {}, threads)) now.push_back(pieces[i]);
    pieces.swap(now);
}

}  // namespace

Done run(Task& t, const Modes& m) {
    Done d;
    d.opened.mode = m.mosaic;
    d.layer.mode = m.layer;
    d.links.mode = m.links;
    if (!m.any()) return d;
    RecordsCopy now(*t.records);
    oneplace::Applied rows = *t.placed;
    std::vector<Piece> behind = *t.behind;
    asShown(now, t.label);
    UnitigGraph graph;
    if (t.records->graph) { graph = shown(*t.records->graph, t.label); now.rec.graph = &graph; }

    if (m.mosaic && !t.pairs) { d.opened.idle = "library guard"; std::fprintf(stderr, "[mosaic] mode=%d idle=library guard\n", m.mosaic); }
    if (m.layer && !t.pairs) { d.layer.idle = "library guard"; std::fprintf(stderr, "[second-layer] mode=%d idle=library guard\n", m.layer); }
    if (m.links && !t.pairs) { d.links.idle = "library guard"; std::fprintf(stderr, "[last-links] mode=%d idle=library guard\n", m.links); }
    if constexpr (kMeta) if (m.floor) {                                            // before the contigs are asked for two texts: its joins are asked, too
        util::giveBackMemory();
        try {
            d.floor = depthfloor::run(now.rec, rows, t.libraries, t.out, t.threads, m.floor, t.price, t.readLetters, t.reach);
        } catch (const std::bad_alloc&) {                     // only before anything was written
            util::leftOut("depth floor", "not enough memory");
        }
        if (d.floor.wrote()) keepNeeded(behind, now.rec, t.threads);
    }
    std::vector<mosaic::Held> held;                           // of the contigs, by their number
    if (!d.floor.proven.empty()) {
        std::vector<int> number(now.rec.pieces->size(), -1);
        int n = 0;
        for (size_t i = 0; i < number.size(); ++i) if (!(*now.rec.pieces)[i].drop) number[i] = n++;
        for (const depthfloor::Proven& p : d.floor.proven) if (number[p.piece] >= 0) held.push_back({number[p.piece], static_cast<int>(p.from), static_cast<int>(p.to), p.bits});
    }
    if (m.mosaic && t.pairs) {
        util::giveBackMemory();
        std::vector<std::string> had = textsOf(now.rec, behind);
        TextsAway hadAway(ts::textsOf(had));
        d.opened = mosaic::open(now.rec, rows, t.libraries, t.threads, m.mosaic, t.least, held);
        hadAway.back();
        if (d.opened.rewritten && t.pieces) addLost(behind, had, now.rec, t.out, t.least, t.threads);
        if (d.opened.wrote()) keepNeeded(behind, now.rec, t.threads);
    }
    const auto ask = [&](const auto& step, int mode, secondlayer::Books& books) {
        util::giveBackMemory();
        std::vector<std::string> texts;
        for (const Piece& p : behind) texts.push_back(p.text);
        books = step(now.rec, texts, t.libraries, t.threads, mode, rows);
        if (books.wrote()) keepNeeded(behind, now.rec, t.threads);
    };
    if (m.layer && t.pairs) ask([](auto&&... x) { return secondlayer::run(x...); }, m.layer, d.layer);
    if (m.links && t.pairs) {
        ask([&](auto&&... x) { return lastlinks::run(x..., !m.layer || d.layer.wrote()); }, m.links, d.links);
        secondlayer::follow(d.layer, d.links);
    }
    if (m.ring && now.rec.recordStage) {
        const size_t back = p2::takeBackCircles(now.pieces, now.tags, *now.rec.recordStage, m.ring == 1);
        if (m.ring == 1) d.circles = back;
    }
    if (m.copy) {
        d.copy = secondcopy::run(now.rec, rows, t.libraries, t.threads, m.copy, static_cast<size_t>(d.opened.reach), t.least);
        if (d.copy.wrote()) {
            // What the layer knows of its joins and its open letters, by where they stand now.
            const auto now = [&](size_t& piece, size_t& at) {
                for (const oneplace::Applied::Moved& to : d.copy.moved[piece])
                    if (static_cast<long>(at) >= to.from && static_cast<long>(at) < to.to) { piece = to.piece; at = static_cast<size_t>(static_cast<long>(at) + to.shift); return true; }
                return false;
            };
            for (secondlayer::Books* b : {&d.layer, &d.links}) {
                std::vector<secondlayer::Letter> blanks;
                for (secondlayer::Letter x : b->blanks) if (now(x.piece, x.at)) blanks.push_back(x);
                b->blanks.swap(blanks);
                for (secondlayer::Entry& e : b->entries) if (e.open.empty() && !now(e.piece, e.at)) e.open = "left out with the second copy of a stretch";
            }
        }
    }
    if (!d.wrote()) return d;
    now.moveTo(*t.records);
    std::swap(*t.placed, rows);
    t.behind->swap(behind);
    return d;
}

}  // namespace late
}  // namespace ts
