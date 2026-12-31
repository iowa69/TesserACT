// Phase 2 W1 emit-A: R3 exact / verified circles and F5 spike-in labels on the written records,
// plus the counter lines and the report.json "p2" block of R2, R3 and F5. See p2_emit.h.
#include "p2_emit.h"
#include "worker_pool.h"

#include <iterator>
#include <limits>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <queue>
#include <set>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "envflags.h"
#include "kmer.h"
#include "rule_count.h"
#include "steady_sort.h"
#include "word_places.h"
#include "program.h"

namespace ts {
namespace p2 {

EmitConfig readConfig() {
    EmitConfig c;
    c.libGuard = env::on("TESSERACT_P2_LIBGUARD", false);
    if (const char* m = env::text("TESSERACT_P2_CIRC")) {
        if (std::strcmp(m, "close") == 0) c.circ = CircMode::Close;
        else if (std::strcmp(m, "verify") == 0) c.circ = CircMode::Verify;
    }
    c.spikein = env::on("TESSERACT_P2_SPIKEIN", false);
    c.circleLr = static_cast<int>(env::integer("TESSERACT_CIRCLE_LR", 0));
    c.ringProof = static_cast<int>(env::integer("TESSERACT_RING_PROOF", 0));
    c.ringRoutes = env::on("TESSERACT_RING_PROOF_ROUTES", false);
    return c;
}

const char* circModeName(CircMode m) {
    switch (m) {
        case CircMode::Off: return "off";
        case CircMode::Close: return "close";
        case CircMode::Verify: return "verify";
    }
    return "?";
}

const char* closureName(Closure c) {
    switch (c) {
        case Closure::NoPath: return "nopath";
        case Closure::EndsChanged: return "ends_changed";
        case Closure::RepeatEnd: return "repeat_end";
        case Closure::Self: return "self";
        case Closure::Via: return "via";
        case Closure::None: return "none";
        case Closure::Gapped: return "gapped";
    }
    return "?";
}

size_t takeBackCircles(std::vector<EmitPiece>& pieces, std::vector<std::string>& scaffoldTags, RecordStageResult& r, bool act) {
    std::vector<size_t> of(scaffoldTags.size(), 0);
    for (const EmitPiece& p : pieces) if (!p.drop) ++of[p.scaffold];
    const long reach = r.st.verify.windowHi;
    size_t claims = 0, back = 0;
    for (RecordRow& row : r.rows) {
        EmitPiece& p = pieces[row.piece];
        if (p.drop || of[p.scaffold] != 1 || p.tag.find("_circular") == std::string::npos) continue;
        ++claims;
        const ClosureResult& c = row.closure;
        const bool proven = oneLength(c, reach) && !row.untied;
        const std::string why = row.untied ? "place_not_tied:" + std::to_string(row.untied) + ":" + std::to_string(row.untiedOdds).substr(0, 4) : !c.pathN || !c.closed ? "not_asked" : c.isolated == 0 ? "other_roads_out_of_the_ends" : c.turn < 0 ? "no_turn" : c.turn > reach ? "turn_beyond_reach" : "turn_within_reach";
        std::fprintf(stderr, "[ring-proof] piece=%zu length=%zu %s why=%s turn=%ld at=%s reach=%ld closure=%s closing_piece=%s closing_length=%zu closing_depth=%.1f "
                             "neighbours=%s spans=%zu near=%zu exits=%zu lr=(%s)\n",
                     row.piece, p.seq.size(), proven ? "kept" : "not_proven", why.c_str(), c.turn, c.turnAt.empty() ? "-" : c.turnAt.c_str(), reach,
                     closureName(c.mode), c.viaSeg.empty() ? "-" : c.viaSeg.c_str(), c.viaLen, c.viaDp, c.neighbours.empty() ? "-" : c.neighbours.c_str(),
                     row.junction.spanReads, row.junction.nearJoin, row.junction.exitsNearJoin, row.lr.c_str());
        if (proven || !act) continue;
        ++back;
        if (row.untied && oneLength(c, reach)) fired::add(fired::RingTied);          // the [ring-proof] line above names it
        p.tag = scaffoldTags[p.scaffold] = dropCircular(p.tag);
        row.verdict = row.untied ? "linear_place_not_tied" : "linear_length_open";
        row.topology = "linear";
        if (r.st.writtenCircular > 0) { --r.st.writtenCircular; ++r.st.writtenLinear; }
    }
    std::fprintf(stderr, "[ring-proof] mode=%d claims=%zu taken_back=%zu\n", act ? 1 : 2, claims, back);
    return back;
}

std::string dropCircular(const std::string& tag) {
    std::string t = tag;
    const size_t c = t.find("_circular");
    if (c != std::string::npos) t.erase(c, std::strlen("_circular"));
    return t;
}

std::string dropGroup(const std::string& tag) {
    static const std::string kPlasmid = "_plas_";
    if (tag.compare(0, kPlasmid.size(), kPlasmid) != 0) return tag;
    size_t e = kPlasmid.size();
    while (e < tag.size() && tag[e] >= '0' && tag[e] <= '9') ++e;
    if (e == kPlasmid.size() || (e < tag.size() && tag[e] != '_')) return tag;
    return "_plas" + tag.substr(e);
}

bool plasmidByCircle() { return kMeta && env::on("TESSERACT_PLASMID_BY_CIRCLE", false); }

std::string writtenTag(const std::string& tag) {
    if (tag.compare(0, 5, "_plas") != 0 || !plasmidByCircle()) return tag;
    return tag.find("_circular") != std::string::npos ? dropGroup(tag) : "_unk";
}

PlasmidNames nameByCircle(std::vector<EmitPiece>& pieces, std::vector<std::string>& scaffoldTags, std::vector<std::string>& scaffoldNames,
                          std::vector<size_t>& blocks, std::vector<GfaPath>& paths) {
    PlasmidNames n;
    if (!plasmidByCircle()) return n;
    for (EmitPiece& p : pieces) {
        const std::string tag = writtenTag(p.tag);
        if (!p.drop && p.tag.compare(0, 5, "_plas") == 0) ++(tag == "_unk" ? n.renamed : n.circles);
        p.tag = tag;
    }
    std::unordered_map<std::string, std::string> renamed;
    for (size_t s = 0; s < scaffoldTags.size(); ++s) {
        const std::string was = scaffoldTags[s], tag = writtenTag(was);
        scaffoldTags[s] = tag;
        if (s < blocks.size()) blocks[s] = tag.compare(0, 4, "_chr") == 0 ? 0 : tag.compare(0, 5, "_plas") == 0 ? 1 : 2;
        if (tag == was || s >= scaffoldNames.size()) continue;
        std::string& name = scaffoldNames[s];
        if (name.size() < was.size() || name.compare(name.size() - was.size(), was.size(), was) != 0) continue;
        const std::string before = name;
        name.replace(name.size() - was.size(), was.size(), tag);
        renamed.emplace(before, name);
    }
    for (GfaPath& p : paths) if (const auto it = renamed.find(p.name); it != renamed.end()) p.name = it->second;
    return n;
}

// ---- graph helpers ---------------------------------------------------------------------------
namespace {

inline bool liveNode(const UnitigGraph& g, uint64_t o) {
    const uint64_t u = o >> 1;
    return u < g.nodes.size() && !g.nodes[u].deleted;
}

std::string orientedSeq(const UnitigGraph& g, uint64_t o) {
    return g.oriented(static_cast<uint32_t>(o >> 1), static_cast<int>(o & 1));
}

// Oriented successors of `o` ((unitig << 1) | orient, 0 = forward), as the GFA L lines list them:
// leaving a forward unitig through its 3' end, entering {v, 0} forward and {v, 1} reversed.
void successors(const UnitigGraph& g, uint64_t o, std::vector<uint64_t>& out) {
    out.clear();
    if (!liveNode(g, o)) return;
    const uint32_t u = static_cast<uint32_t>(o >> 1);
    for (const Link& l : g.exits(u, static_cast<int>(o & 1))) {
        if (l.to >= g.nodes.size() || g.nodes[l.to].deleted) continue;
        out.push_back((static_cast<uint64_t>(l.to) << 1) | static_cast<uint64_t>(l.toEnd & 1));
    }
}

void predecessors(const UnitigGraph& g, uint64_t o, std::vector<uint64_t>& out) {
    successors(g, o ^ 1ULL, out);
    for (uint64_t& x : out) x ^= 1ULL;
}

std::string segName(uint64_t o) { return std::to_string(o >> 1); }
char segSign(uint64_t o) { return (o & 1) ? '-' : '+'; }

// The coverage as the GFA prints it (dp:f:%.4f), which is what the prototype compared.
double dp4(const UnitigGraph& g, uint64_t o) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.4f", g.nodes[o >> 1].coverage);
    return std::strtod(buf, nullptr);
}

// For every piece from which `to` can be reached in `most` bases: the fewest bases that the way adds,
// that piece and `to` included.
std::map<uint64_t, long> waysTo(const UnitigGraph& g, uint64_t to, long most) {
    std::map<uint64_t, long> best;
    std::priority_queue<std::pair<long, uint64_t>, std::vector<std::pair<long, uint64_t>>, std::greater<>> todo;
    auto adds = [&](uint64_t o) { return static_cast<long>(g.nodes[o >> 1].seq.size()) - (g.k() - 1); };
    todo.push({adds(to), to});
    std::vector<uint64_t> before;
    while (!todo.empty()) {
        const auto [bases, o] = todo.top();
        todo.pop();
        if (!best.emplace(o, bases).second) continue;
        predecessors(g, o, before);
        for (uint64_t x : before)
            if (!best.count(x) && bases + adds(x) <= most) todo.push({bases + adds(x), x});
    }
    return best;
}

}  // namespace

ClosureResult closeWalk(const std::string& s, const std::vector<uint64_t>& walk, const UnitigGraph& g) {
    ClosureResult r;
    r.pathN = walk.size();
    if (walk.empty()) { r.mode = Closure::NoPath; return r; }
    const uint64_t first = walk.front(), last = walk.back();
    if (!liveNode(g, first) || !liveNode(g, last) || g.k() < 2) {
        r.mode = Closure::NoPath;
        r.note = "walk_off_graph";
        return r;
    }
    const size_t k1 = static_cast<size_t>(g.k() - 1);
    const std::string fseq = orientedSeq(g, first), lseq = orientedSeq(g, last);
    const bool endsOk = s.size() >= k1 && fseq.size() >= k1 && lseq.size() >= k1 &&
                        s.compare(0, k1, fseq, 0, k1) == 0 &&
                        s.compare(s.size() - k1, k1, lseq, lseq.size() - k1, k1) == 0;

    std::vector<uint64_t> outs, tmp;
    successors(g, last, outs);
    bool direct = false;
    std::vector<uint64_t> vias;
    for (uint64_t b : outs) {
        if (b == first) { direct = true; continue; }
        successors(g, b, tmp);
        for (uint64_t c : tmp)
            if (c == first) vias.push_back(b);
    }
    const std::set<uint64_t> outSet(outs.begin(), outs.end());
    std::vector<uint64_t> ins;
    predecessors(g, first, ins);
    const std::set<uint64_t> inSet(ins.begin(), ins.end());
    r.outLast = static_cast<int>(outSet.size());
    r.inFirst = static_cast<int>(inSet.size());
    // Isolated closure: every exit of the last segment re-enters the first one, directly or
    // through one connector, and every entry of the first segment comes from the last one the
    // same way (Unicycler's completed-circle rule extended to a bubble at the join).
    auto leadsToFirst = [&](uint64_t b) {
        if (b == first) return true;
        std::vector<uint64_t> nx;
        successors(g, b, nx);
        return std::find(nx.begin(), nx.end(), first) != nx.end();
    };
    auto comesFromLast = [&](uint64_t a) { return a == last || outSet.count(a) > 0; };
    bool iso = !outSet.empty() && !inSet.empty();
    if (iso) for (uint64_t b : outSet) if (!leadsToFirst(b)) { iso = false; break; }
    if (iso) for (uint64_t a : inSet) if (!comesFromLast(a)) { iso = false; break; }
    r.isolated = iso ? 1 : 0;

    if (!endsOk) {
        r.mode = Closure::EndsChanged;
    } else if (walk.size() > 1 && first == last) {
        // The walk re-enters its first segment: the circle is the walk minus that repeated
        // segment (its new bases plus the closing overlap).
        r.mode = Closure::RepeatEnd;
        const size_t cut = fseq.size();
        if (s.size() > cut && s.compare(s.size() - cut, cut, s, 0, cut) == 0) {
            r.closed = true;
            r.seq = s.substr(0, s.size() - cut);
        } else {
            r.note = "repeat_end_mismatch";
        }
    } else if (direct) {
        r.mode = Closure::Self;
        if (s.size() > k1 && s.compare(s.size() - k1, k1, s, 0, k1) == 0) {
            r.closed = true;
            r.seq = s.substr(0, s.size() - k1);
        } else {
            r.note = "overlap_mismatch";
        }
    } else if (!vias.empty()) {
        r.mode = Closure::Via;
        const std::set<uint64_t> vs(vias.begin(), vias.end());
        r.alts = vs.size();
        // The deepest connector; ties as the prototype breaks them (segment name as text, sign).
        uint64_t y = *vs.begin();
        auto key = [&](uint64_t o) { return std::make_tuple(dp4(g, o), segName(o), segSign(o)); };
        for (uint64_t o : vs)
            if (key(o) > key(y)) y = o;
        const std::string ys = orientedSeq(g, y);
        const long interior = static_cast<long>(ys.size()) - 2 * static_cast<long>(k1);
        r.viaSeg = segName(y) + segSign(y);
        r.viaLen = ys.size();
        r.viaDp = dp4(g, y);
        std::vector<uint64_t> others(vs.begin(), vs.end());
        ::steady::sort(others.begin(), others.end(), [](uint64_t a, uint64_t b) {
            return std::make_pair(segName(a), segSign(a)) < std::make_pair(segName(b), segSign(b));
        });
        for (uint64_t o : others) {
            if (o == y) continue;
            char buf[96];
            std::snprintf(buf, sizeof buf, "%s%s%c:%.1f", r.altDp.empty() ? "" : ",", segName(o).c_str(),
                          segSign(o), dp4(g, o));
            r.altDp += buf;
        }
        r.interior = interior;
        if (interior >= 0) {
            r.closed = true;
            r.seq = s + ys.substr(k1, ys.size() - 2 * k1);
        } else {
            const size_t o = static_cast<size_t>(-interior);
            if (s.size() > o && s.compare(s.size() - o, o, s, 0, o) == 0) {
                r.closed = true;
                r.seq = s.substr(0, s.size() - o);
            } else {
                r.note = "short_via_mismatch";
            }
        }
        std::vector<uint64_t> yo, yi;
        successors(g, y, yo);
        predecessors(g, y, yi);
        std::set<uint64_t> yOut(yo.begin(), yo.end()), yIn(yi.begin(), yi.end());
        yOut.erase(first);
        yIn.erase(last);
        r.viaOtherLinks = yOut.size() + yIn.size();
    } else {
        r.mode = Closure::None;
    }
    return r;
}

void lookForTurns(ClosureResult& r, const std::vector<uint64_t>& walk, const UnitigGraph& g) {
    if (walk.empty() || !r.closed || g.k() < 2) return;
    for (uint64_t o : walk) if (!liveNode(g, o)) return;
    const uint64_t first = walk.front(), last = walk.back();
    std::vector<uint64_t> next, before;
    std::set<uint64_t> closing;                              // the connectors, or the piece the walk starts and ends with
    successors(g, last, next);
    for (uint64_t y : next) {
        successors(g, y, before);
        if (y != first && std::find(before.begin(), before.end(), first) != before.end()) closing.insert(y);
    }
    if (walk.size() > 1 && first == last) closing.insert(first);
    const auto name = [&](uint64_t o) { return segName(o) + segSign(o); };
    // The way round the circle is a way back too, so only a shorter one is a turn.
    const long circle = static_cast<long>(r.seq.size());
    const auto look = [&](uint64_t y, long most) {
        std::map<uint64_t, long> back;                       // the shortest way from y back to y, by the piece that follows y
        const std::map<uint64_t, long> to = waysTo(g, y, most);
        successors(g, y, next);
        for (uint64_t o : next) {
            const auto it = to.find(o);
            if (it == to.end()) continue;
            back[o] = it->second;
            if (it->second >= circle || (r.turn >= 0 && r.turn <= it->second)) continue;
            r.turn = it->second;
            r.turnAt = name(y) + ">" + name(o);
        }
        return back;
    };
    for (uint64_t y : closing) {
        const std::map<uint64_t, long> back = look(y, std::numeric_limits<long>::max());
        const auto say = [&](uint64_t a, uint64_t b, uint64_t o, const std::string& way) {
            char buf[96];
            std::snprintf(buf, sizeof buf, ":%zu:%.1f", g.nodes[o >> 1].seq.size(), dp4(g, o));
            r.neighbours += (r.neighbours.empty() ? "" : ",") + name(a) + ">" + name(b) + buf + way;
        };
        predecessors(g, y, before);
        for (uint64_t o : std::set<uint64_t>(before.begin(), before.end())) if (o != last) say(o, y, o, "");
        for (uint64_t o : std::set<uint64_t>(next.begin(), next.end())) if (o != first) say(y, o, o, back.count(o) ? ":" + std::to_string(back.at(o)) : ":never");
    }
    for (uint64_t y : std::set<uint64_t>(walk.begin(), walk.end())) look(y, circle - 1);
}

bool oneLength(const ClosureResult& c, long reach) { return c.isolated != 0 && (c.turn < 0 || c.turn > reach); }

ClosureRoutes closureRoutes(const std::string& s, const std::vector<uint64_t>& walk, const UnitigGraph& g) {
    constexpr size_t kMaxNodes = 64, kMaxRoutes = 64;   // a larger region is not a bubble at the join
    ClosureRoutes out;
    if (walk.empty() || g.k() < 2) { out.why = "no_walk"; return out; }
    const uint64_t first = walk.front(), last = walk.back();
    if (!liveNode(g, first) || !liveNode(g, last)) { out.why = "walk_off_graph"; return out; }
    if (walk.size() > 1 && first == last) { out.why = "repeat_end"; return out; }
    const size_t k1 = static_cast<size_t>(g.k() - 1);
    const std::string fseq = orientedSeq(g, first), lseq = orientedSeq(g, last);
    if (s.size() < k1 || fseq.size() < k1 || lseq.size() < k1 || s.compare(0, k1, fseq, 0, k1) != 0 ||
        s.compare(s.size() - k1, k1, lseq, lseq.size() - k1, k1) != 0) { out.why = "ends_changed"; return out; }
    std::set<uint64_t> onWalk;
    for (uint64_t o : walk) onWalk.insert(o >> 1);
    // The region: everything reachable from `last` before `first`.
    std::set<uint64_t> region;
    std::vector<uint64_t> todo{last}, next;
    while (!todo.empty()) {
        const uint64_t o = todo.back();
        todo.pop_back();
        successors(g, o, next);
        if (next.empty()) { out.why = "dead_end"; return out; }
        for (uint64_t x : next) {
            if (x == first || region.count(x)) continue;
            if (onWalk.count(x >> 1) || region.count(x ^ 1ULL)) { out.why = "leaves_region"; return out; }
            region.insert(x);
            if (region.size() > kMaxNodes) { out.why = "large_region"; return out; }
            todo.push_back(x);
        }
    }
    auto entriesInside = [&](uint64_t o) {
        predecessors(g, o, next);
        for (uint64_t x : next)
            if (x != last && !region.count(x)) return false;
        return !next.empty();
    };
    bool inside = entriesInside(first);
    for (uint64_t o : region) inside = inside && entriesInside(o);
    if (!inside) { out.why = "entered_from_outside"; return out; }
    // Every route, depth first; a segment met twice on one route is a cycle.
    std::vector<uint64_t> path;
    bool bad = false;
    auto emit = [&]() {
        ClosureRoutes::Route r;
        std::string circle = s;
        for (uint64_t o : path) {
            const std::string q = orientedSeq(g, o);
            if (q.size() < k1 || circle.size() < k1 || circle.compare(circle.size() - k1, k1, q, 0, k1) != 0) return;
            circle += q.substr(k1);
            r.name += (r.name.empty() ? "" : ",") + segName(o) + segSign(o);
            r.depth = r.segments++ ? std::min(r.depth, g.nodes[o >> 1].coverage) : g.nodes[o >> 1].coverage;
        }
        if (circle.size() <= 2 * k1 || circle.compare(circle.size() - k1, k1, s, 0, k1) != 0) return;
        circle.resize(circle.size() - k1);
        if (path.empty()) { r.name = "self"; r.depth = g.nodes[last >> 1].coverage; }
        r.circle = std::move(circle);
        out.routes.push_back(std::move(r));
    };
    auto walkOn = [&](auto&& self, uint64_t o) -> void {
        std::vector<uint64_t> nx;
        successors(g, o, nx);
        ::steady::sort(nx.begin(), nx.end());
        nx.erase(std::unique(nx.begin(), nx.end()), nx.end());
        for (uint64_t x : nx) {
            if (bad) return;
            if (x == first) {
                emit();
                if (out.routes.size() > kMaxRoutes) bad = true;
                continue;
            }
            if (std::find(path.begin(), path.end(), x) != path.end()) { bad = true; return; }
            path.push_back(x);
            self(self, x);
            path.pop_back();
        }
    };
    walkOn(walkOn, last);
    if (bad || out.routes.empty()) {
        out.routes.clear();
        out.why = bad ? "cycle_or_many_routes" : "no_route";
        return out;
    }
    std::stable_sort(out.routes.begin(), out.routes.end(), [](const ClosureRoutes::Route& a, const ClosureRoutes::Route& b) {
        return a.depth > b.depth;
    });
    out.closed = true;
    return out;
}

size_t terminalSelfOverlap(const std::string& s, size_t lo, size_t hi) {
    if (s.size() < 2) return 0;
    size_t best = 0;
    const size_t top = std::min(hi, s.size() - 1);
    for (size_t o = lo; o <= top; ++o)
        if (s.compare(0, o, s, s.size() - o, o) == 0) best = o;
    return best;
}

size_t kMinusOneSelfOverlap(const std::string& s, const std::vector<int>& ladder) {
    size_t best = 0;
    for (int k : ladder) {
        if (k < 2) continue;
        const size_t o = static_cast<size_t>(k - 1);
        if (s.size() <= 2 * o) continue;
        if (o > best && s.compare(0, o, s, s.size() - o, o) == 0) best = o;
    }
    return best;
}

// ---- 31-mers in 64 bits ------------------------------------------------------------------------
namespace {

constexpr uint64_t kKmerMask = (uint64_t(1) << (2 * kAnchorK)) - 1;
constexpr int kTopShift = 2 * (kAnchorK - 1);

// fn(canonical, position of the first base, strand: 0 when the forward k-mer is canonical)
template <class F>
void forEach31(const std::string& s, F fn) {
    uint64_t f = 0, r = 0;
    int valid = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const int b = baseCode(s[i]);
        if (b < 0) { valid = 0; f = r = 0; continue; }
        f = ((f << 2) | static_cast<uint64_t>(b)) & kKmerMask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - b) << kTopShift);
        if (++valid >= kAnchorK) fn(f <= r ? f : r, i + 1 - static_cast<size_t>(kAnchorK), f <= r ? 0 : 1);
    }
}

const std::unordered_set<uint64_t>& phixSet() {
    static const std::unordered_set<uint64_t> kSet = [] {
        std::unordered_set<uint64_t> s;
        const std::string& p = phix174();
        const std::string circ = p + p.substr(0, static_cast<size_t>(kAnchorK - 1));
        forEach31(circ, [&](uint64_t c, size_t, int) { s.insert(c); });
        return s;
    }();
    return kSet;
}

}  // namespace

double phixKmerFraction(const std::string& s) {
    const auto& set = phixSet();
    size_t n = 0, hit = 0;
    forEach31(s, [&](uint64_t c, size_t, int) {
        ++n;
        if (set.count(c)) ++hit;
    });
    return n ? static_cast<double>(hit) / static_cast<double>(n) : 0.0;
}

// ---- R3 junction verification -------------------------------------------------------------------
namespace {

struct Placed {
    uint32_t rec = UINT32_MAX;
    int32_t pos = 0;
    uint8_t orient = 0;
    bool ok() const { return rec != UINT32_MAX; }
};

// A k-mer present more than kMaxOcc times is ignored (it says nothing about where a read belongs).
constexpr int64_t kMaxOcc = 16;

uint64_t mix64(uint64_t x) {   // splitmix64 finaliser: a fixed pseudo-random choice per read
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// Placement by k-mer votes: up to 12 probes, each voting for every occurrence of its k-mer; the
// (record, start, strand) placements with the most votes (at least 2) are returned, at most
// kMaxTies of them. One placement = a unique placement; several = a read inside sequence the
// records share, which an aligner places on one copy at random (MAPQ 0) and so does the caller.
constexpr size_t kMaxTies = 8;
std::vector<Placed> placeCandidates(const SequenceStore& reads, size_t r, const WordPlaces& ix) {
    std::vector<Placed> out;
    const uint32_t len = reads.length(r);
    if (len < static_cast<uint32_t>(kAnchorK)) return out;
    struct Vote { uint32_t rec; int32_t pos; uint8_t orient; int count; };
    std::vector<Vote> votes;
    const uint32_t span = len - static_cast<uint32_t>(kAnchorK) + 1;
    const uint32_t probes = std::min<uint32_t>(12, span);
    const uint32_t step = std::max<uint32_t>(1, span / probes);
    for (uint32_t rp = 0; rp + static_cast<uint32_t>(kAnchorK) <= len; rp += step) {
        uint64_t f = 0, rc = 0;
        for (int q = 0; q < kAnchorK; ++q) {
            const int b = reads.rawBaseAt(r, rp + static_cast<uint32_t>(q));
            WordPlaces::push(f, rc, b, kAnchorK);
        }
        const bool fwdCanon = f <= rc;
        const auto rg = ix.find(fwdCanon ? f : rc);
        if (rg.second - rg.first > kMaxOcc) continue;
        for (WordPlaces::At x = rg.first; x != rg.second; ++x) {
            const uint64_t v = *x;
            const uint32_t rec = static_cast<uint32_t>(v >> 33);
            const int up = static_cast<int>((v >> 1) & 0xFFFFFFFFULL);
            const int orient = (fwdCanon ? 0 : 1) ^ static_cast<int>(v & 1);
            const int32_t start = orient == 0 ? up - static_cast<int>(rp)
                                              : up - static_cast<int>(len - rp - static_cast<uint32_t>(kAnchorK));
            bool found = false;
            for (Vote& w : votes)
                if (w.rec == rec && w.pos == start && w.orient == orient) { ++w.count; found = true; break; }
            if (!found) votes.push_back({rec, start, static_cast<uint8_t>(orient), 1});
        }
    }
    int bv = 0;
    for (const Vote& w : votes) bv = std::max(bv, w.count);
    if (bv < 2) return out;
    for (const Vote& w : votes) {
        if (w.count != bv) continue;
        Placed p;
        p.rec = w.rec;
        p.pos = w.pos;
        p.orient = w.orient;
        out.push_back(p);
        if (out.size() >= kMaxTies) break;
    }
    return out;
}

// One placement per read. A read with tied placements goes where its mate makes a proper pair
// (same record, opposite strands, within 5 kb) when it can, else to a fixed pseudo-random one.
void placeAll(const SequenceStore& reads, const WordPlaces& ix, int threads, std::vector<Placed>& placed,
              size_t& nplacedOut) {
    const size_t n = reads.size();
    placed.assign(n, Placed());
    const size_t paired = reads.pairedReads();
    std::atomic<size_t> next{0}, nplaced{0};
    auto proper = [](const Placed& a, const Placed& b) {
        return a.rec == b.rec && a.orient != b.orient && std::labs(static_cast<long>(a.pos) - b.pos) <= 5000;
    };
    auto worker = [&]() {
        size_t local = 0;
        while (true) {
            const size_t b0 = next.fetch_add(4096);
            if (b0 >= n) break;
            const size_t e0 = std::min(n, b0 + 4096);
            for (size_t r = b0; r < e0; ++r) {
                if (r < paired && (r & 1)) continue;          // handled with its first mate
                if (r < paired) {
                    const std::vector<Placed> A = placeCandidates(reads, r, ix);
                    const std::vector<Placed> B = placeCandidates(reads, r + 1, ix);
                    Placed pa, pb;
                    if (A.size() > 1 || B.size() > 1) {
                        std::vector<std::pair<size_t, size_t>> good;
                        for (size_t i = 0; i < A.size(); ++i)
                            for (size_t j = 0; j < B.size(); ++j)
                                if (proper(A[i], B[j])) good.emplace_back(i, j);
                        if (!good.empty()) {
                            const auto& g = good[mix64(r) % good.size()];
                            pa = A[g.first];
                            pb = B[g.second];
                        } else {
                            if (!A.empty()) pa = A[mix64(r) % A.size()];
                            if (!B.empty()) pb = B[mix64(r + 1) % B.size()];
                        }
                    } else {
                        if (!A.empty()) pa = A[0];
                        if (!B.empty()) pb = B[0];
                    }
                    placed[r] = pa;
                    placed[r + 1] = pb;
                    local += (pa.ok() ? 1 : 0) + (pb.ok() ? 1 : 0);
                } else {
                    const std::vector<Placed> A = placeCandidates(reads, r, ix);
                    if (!A.empty()) { placed[r] = A[mix64(r) % A.size()]; ++local; }
                }
            }
        }
        nplaced += local;
    };
    WorkerPool pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& t : pool) t.join();
    nplacedOut = nplaced.load();
}

// Gapless local alignment of a placed read against its record: match +2, mismatch -8 (the
// minimap2 short-read scores), an ambiguous record base -1, a base beyond the record's ends a
// mismatch. [a, b) is the best-scoring stretch of the read; the rest is "soft-clipped".
struct Aln { int a = 0, b = 0, score = 0; };
Aln alignGapless(const SequenceStore& reads, size_t r, const Placed& p, const std::string& rec) {
    const int len = static_cast<int>(reads.length(r));
    Aln best;
    int cur = 0, curStart = 0;
    best.score = 0;
    for (int i = 0; i < len; ++i) {
        const long rp = static_cast<long>(p.pos) + i;
        int sc;
        if (rp < 0 || rp >= static_cast<long>(rec.size())) {
            sc = -8;
        } else {
            const int rb = baseCode(rec[static_cast<size_t>(rp)]);
            const int qb = p.orient == 0 ? reads.rawBaseAt(r, static_cast<uint32_t>(i))
                                         : 3 - reads.rawBaseAt(r, static_cast<uint32_t>(len - 1 - i));
            sc = rb < 0 ? -1 : (rb == qb ? 2 : -8);
        }
        if (cur <= 0) { cur = 0; curStart = i; }
        cur += sc;
        if (cur > best.score) { best.score = cur; best.a = curStart; best.b = i + 1; }
    }
    return best;
}

constexpr int kMinAlnScore = 40;   // minimap2 -x sr minimal peak DP score (-s40)

// ---- circle against linear end (circle_lr.h) -----------------------------------------------------
constexpr double kThrough = kMinClip * 1.3862943611198906;   // 5 unrelated bases: ln 4 each
constexpr size_t kSiteStep = 500;     // about one fragment: neighbouring sites share few fragments
constexpr int kStartSlack = 4;        // a read voted onto the far side of an indel starts a few bases off

template <class F>
void parallelFor(size_t n, int threads, F fn) {
    std::atomic<size_t> next{0};
    WorkerPool pool;
    for (int t = 0; t < std::max(1, threads); ++t)
        pool.emplace_back([&]() { for (size_t i = next++; i < n; i = next++) fn(i); });
    for (auto& t : pool) t.join();
}

std::vector<uint8_t> orientedRead(const SequenceStore& reads, size_t r, uint8_t orient) {
    const uint32_t len = reads.length(r);
    std::vector<uint8_t> q(len);
    for (uint32_t i = 0; i < len; ++i)
        q[i] = static_cast<uint8_t>(orient == 0 ? reads.rawBaseAt(r, i) : 3 - reads.rawBaseAt(r, len - 1 - i));
    return q;
}

// The placed reads of every record in order of position.
struct Pileup {
    std::vector<size_t> order, begin;
    const std::vector<Placed>* placed = nullptr;
    void build(const std::vector<Placed>& p, size_t records, int threads) {
        placed = &p;
        begin.assign(records + 1, 0);
        for (const Placed& x : p) if (x.ok()) ++begin[x.rec + 1];
        for (size_t i = 0; i < records; ++i) begin[i + 1] += begin[i];
        order.resize(begin[records]);
        std::vector<size_t> at(begin.begin(), begin.end() - 1);
        for (size_t r = 0; r < p.size(); ++r) if (p[r].ok()) order[at[p[r].rec]++] = r;
        secondlayer::parallel(records, threads, [&](size_t i) {
            ::steady::sort(order.begin() + static_cast<long>(begin[i]), order.begin() + static_cast<long>(begin[i + 1]),
                      [&](size_t a, size_t b) { return p[a].pos != p[b].pos ? p[a].pos < p[b].pos : a < b; });
        });
    }
    // fn(read) for the reads of `rec` that start in [lo, hi)
    template <class F>
    void each(size_t rec, long lo, long hi, F fn) const {
        const auto e = order.begin() + static_cast<long>(begin[rec + 1]);
        auto it = std::lower_bound(order.begin() + static_cast<long>(begin[rec]), e, lo,
                                   [&](size_t r, long v) { return (*placed)[r].pos < v; });
        for (; it != e && (*placed)[*it].pos < hi; ++it) fn(*it);
    }
};

struct Library {
    const SequenceStore* reads;
    const std::vector<Placed>* placed;
    const Pileup* pile;
    int lo, med, hi;       // template window
    long flank;            // reference carried on each side of a site
};

// What the fragments say about one place of a record (a circle when `period` > 0).
struct SiteEvidence {
    std::vector<double> lr;                      // per fragment
    double through = 0, pairsThrough = 0, pairsOut = 0, pairsLost = 0;
};

SiteEvidence siteEvidence(const Library& lib, size_t rec, const std::string& seq, long X, long period, long recordEnd,
                          int band, const circlelr::ErrorModel& model, int threads) {
    const SequenceStore& reads = *lib.reads;
    const std::vector<Placed>& placed = *lib.placed;
    const long F = lib.flank, len = static_cast<long>(seq.size());
    std::string local(static_cast<size_t>(2 * F), 'N');
    for (long i = -F; i < F; ++i) {
        long at = X + i;
        if (period > 0) at = ((at % period) + period) % period;
        if (at >= 0 && at < len) local[static_cast<size_t>(i + F)] = seq[static_cast<size_t>(at)];
    }
    const circlelr::Ref ref = circlelr::makeRef(local, model), back = circlelr::reversed(ref);
    circlelr::ExitWindow w = circlelr::exitWindow(recordEnd);
    const long edgeLo = std::min(w.leftLo, w.rightLo) - kMinClip, edgeHi = std::max(w.leftHi, w.rightHi) + kMinClip;
    w.rightLo += F; w.rightHi += F; w.leftLo += F; w.leftHi += F;
    // start of a read relative to the site
    auto rel = [&](size_t r) {
        long x = placed[r].pos - X;
        if (period > 0) {
            const long mid = x + static_cast<long>(reads.length(r)) / 2 + period / 2;
            x += (((mid % period) + period) % period) - mid;
        }
        return x;
    };
    std::vector<size_t> near;
    const long reach = std::max<long>(lib.hi, F);
    if (period > 0) lib.pile->each(rec, -len, 2 * len, [&](size_t r) { if (std::labs(rel(r)) <= reach) near.push_back(r); });
    else lib.pile->each(rec, X - reach, X + reach, [&](size_t r) { near.push_back(r); });

    struct Said { size_t fragment; double lr; bool through, evaluated; };
    std::vector<Said> said(near.size());
    const size_t chunk = 64;
    parallelFor((near.size() + chunk - 1) / chunk, threads, [&](size_t c) {
        for (size_t i = c * chunk; i < std::min(near.size(), (c + 1) * chunk); ++i) {
            const size_t r = near[i];
            Said& s = said[i];
            s.fragment = reads.hasMate(r) ? (r & ~static_cast<size_t>(1)) : r;
            s.lr = 0;
            s.through = false;
            const long x = rel(r), n = static_cast<long>(reads.length(r));
            // Only a read that touches a place where a molecule could leave has anything to say.
            s.evaluated = x < edgeHi + kStartSlack && x + n > edgeLo - kStartSlack && x + F >= 0 && x + n <= F;
            if (!s.evaluated) continue;
            const circlelr::ReadEvidence v =
                circlelr::readEvidence(orientedRead(reads, r, placed[r].orient), ref, back, x + F, band, w, model);
            s.lr = v.exitLr(placed[r].orient == 0);
            s.through = v.crossLr() <= -kThrough;
        }
    });
    SiteEvidence e;
    // Pairs: both mates in line at the library's distance and across the site, or the partner somewhere else.
    std::vector<size_t> spanning;
    for (size_t r : near) {
        if (!reads.hasMate(r)) continue;
        const size_t m = reads.mateOf(r);
        const long x = rel(r), n = static_cast<long>(reads.length(r)), nm = static_cast<long>(reads.length(m));
        const bool fwd = placed[r].orient == 0;
        // a read facing the site from less than a median template away
        const bool faces = fwd ? (x <= edgeLo && x + lib.med >= edgeHi) : (x + n >= edgeHi && x + n - lib.med <= edgeLo);
        if (!placed[m].ok()) {
            if (faces) e.pairsLost += 1;
            continue;
        }
        bool inLine = false, close = false;   // close: in line, only longer or shorter than the window
        long t = 0;
        if (placed[m].rec == placed[r].rec && placed[m].orient != placed[r].orient) {
            t = fwd ? placed[m].pos + nm - placed[r].pos : placed[r].pos + n - placed[m].pos;
            if (period > 0) t = ((t % period) + period) % period;
            inLine = t >= lib.lo && t <= lib.hi;
            close = t > 0 && t <= 2 * lib.hi;
        }
        if (inLine) {
            if (fwd && x <= edgeLo && x + t >= edgeHi) spanning.push_back(r & ~static_cast<size_t>(1));
        } else if (!close) {
            if (faces) e.pairsOut += 1;   // the partner is on another record or far off
        }
    }
    e.pairsThrough = static_cast<double>(spanning.size());
    ::steady::sort(spanning.begin(), spanning.end());
    ::steady::sort(said.begin(), said.end(), [](const Said& a, const Said& b) { return a.fragment != b.fragment ? a.fragment < b.fragment : a.lr < b.lr; });
    std::vector<size_t> threaded;
    for (size_t i = 0; i < said.size();) {
        size_t j = i;
        double sum = 0;
        bool any = false, thr = false;
        for (; j < said.size() && said[j].fragment == said[i].fragment; ++j) {
            if (!said[j].evaluated) continue;
            any = true;
            sum += said[j].lr;
            thr = thr || said[j].through;
        }
        if (any) e.lr.push_back(sum);
        if (thr) threaded.push_back(said[i].fragment);
        i = j;
    }
    std::vector<size_t> both;
    std::set_union(threaded.begin(), threaded.end(), spanning.begin(), spanning.end(), std::back_inserter(both));
    e.through = static_cast<double>(both.size());
    return e;
}

// Reads across homopolymer runs of the library's contigs: how many bases of the run they show.
circlelr::SlipCounts countSlips(const Library& lib, const std::vector<const std::string*>& recs,
                                const std::vector<char>& use, int threads) {
    constexpr long kLeft = 10, kRight = 8;
    struct Run { size_t rec; long at; int len; };
    std::vector<std::vector<Run>> byLength(static_cast<size_t>(circlelr::kMaxRun) + 1);
    for (size_t c = 0; c < recs.size(); ++c) {
        if (!use[c]) continue;
        const std::string& s = *recs[c];
        for (size_t i = 0; i < s.size();) {
            size_t j = i + 1;
            while (j < s.size() && s[j] == s[i]) ++j;
            const long L = static_cast<long>(j - i);
            if (L >= 4 && L <= circlelr::kMaxRun && baseCode(s[i]) >= 0 && static_cast<long>(i) >= lib.hi &&
                static_cast<long>(j) + lib.hi <= static_cast<long>(s.size()))
                byLength[static_cast<size_t>(L)].push_back({c, static_cast<long>(i), static_cast<int>(L)});
            i = j;
        }
    }
    std::vector<Run> runs;
    for (const auto& v : byLength) runs.insert(runs.end(), v.begin(), v.end());
    std::vector<circlelr::SlipCounts> part(static_cast<size_t>(std::max(1, threads)));
    const size_t P = part.size();
    parallelFor(P, threads, [&](size_t p) {
        for (size_t x = p; x < runs.size(); x += P) {
            const Run& u = runs[x];
            const std::string& s = *recs[u.rec];
            const long maxRead = static_cast<long>(lib.reads->maxReadLength());
            lib.pile->each(u.rec, u.at - maxRead, u.at - kLeft + 4, [&](size_t r) {
                const Placed& pl = (*lib.placed)[r];
                const long n = static_cast<long>(lib.reads->length(r));
                if (pl.pos + n < u.at + u.len + kRight) return;
                auto base = [&](long i) {
                    return pl.orient == 0 ? lib.reads->rawBaseAt(r, static_cast<uint32_t>(i))
                                          : 3 - lib.reads->rawBaseAt(r, static_cast<uint32_t>(n - 1 - i));
                };
                static const int kShift[7] = {0, 1, -1, 2, -2, 3, -3};
                for (int d : kShift) {
                    long i = u.at - pl.pos + d;
                    if (i < kLeft || i >= n) continue;
                    bool ok = true;
                    for (long q = 1; ok && q <= kLeft; ++q) ok = base(i - q) == baseCode(s[static_cast<size_t>(u.at - q)]);
                    if (!ok) continue;
                    const int c = baseCode(s[static_cast<size_t>(u.at)]);
                    long seen = 0;
                    while (i < n && base(i) == c) { ++i; ++seen; }
                    if (i + kRight > n) return;
                    for (long q = 0; ok && q < kRight; ++q)
                        ok = base(i + q) == baseCode(s[static_cast<size_t>(u.at + u.len + q)]);
                    if (!ok) return;
                    const size_t L = static_cast<size_t>(u.len);
                    if (seen == u.len) part[p].same[L] += 1;
                    else (seen < u.len ? part[p].less : part[p].more)[L] += 1;
                    if (std::labs(seen - u.len) > 1) part[p].longer += 1;
                    return;
                }
            });
        }
    });
    circlelr::SlipCounts all;
    for (const auto& x : part) all.add(x);
    return all;
}

void circleLrTest(CircleLrRun& run, const VerifyBatch& batch, const std::vector<const std::string*>& recs,
                  const SequenceStore& reads, const std::vector<Placed>& placed, int k1, int lo, int med, int hi, int threads) {
    Pileup pile;
    pile.build(placed, recs.size(), threads);
    const long maxRead = static_cast<long>(reads.maxReadLength());
    Library lib{&reads, &placed, &pile, lo, med, hi, 2 * maxRead + k1 + 64};
    std::vector<char> use(recs.size(), 1);
    for (size_t c : batch.candRecord) use[c] = 0;

    // ---- the library: sites evenly spaced over the interiors of every other record ---------------
    struct Site { size_t rec; long at; };
    std::vector<Site> sites;
    const long margin = std::max<long>(hi, lib.flank);
    const size_t step = kSiteStep;
    size_t carry = step / 2;
    for (size_t c = 0; c < recs.size(); ++c) {
        if (!use[c] || static_cast<long>(recs[c]->size()) <= 2 * margin) continue;
        const size_t span = recs[c]->size() - static_cast<size_t>(2 * margin);
        for (; carry < span; carry += step) sites.push_back({c, margin + static_cast<long>(carry)});
        carry -= span;
    }
    // substitution rate, on the aligned stretch of the reads at those sites
    std::vector<std::pair<double, double>> sub(sites.size(), {0.0, 0.0});
    parallelFor(sites.size(), threads, [&](size_t i) {
        const std::string& s = *recs[sites[i].rec];
        pile.each(sites[i].rec, sites[i].at - maxRead, sites[i].at, [&](size_t r) {
            const Aln al = alignGapless(reads, r, placed[r], s);
            if (al.score < kMinAlnScore) return;
            const std::vector<uint8_t> q = orientedRead(reads, r, placed[r].orient);
            for (int x = al.a; x < al.b; ++x) {
                sub[i].first += 1;
                sub[i].second += baseCode(s[static_cast<size_t>(placed[r].pos + x)]) != q[static_cast<size_t>(x)] ? 1 : 0;
            }
        });
    });
    double bases = 0, wrong = 0;
    for (const auto& x : sub) { bases += x.first; wrong += x.second; }
    run.model.mismatch = std::min(0.05, (wrong + 0.002 * 1000) / (bases + 1000));
    run.slips = countSlips(lib, recs, use, threads);
    circlelr::fitSlips(run.slips, run.model);

    // Control sites have the geometry of a record that closes on itself: exits k-1 bases apart.
    std::vector<SiteEvidence> ctrl(sites.size());
    parallelFor(sites.size(), threads, [&](size_t i) {
        ctrl[i] = siteEvidence(lib, sites[i].rec, *recs[sites[i].rec], sites[i].at, 0, k1, kStartSlack, run.model, 1);
    });
    std::vector<std::vector<double>> readL, pairL, lostL, likely[3];
    for (auto& v : likely) v.resize(ctrl.size());
    parallelFor(ctrl.size(), threads, [&](size_t i) {
        const SiteEvidence& e = ctrl[i];
        if (!e.lr.empty()) likely[0][i] = circlelr::exitLikelihood(e.lr);
        if (e.pairsThrough + e.pairsOut > 0) likely[1][i] = circlelr::exitLikelihood(e.pairsThrough, e.pairsOut);
        if (e.pairsThrough + e.pairsOut + e.pairsLost > 0) likely[2][i] = circlelr::exitLikelihood(e.pairsThrough, e.pairsOut + e.pairsLost);
    });
    std::vector<double> depth;
    double num = 0, den = 0;
    for (size_t i = 0; i < ctrl.size(); ++i) {
        if (!likely[0][i].empty()) readL.push_back(std::move(likely[0][i]));
        if (!likely[1][i].empty()) pairL.push_back(std::move(likely[1][i]));
        if (!likely[2][i].empty()) lostL.push_back(std::move(likely[2][i]));
        depth.push_back(ctrl[i].through);
        if (i && sites[i].rec == sites[i - 1].rec) {
            const double a = ctrl[i - 1].through, b = ctrl[i].through, m = 0.5 * (a + b);
            num += 0.5 * (a - b) * (a - b) - m;
            den += m * m;
        }
    }
    run.reads = circlelr::fitBackground(readL, threads);
    run.pairs = circlelr::fitBackground(pairL, threads);
    run.pairsLost = circlelr::fitBackground(lostL, threads);
    run.cv2 = den > 0 ? std::max(0.0, num / den) : 0;
    ::steady::sort(depth.begin(), depth.end());
    run.shallow = depth.empty() ? 0 : std::max(1.0, depth[depth.size() / 20]);
    if (!run.reads.ready()) return;

    // ---- the candidates ----------------------------------------------------------------------------
    for (size_t c = 0; c < run.cand.size(); ++c) {
        CircleLrCandidate& cd = run.cand[c];
        if (cd.circles.empty()) continue;
        const size_t rec = batch.candRecord[c];
        const long T0 = static_cast<long>(cd.circles[0].size()), J = T0 - T0 / 2;
        long diff = 0;
        for (const std::string& q : cd.circles) diff = std::max(diff, std::labs(static_cast<long>(q.size()) - T0));
        if (diff > maxRead) continue;       // no read can tell these routes apart
        // which route: every read near the join against every route
        if (cd.circles.size() == 1) {
            cd.allele = circlelr::chooseAllele({{0.0}}, 0.5);
        } else {
            const long reach = maxRead + diff + k1;
            std::vector<size_t> near;
            for (size_t i = pile.begin[rec]; i < pile.begin[rec + 1]; ++i) {
                const size_t r = pile.order[i];
                const long x = placed[r].pos - J, n = static_cast<long>(reads.length(r));
                if (x < reach - maxRead && x + n > -reach + maxRead) near.push_back(r);
            }
            const size_t A = cd.circles.size();
            const long F = lib.flank + diff;
            std::vector<circlelr::Ref> refs;
            for (const std::string& q : cd.circles) {
                std::string local(static_cast<size_t>(2 * F), 'N');
                const long T = static_cast<long>(q.size());
                for (long i = -F; i < F; ++i) local[static_cast<size_t>(i + F)] = q[static_cast<size_t>(((i % T) + T) % T)];
                refs.push_back(circlelr::makeRef(local, run.model));
            }
            std::vector<std::vector<double>> per(near.size(), std::vector<double>(A, 0.0));
            parallelFor(near.size(), threads, [&](size_t i) {
                const size_t r = near[i];
                const std::vector<uint8_t> q = orientedRead(reads, r, placed[r].orient);
                for (size_t a = 0; a < A; ++a)
                    per[i][a] = circlelr::readProb(q, refs[a], placed[r].pos - J + F, kStartSlack + static_cast<int>(diff), 0, 0,
                                                   run.model).through;
            });
            std::vector<std::pair<size_t, size_t>> byFragment;
            for (size_t i = 0; i < near.size(); ++i)
                byFragment.emplace_back(reads.hasMate(near[i]) ? (near[i] & ~static_cast<size_t>(1)) : near[i], i);
            ::steady::sort(byFragment.begin(), byFragment.end());
            std::vector<std::vector<double>> logp;
            for (size_t i = 0; i < byFragment.size(); ++i) {
                if (i && byFragment[i].first == byFragment[i - 1].first) {
                    for (size_t a = 0; a < A; ++a) logp.back()[a] += per[byFragment[i].second][a];
                } else {
                    logp.push_back(per[byFragment[i].second]);
                }
            }
            cd.allele = circlelr::chooseAllele(logp, std::max(1e-3, run.reads.mean));
        }
        cd.tested = true;
        if (!cd.allele.decided) continue;   // two routes the reads do not tell apart: stays open
        const std::string& Q = cd.circles[cd.allele.best];
        const long T = static_cast<long>(Q.size()), end = static_cast<long>(cd.recordLen) - T;
        // The placements are on circles[0]; near the join, in the frame of the record's first base, the chosen
        // route differs from it by at most `diff`, which the start band covers.
        const int band = kStartSlack + static_cast<int>(std::labs(T - T0));
        const std::string rotated = Q.substr(static_cast<size_t>(T - J)) + Q.substr(0, static_cast<size_t>(T - J));
        const SiteEvidence at = siteEvidence(lib, rec, rotated, J, T, end, band, run.model, threads);
        // the same measurement elsewhere on the circle
        const long apart = std::max<long>(50, T0 / 40);
        const long clear = std::labs(end) + 2 * maxRead < T0 / 4 ? std::labs(end) + maxRead : std::labs(end) + 2 * kMinClip;
        double sum = 0, sq = 0;
        size_t own = 0;
        const std::string& R = *recs[rec];
        for (long X = 0; X + apart / 2 < T0; X += apart) {
            const long off = std::labs(X - J);
            if (std::min(off, T0 - off) < clear) continue;
            if (T0 >= 6 * maxRead && (X < maxRead || X + maxRead > T0)) continue;   // the cut of the placed string
            const double x = siteEvidence(lib, rec, R, X, T0, end, kStartSlack, run.model, threads).through;
            sum += x;
            sq += x * x;
            ++own;
        }
        cd.ownSites = own;
        cd.evidence.fragmentLr = at.lr;
        cd.evidence.through = at.through;
        cd.evidence.pairsThrough = at.pairsThrough;
        cd.evidence.pairsOut = at.pairsOut;
        cd.evidence.pairsLost = at.pairsLost;
        if (own < circlelr::kMinOwnSites || !(sum > 0)) { cd.tested = false; continue; }   // no expectation: today's rule
        const double n = static_cast<double>(own), mean = sum / n;
        const double ownCv2 = std::max(0.0, (sq / n - mean * mean - mean) / (mean * mean));
        cd.evidence.expected = mean;
        cd.evidence.cv2 = (n * ownCv2 + 8 * run.cv2) / (n + 8);
        cd.evidence.copies = mean / run.shallow;
        cd.verdict = circlelr::decide(cd.evidence, run.reads, run.pairs, run.pairsLost);
    }
}

}  // namespace

bool passJ(const JunctionStats& j, const VerifyThresholds& t) {
    return j.computed && j.spanReads >= t.minSpan && j.clipFrac <= t.maxClipFrac &&
           static_cast<double>(j.spanReads) >= t.minSpanCtrl * static_cast<double>(std::max<size_t>(1, j.ctrlSpan));
}

bool passX(const JunctionStats& j, const VerifyThresholds& t) {
    return j.computed && j.exitRatio <= t.maxExitRatio;
}

std::vector<JunctionStats> verifyJunctions(const VerifyBatch& batch, const SequenceStore& reads,
                                           int threads, VerifyRunStats& run, CircleLrRun* lr) {
    std::vector<JunctionStats> out(batch.candRecord.size());
    run = VerifyRunStats();
    if (!batch.records || batch.candRecord.empty() || reads.size() == 0) return out;
    const std::vector<std::string>& records = *batch.records;
    std::vector<const std::string*> recs(records.size());
    for (size_t i = 0; i < records.size(); ++i) recs[i] = &records[i];
    std::vector<int> candOf(records.size(), -1);
    for (size_t c = 0; c < batch.candRecord.size(); ++c) {
        recs[batch.candRecord[c]] = &batch.candCircle[c];
        candOf[batch.candRecord[c]] = static_cast<int>(c);
    }
    const WordPlaces ix(recs, kAnchorK, threads);
    run.indexKmers = ix.size();

    // ---- place every read --------------------------------------------------------------------
    const size_t n = reads.size();
    std::vector<Placed> placed;
    placeAll(reads, ix, threads, placed, run.readsPlaced);

    // ---- library window: FR template lengths on the longest record (junction_verify.py) -------
    size_t longest = 0;
    for (size_t i = 1; i < recs.size(); ++i)
        if (recs[i]->size() > recs[longest]->size()) longest = i;
    std::vector<int> tl;
    for (size_t r = 0; r + 1 < reads.pairedReads() && tl.size() < 200000; r += 2) {
        const Placed& x = placed[r];
        const Placed& y = placed[r + 1];
        if (!x.ok() || !y.ok() || x.rec != longest || y.rec != longest || x.orient == y.orient) continue;
        const Placed& f = x.orient == 0 ? x : y;
        const Placed& v = x.orient == 0 ? y : x;
        const int vlen = static_cast<int>(reads.length(x.orient == 0 ? r + 1 : r));
        if (f.pos > v.pos) continue;
        const int t = v.pos + vlen - f.pos;
        if (t > 0) tl.push_back(t);
    }
    int lo = 50, hi = 1000, typical = 300;
    if (!tl.empty()) {
        ::steady::sort(tl.begin(), tl.end());
        const int med = tl[tl.size() / 2];
        std::vector<int> kept;
        for (int t : tl) if (t <= 10 * med) kept.push_back(t);
        if (!kept.empty()) {
            lo = kept[static_cast<size_t>(static_cast<double>(kept.size()) * 0.005)];
            hi = kept[std::min(kept.size() - 1, static_cast<size_t>(static_cast<double>(kept.size()) * 0.995))];
            typical = kept[kept.size() / 2];
        }
        run.windowPairs = kept.size();
    }
    run.windowLo = lo;
    run.windowHi = hi;

    if (lr) circleLrTest(*lr, batch, recs, reads, placed, batch.k1, lo, typical, hi, threads);

    // ---- reads on each candidate circle ------------------------------------------------------
    std::vector<std::vector<size_t>> readsOf(batch.candRecord.size());
    for (size_t r = 0; r < n; ++r)
        if (placed[r].ok() && candOf[placed[r].rec] >= 0) readsOf[static_cast<size_t>(candOf[placed[r].rec])].push_back(r);

    secondlayer::parallel(batch.candRecord.size(), threads, [&](size_t c) {
        JunctionStats& js = out[c];
        const std::string& R = batch.candCircle[c];
        const long T = static_cast<long>(R.size());
        js.computed = true;
        js.circleLen = R.size();
        const long h = T / 2;
        const long J = T - h;
        const long C = T / 4;
        js.join = static_cast<size_t>(J);
        js.ctrl = static_cast<size_t>(C);
        const long A = kJoinAnchor;
        const uint32_t rec = static_cast<uint32_t>(batch.candRecord[c]);
        for (size_t r : readsOf[c]) {
            const Placed& p = placed[r];
            const Aln al = alignGapless(reads, r, p, R);
            if (al.score < kMinAlnScore) continue;
            const long len = static_cast<long>(reads.length(r));
            const long rs = static_cast<long>(p.pos) + al.a, re = static_cast<long>(p.pos) + al.b;
            const long leftClip = al.a, rightClip = len - al.b;
            for (int which = 0; which < 2; ++which) {
                const long X = which == 0 ? J : C;
                const bool clipped = (leftClip >= kMinClip && std::labs(rs - X) <= kClipWindow) ||
                                     (rightClip >= kMinClip && std::labs(re - X) <= kClipWindow);
                size_t& span = which == 0 ? js.spanReads : js.ctrlSpan;
                size_t& clip = which == 0 ? js.clipReads : js.ctrlClip;
                if (clipped) ++clip;
                else if (rs <= X - A && re >= X + A) ++span;
            }
            ++js.reads;
            const bool near = std::labs(rs - J) <= hi || std::labs(re - J) <= hi;
            if (near) ++js.nearJoin;
            if (reads.hasMate(r)) {
                const Placed& m = placed[reads.mateOf(r)];
                if (m.ok() && m.rec != rec) {
                    ++js.mateElsewhere;
                    if (near) ++js.exitsNearJoin;
                }
            }
        }
        js.clipFrac = (js.spanReads + js.clipReads)
                          ? static_cast<double>(js.clipReads) / static_cast<double>(js.spanReads + js.clipReads)
                          : 0.0;
        js.exitRatio = js.nearJoin ? static_cast<double>(js.exitsNearJoin) / static_cast<double>(js.nearJoin) : 0.0;
    });
    return out;
}

// ---- the record stage ---------------------------------------------------------------------------
namespace {

bool hasCircular(const std::string& tag) { return tag.find("_circular") != std::string::npos; }

// The piece's own gap-free walk, exactly as contigPathsV2 finds it (empty when none spells it).
std::vector<uint64_t> walkOfPiece(const EmitPiece& p, const std::vector<EmitPiece>& pieces,
                                  const std::vector<std::string>& scaffolds, const std::vector<GfaPath>& paths,
                                  const UnitigGraph& g) {
    const size_t s = p.scaffold;
    if (s >= paths.size() || s >= scaffolds.size() || paths[s].oriented.empty()) return {};
    size_t inScaffold = 0;
    for (const EmitPiece& q : pieces) inScaffold += q.scaffold == s ? 1 : 0;
    const std::vector<PathSegment> segs = pathSegments(paths[s], g);
    const std::vector<size_t> pieceOf = mapSegmentsToPieces(scaffolds[s], segs, g);
    if (pieceOf.empty() || pieceOf.back() + 1 != inScaffold) return {};
    size_t nSeg = 0, seg = 0;
    for (size_t x = 0; x < pieceOf.size(); ++x)
        if (pieceOf[x] == p.ordinal) { ++nSeg; seg = x; }
    if (nSeg != 1 || spellWalk(segs[seg].oriented, g) != p.seq) return {};
    return segs[seg].oriented;
}

void recordEdit(RecordStageResult& res, size_t piece, const char* feature, const std::string& op,
                size_t start, size_t end, size_t bases) {
    EditRow e;
    e.piece = piece;
    e.feature = feature;
    e.operation = op;
    e.start = start;
    e.end = end;
    e.bases = bases;
    res.edits.push_back(std::move(e));
}

// Applies `next` to piece i (sequence edit at the 3' end only) and records it.
void applySeqEdit(RecordStageIn& in, RecordStageResult& res, RecordRow& row, size_t i, const std::string& next,
                  const std::string& why) {
    EmitPiece& p = (*in.pieces)[i];
    const std::string prev = p.seq;
    if (next == prev) return;
    if (next.size() < prev.size() && prev.compare(0, next.size(), next) == 0) {
        const size_t cut = prev.size() - next.size();
        recordEdit(res, i, "R3", "trim_end:" + why, next.size(), prev.size(), cut);
        row.trimBp += cut;
        // The removed bases are a duplicate of the record's own start. Where the piece is not a
        // whole untrimmed scaffold the scaffold keeps them until it gives them up with the bases
        // the terminal trim removed (giveUpHeldTwice).
        p.cutBackSeq = prev.substr(next.size()) + p.cutBackSeq;
    } else if (next.size() > prev.size() && next.compare(0, prev.size(), prev) == 0) {
        const size_t add = next.size() - prev.size();
        recordEdit(res, i, "R3", "insert_end:" + why, prev.size(), prev.size(), add);
        row.insertBp += add;
    } else {
        recordEdit(res, i, "R3", "replace:" + why, 0, prev.size(), next.size());
    }
    p.seq = next;
}

std::string describeLibrary(const CircleLrRun& r) {
    char b[512];
    std::snprintf(b, sizeof b, "sites=%zu exit_bg=%.2g pair_sites=%zu pair_bg=%.2g lost_bg=%.2g cv2=%.3f shallow=%.0f mismatch=%.4f slips",
                  r.reads.sites, r.reads.mean, r.pairs.sites, r.pairs.mean, r.pairsLost.mean, r.cv2, r.shallow, r.model.mismatch);
    std::string s = b;
    for (size_t l = 6; l <= static_cast<size_t>(circlelr::kMaxRun); ++l) {
        std::snprintf(b, sizeof b, " %zu:%.4f/%.4f(%.0f)", l, r.model.del[l], r.model.ins[l],
                      r.slips.same[l] + r.slips.less[l] + r.slips.more[l]);
        s += b;
    }
    return s;
}

std::string describeCandidate(const CircleLrCandidate& c, const ClosureRoutes& rt) {
    if (!rt.closed) return std::string("no closed region: ") + rt.why;
    const circlelr::Verdict& v = c.verdict;
    const circlelr::Evidence& e = c.evidence;
    char b[512];
    std::snprintf(b, sizeof b,
                  "routes=%zu best=%s margin=%.1f majority=%.3f fragments=%zu through=%.0f expected=%.1f cv2=%.3f sites=%zu "
                  "pairs=%.0f/%.0f/%.0f q0=%.3f llr_exit=%.1f llr_pair=%.1f llr_lost=%.1f llr_through=%.1f tested=%d circular=%d",
                  rt.routes.size(), rt.routes[c.allele.best].name.c_str(), c.allele.margin, c.allele.majority,
                  e.fragmentLr.size(), e.through, e.expected, e.cv2, c.ownSites, e.pairsThrough, e.pairsOut, e.pairsLost, v.q0, v.exit,
                  v.pair, v.pairLost, v.throughLr, c.tested ? 1 : 0, c.circular() ? 1 : 0);
    return b;
}

}  // namespace

RecordStageResult applyRecordStage(RecordStageIn& in) {
    RecordStageResult res;
    std::vector<EmitPiece>& P = *in.pieces;
    std::vector<size_t> live;
    for (size_t i = 0; i < P.size(); ++i)
        if (!P[i].drop) live.push_back(i);
    res.rows.resize(live.size());
    for (size_t j = 0; j < live.size(); ++j) {
        RecordRow& row = res.rows[j];
        row.piece = live[j];
        row.oldTag = P[live[j]].tag;
        row.lenBefore = P[live[j]].seq.size();
        row.topology = hasCircular(row.oldTag) ? "circular" : "linear";
        row.verdict = "-";
        row.edit = "none";
    }
    // Snapshot for the scaffold propagation below: which pieces are whole, untrimmed scaffolds.
    std::vector<char> wholeScaffold(P.size(), 0);
    for (size_t i = 0; i < P.size(); ++i) {
        const EmitPiece& p = P[i];
        wholeScaffold[i] = p.piecesInScaffold == 1 && p.cutFrontSeq.empty() && p.cutBackSeq.empty() &&
                           p.scaffold < in.scaffolds->size() && (*in.scaffolds)[p.scaffold] == p.seq;
    }

    // ---- F5: phiX174 spike-in screen ---------------------------------------------------------
    if (in.cfg.spikein) {
        parallelFor(res.rows.size(), in.threads, [&](size_t i) { res.rows[i].phixFrac = phixKmerFraction(P[res.rows[i].piece].seq); });
        for (RecordRow& row : res.rows) {
            EmitPiece& p = P[row.piece];
            ++res.st.screened;
            if (p.seq.size() < static_cast<size_t>(kAnchorK) || row.phixFrac < kSpikeinMinFrac) continue;
            row.spikein = true;
            ++res.st.spikein;
            res.st.spikeinBp += p.seq.size();
            if (hasCircular(p.tag)) ++res.st.spikeinCircular;
            recordEdit(res, row.piece, "F5", "rename:" + p.tag + ">_spikein", 0, 0, 0);
            p.tag = "_spikein";
            row.topology = "linear";
            row.verdict = "spikein";
        }
    }

    // ---- R3: closure, verification, duplicate-free linear fallback ------------------------------
    if (in.cfg.circ != CircMode::Off && in.graph) {
        const UnitigGraph& g = *in.graph;
        VerifyBatch batch;
        std::vector<std::string> records;
        records.reserve(live.size());
        for (size_t i : live) records.push_back(P[i].seq);
        std::vector<size_t> candRows;
        const bool useLr = in.cfg.circleLr != 0 && in.cfg.circ == CircMode::Verify;
        CircleLrRun lr;
        std::vector<ClosureRoutes> routes;
        std::vector<std::vector<uint64_t>> walks;      // of every candidate; empty for a piece of a scaffold with gaps
        VerifyBatch lrBatch;
        lrBatch.k1 = std::max(1, g.k() - 1);
        for (size_t j = 0; j < res.rows.size(); ++j) {
            RecordRow& row = res.rows[j];
            const EmitPiece& p = P[row.piece];
            if (row.spikein || !hasCircular(p.tag)) continue;
            ClosureRoutes rt;
            walks.emplace_back();
            row.candidate = true;
            ++res.st.candidates;
            if (row.phixFrac < 0) row.phixFrac = phixKmerFraction(p.seq);
            if (p.piecesInScaffold > 1) {
                row.closure.mode = Closure::Gapped;
            } else {
                const std::vector<uint64_t> walk = walkOfPiece(p, P, *in.scaffolds, *in.scaffoldPaths, g);
                row.closure = closeWalk(p.seq, walk, g);
                if (in.cfg.ringProof) lookForTurns(row.closure, walk, g);
                if (useLr) rt = closureRoutes(p.seq, walk, g);
                walks.back() = walk;
            }
            // A closure the release already calls isolated stays a candidate route when the region has none.
            if (useLr && !rt.closed && row.closure.closed && row.closure.isolated == 1) {
                rt.routes = {ClosureRoutes::Route{row.closure.seq, closureName(row.closure.mode), 0, 0}};
                rt.closed = true;
            }
            ++res.st.byMode[static_cast<int>(row.closure.mode)];
            if (row.closure.isolated == 1) ++res.st.isolated;
            // The circle the reads are asked about: the graph closure, else the exact terminal
            // self-overlap removed, else the record as emitted (prep_jv_inputs.py).
            std::string T;
            if (row.closure.closed) {
                T = row.closure.seq;
            } else {
                const size_t ov = p.seq.size() >= 40 ? terminalSelfOverlap(p.seq) : 0;
                row.junction.selfOvTrimmed = ov;
                T = p.seq.substr(0, p.seq.size() - ov);
            }
            const size_t h = T.size() / 2;
            batch.candRecord.push_back(j);
            batch.candCircle.push_back(T.substr(h) + T.substr(0, h));
            candRows.push_back(j);
            if (useLr) {
                CircleLrCandidate cd;
                cd.recordLen = p.seq.size();
                for (const auto& r : rt.routes) cd.circles.push_back(r.circle);
                if (rt.closed) {
                    const std::string& c0 = rt.routes[0].circle;
                    lrBatch.candCircle.push_back(c0.substr(c0.size() / 2) + c0.substr(0, c0.size() / 2));
                } else {
                    lrBatch.candCircle.push_back(batch.candCircle.back());
                }
                lrBatch.candRecord.push_back(j);
                lr.cand.push_back(std::move(cd));
                routes.push_back(std::move(rt));
            }
        }
        batch.records = &records;
        if (!candRows.empty() && in.reads) {
            const std::vector<JunctionStats> js = verifyJunctions(batch, *in.reads, in.threads, res.st.verify);
            for (size_t c = 0; c < candRows.size(); ++c) {
                const size_t keepOv = res.rows[candRows[c]].junction.selfOvTrimmed;
                res.rows[candRows[c]].junction = js[c];
                res.rows[candRows[c]].junction.selfOvTrimmed = keepOv;
            }
        }
        // What the release's rule says, before the likelihood test replaces the statistics.
        std::vector<char> releaseSays(candRows.size(), 0);
        for (size_t c = 0; useLr && c < candRows.size(); ++c) {
            const RecordRow& row = res.rows[candRows[c]];
            releaseSays[c] = isClosure(row.closure.mode) && row.closure.closed && row.closure.isolated == 1 &&
                             passJ(row.junction, in.thresholds) && passX(row.junction, in.thresholds);
        }
        bool anyRoute = false;
        for (const ClosureRoutes& rt : routes) anyRoute = anyRoute || rt.closed;
        if (anyRoute && in.reads) {
            lrBatch.records = &records;
            VerifyRunStats ignored;
            const std::vector<JunctionStats> js = verifyJunctions(lrBatch, *in.reads, in.threads, ignored, &lr);
            res.circleLrLibrary = describeLibrary(lr);
            for (size_t c = 0; c < lr.cand.size(); ++c) {
                RecordRow& row = res.rows[candRows[c]];
                row.lr = describeCandidate(lr.cand[c], routes[c]);
                if (in.cfg.circleLr != 1 || !lr.cand[c].tested) continue;
                const size_t keepOv = row.junction.selfOvTrimmed;
                row.junction = js[c];
                row.junction.selfOvTrimmed = keepOv;
            }
        }
        for (size_t c = 0; c < candRows.size(); ++c) {
            RecordRow& row = res.rows[candRows[c]];
            EmitPiece& p = P[row.piece];
            const std::string before = p.seq;
            row.passG = isClosure(row.closure.mode) && row.closure.closed;
            row.passI = row.closure.isolated == 1;
            row.passJ = passJ(row.junction, in.thresholds);
            row.passX = passX(row.junction, in.thresholds);
            // The likelihood test decides where it could be calibrated; otherwise the rule above stands.
            if (in.cfg.circleLr == 1 && c < lr.cand.size() && lr.cand[c].tested) {
                const CircleLrCandidate& cd = lr.cand[c];
                row.passJ = cd.allele.decided && cd.verdict.readsOk;
                row.passX = cd.verdict.pairsOk;
                if (!cd.circular() && releaseSays[c] && !cd.verdict.against() &&
                    routes[c].routes[cd.allele.best].circle == row.closure.seq) {
                    row.passJ = row.passX = true;      // the test is silent: the release's answer stands
                    row.lr += " release_rule_stands";
                }
                if (cd.circular()) {
                    const ClosureRoutes::Route& rt = routes[c].routes[cd.allele.best];
                    row.passG = row.passI = true;
                    const bool another = rt.circle != row.closure.seq || !row.closure.closed;
                    if (another) {
                        row.closure.mode = rt.segments ? Closure::Via : Closure::Self;
                        row.closure.seq = rt.circle;
                        row.closure.viaSeg = rt.segments ? rt.name : "";
                        row.closure.viaLen = 0;
                        row.closure.viaDp = rt.depth;
                        row.closure.altDp.clear();
                        row.closure.interior = static_cast<long>(rt.circle.size()) - static_cast<long>(before.size());
                    }
                    row.closure.closed = true;
                    row.closure.isolated = 1;
                    // The turns were looked for in the circle that the graph closed, if it closed one: they are asked of the circle the reads chose.
                    if (another && in.cfg.ringProof && in.cfg.ringRoutes) {
                        const long before = row.closure.turn;
                        row.closure.turn = -1;
                        row.closure.turnAt.clear();
                        row.closure.neighbours.clear();
                        lookForTurns(row.closure, walks[c], g);
                        if (row.closure.turn != before)
                            fired::add(fired::RingProofRoutes, 1, "piece=" + std::to_string(row.piece) + " length=" + std::to_string(p.seq.size()) + " turn_before=" + std::to_string(before) + " turn=" + std::to_string(row.closure.turn));
                    }
                }
            }
            if (row.passJ) ++res.st.passJ;
            if (row.passX) ++res.st.passX;
            std::string next = before;
            std::string why;
            bool keepCircular = true;   // close mode keeps the release tag rule
            if (in.cfg.circ == CircMode::Verify) {
                const bool verified = row.passG && row.passI && row.passJ && row.passX;
                if (verified) {
                    ++res.st.verified;
                    next = row.closure.seq;
                    why = std::string("closure_") + closureName(row.closure.mode);
                    row.verdict = "verified";
                    row.edit = "closed";
                    if (in.ungroupVerified && dropGroup(p.tag) != p.tag) {
                        recordEdit(res, row.piece, "R3", "rename:" + p.tag + ">" + dropGroup(p.tag), 0, 0, 0);
                        p.tag = dropGroup(p.tag);
                    }
                } else {
                    keepCircular = false;
                    std::string failed;
                    if (!row.passG) failed += "G";
                    if (!row.passI) failed += failed.empty() ? "I" : ",I";
                    if (!row.passJ) failed += failed.empty() ? "J" : ",J";
                    if (!row.passX) failed += failed.empty() ? "X" : ",X";
                    row.verdict = "linear_fails_" + failed;
                    // D9: written linear and duplicate-free. The graph proves a self / repeat_end
                    // closure's removed bases are written twice; otherwise only an exact (k-1)
                    // terminal self-overlap of a ladder rung is the de Bruijn duplicate.
                    if (row.closure.closed &&
                        (row.closure.mode == Closure::Self || row.closure.mode == Closure::RepeatEnd)) {
                        next = row.closure.seq;
                        why = std::string("duplicate_") + closureName(row.closure.mode);
                        row.edit = "trimmed_duplicate";
                    }
                }
            } else {   // close: closure and duplicate removal, the release tag rule
                if (row.passG) {
                    next = row.closure.seq;
                    why = std::string("closure_") + closureName(row.closure.mode);
                    row.verdict = "closed";
                    row.edit = "closed";
                } else {
                    row.verdict = "no_closure";
                }
            }
            // A record written linear (verify, failed), or one the graph could not close (close),
            // keeps no exact (k-1) terminal self-overlap of any rung of the ladder (L-R3a): each is
            // the de Bruijn duplicate of the record's own start.
            const bool linearOut = in.cfg.circ == CircMode::Verify ? !keepCircular : !row.passG;
            if (linearOut) {
                for (size_t guard = 0; guard < in.ladder.size() + 1; ++guard) {
                    const size_t kov = kMinusOneSelfOverlap(next, in.ladder);
                    if (!kov) break;
                    next = next.substr(0, next.size() - kov);
                    row.kMinusOneTrim += kov;
                }
                if (row.kMinusOneTrim) {
                    why = why.empty() ? std::string("kminus1_self_overlap") : why + "+kminus1_self_overlap";
                    if (row.edit == "none") row.edit = "kminus1_trim";
                    ++res.st.kMinusOneTrims;
                }
            }
            applySeqEdit(in, res, row, row.piece, next, why);
            if (!keepCircular) {
                recordEdit(res, row.piece, "R3", "rename:" + p.tag + ">" + dropCircular(p.tag), 0, 0, 0);
                p.tag = dropCircular(p.tag);
                row.topology = "linear";
            } else {
                row.topology = "circular";
            }
            if (row.topology == "circular") ++res.st.writtenCircular; else ++res.st.writtenLinear;
            if (row.edit == "closed") ++res.st.closed;
            if (row.trimBp) { ++res.st.trimRecords; res.st.trimBp += row.trimBp; }
            if (row.insertBp) { ++res.st.insertRecords; res.st.insertBp += row.insertBp; }
        }
    }

    // ---- propagate to the scaffold records and their tags ---------------------------------------
    std::set<size_t> changed;
    for (RecordRow& row : res.rows) {
        EmitPiece& p = P[row.piece];
        row.lenAfter = p.seq.size();
        const size_t s = p.scaffold;
        if (s >= in.scaffolds->size()) continue;
        const bool seqChanged = row.lenAfter != row.lenBefore || row.edit != "none";
        const bool tagChanged = p.tag != row.oldTag;
        if (!seqChanged && !tagChanged) continue;
        if (wholeScaffold[row.piece]) {
            // A whole untrimmed scaffold is the record: the scaffold takes the record's bases.
            if ((*in.scaffolds)[s] != p.seq) {
                (*in.scaffolds)[s] = p.seq;
                p.cutBackSeq.clear();
                p.objBegin = 0;
                p.objEnd = p.seq.size();
            }
            if ((*in.scaffoldTags)[s] != p.tag) (*in.scaffoldTags)[s] = p.tag;
            changed.insert(s);
        } else if (tagChanged && hasCircular(row.oldTag) && !hasCircular(p.tag) &&
                   hasCircular((*in.scaffoldTags)[s])) {
            // A scaffold whose `_circular` claim did not survive verification is no claim either.
            (*in.scaffoldTags)[s] = dropCircular((*in.scaffoldTags)[s]);
            changed.insert(s);
        } else if (seqChanged) {
            changed.insert(s);   // only the AGP tiling of the trimmed bases changes
        }
    }
    // verify: a scaffold split at a gap carries the pair call's `_circular` in its scaffolds.fasta
    // name although none of its pieces does (the fix 25 split rule). Such a claim cannot be verified,
    // so under `verify` no record anywhere keeps an unverified `_circular`.
    if (in.cfg.circ == CircMode::Verify) {
        std::vector<size_t> pieceCount(in.scaffolds->size(), 0);
        for (const EmitPiece& p : P)
            if (p.scaffold < pieceCount.size()) ++pieceCount[p.scaffold];
        for (size_t s = 0; s < in.scaffolds->size(); ++s) {
            if (pieceCount[s] < 2 || !hasCircular((*in.scaffoldTags)[s])) continue;
            (*in.scaffoldTags)[s] = dropCircular((*in.scaffoldTags)[s]);
            ++res.st.scaffoldClaimsDropped;
            changed.insert(s);
        }
    }
    res.scaffoldsChanged.assign(changed.begin(), changed.end());
    return res;
}

// ---- side files ----------------------------------------------------------------------------------
namespace {

std::string fmtD(double v, const char* f = "%.4f") {
    char b[64];
    std::snprintf(b, sizeof b, f, v);
    return b;
}

std::string classOf(const std::string& tag) {
    std::string t = dropCircular(tag);
    if (!t.empty() && t[0] == '_') t.erase(0, 1);
    return t.empty() ? "-" : t;
}

}  // namespace

bool writeRepliconsTsv(const std::string& path, const RecordStageResult& r,
                       const std::vector<EmitPiece>& pieces, std::string& error) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) { error = "cannot write " + path; return false; }
    std::fprintf(f, "# TesserACT phase-2 replicons.tsv (EVAL_PLAN_P2 W1 R3/F5): one row per contigs.fasta record.\n"
                    "# topology=circular only for a record written with the `_circular` claim. candidate=1: the pair call\n"
                    "# tagged the record circular; closure/junction columns are the R3 evidence (G: graph closure,\n"
                    "# I: graph-isolated, J: reads span the closed join, X: exit ratio). '-' = not computed.\n");
    std::fprintf(f, "record\tlength\tclass\ttopology\tcandidate\tverdict\tedit\tlength_before\ttrim_bp\tinsert_bp\t"
                    "kminus1_trim_bp\tclosure\tclosed_len\tpath_n\tgraph_isolated\tout_last\tin_first\talts\tvia_seg\t"
                    "via_len\tvia_dp\talt_dp\tinterior\tvia_other_links\tcircle_len\tself_ov_trimmed\tspan_reads\t"
                    "clip_reads\tclip_frac\tctrl_span\tctrl_clip\treads\tmate_elsewhere\tnear_join\texits_near_join\t"
                    "exit_ratio\tpass_g\tpass_i\tpass_j\tpass_x\tphix_kmer_frac\tspikein\told_tag\n");
    for (const RecordRow& row : r.rows) {
        const EmitPiece& p = pieces[row.piece];
        const ClosureResult& c = row.closure;
        const JunctionStats& j = row.junction;
        const bool cand = row.candidate;
        auto num = [&](bool show, size_t v) { return show ? std::to_string(v) : std::string("-"); };
        std::fprintf(f, "%s\t%zu\t%s\t%s\t%d\t%s\t%s\t%zu\t%zu\t%zu\t%zu\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t"
                        "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%s\n",
                     p.name.c_str(), p.length(), row.spikein ? "spikein" : classOf(p.tag).c_str(),
                     row.topology.c_str(), cand ? 1 : 0, row.verdict.c_str(), row.edit.c_str(), row.lenBefore,
                     row.trimBp, row.insertBp, row.kMinusOneTrim,
                     cand ? closureName(c.mode) : "-",
                     cand && c.closed ? std::to_string(c.seq.size()).c_str() : "-",
                     num(cand, c.pathN).c_str(),
                     cand && c.isolated >= 0 ? std::to_string(c.isolated).c_str() : "-",
                     cand && c.outLast >= 0 ? std::to_string(c.outLast).c_str() : "-",
                     cand && c.inFirst >= 0 ? std::to_string(c.inFirst).c_str() : "-",
                     num(cand, c.alts).c_str(),
                     cand && !c.viaSeg.empty() ? c.viaSeg.c_str() : "-",
                     cand && !c.viaSeg.empty() ? std::to_string(c.viaLen).c_str() : "-",
                     cand && !c.viaSeg.empty() ? fmtD(c.viaDp).c_str() : "-",
                     cand && !c.altDp.empty() ? c.altDp.c_str() : "-",
                     cand && c.mode == Closure::Via ? std::to_string(c.interior).c_str() : "-",
                     cand && c.mode == Closure::Via ? std::to_string(c.viaOtherLinks).c_str() : "-",
                     num(cand && j.computed, j.circleLen).c_str(), num(cand, j.selfOvTrimmed).c_str(),
                     num(cand && j.computed, j.spanReads).c_str(), num(cand && j.computed, j.clipReads).c_str(),
                     cand && j.computed ? fmtD(j.clipFrac).c_str() : "-",
                     num(cand && j.computed, j.ctrlSpan).c_str(), num(cand && j.computed, j.ctrlClip).c_str(),
                     num(cand && j.computed, j.reads).c_str(), num(cand && j.computed, j.mateElsewhere).c_str(),
                     num(cand && j.computed, j.nearJoin).c_str(), num(cand && j.computed, j.exitsNearJoin).c_str(),
                     cand && j.computed ? fmtD(j.exitRatio).c_str() : "-",
                     cand ? (row.passG ? "1" : "0") : "-", cand ? (row.passI ? "1" : "0") : "-",
                     cand ? (row.passJ ? "1" : "0") : "-", cand ? (row.passX ? "1" : "0") : "-",
                     row.phixFrac >= 0 ? fmtD(row.phixFrac).c_str() : "-", row.spikein ? 1 : 0,
                     row.oldTag.empty() ? "-" : row.oldTag.c_str());
    }
    const bool ok = std::ferror(f) == 0;
    const bool closed = std::fclose(f) == 0;
    if (!ok || !closed) { error = "write failed on " + path; return false; }
    return true;
}

std::vector<std::string> formatEditRows(const RecordStageResult& r, const std::vector<EmitPiece>& pieces) {
    // EVAL_PLAN_P2 s5.2: record, feature, operation, start, end, bases. start/end are 0-based,
    // half-open, in the record as assembled before the edit; bases = bases removed or inserted.
    std::vector<std::string> rows;
    rows.reserve(r.edits.size());
    for (const EditRow& e : r.edits) {
        rows.push_back(pieces[e.piece].name + "\t" + e.feature + "\t" + e.operation + "\t" + std::to_string(e.start) +
                       "\t" + std::to_string(e.end) + "\t" + std::to_string(e.bases));
    }
    return rows;
}

bool writeEditLog(const std::string& path, const std::vector<std::string>& rows, std::string& error) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) { error = "cannot write " + path; return false; }
    std::fprintf(f, "record\tfeature\toperation\tstart\tend\tbases\n");
    for (const std::string& row : rows) std::fprintf(f, "%s\n", row.c_str());
    const bool ok = std::ferror(f) == 0;
    const bool closed = std::fclose(f) == 0;
    if (!ok || !closed) { error = "write failed on " + path; return false; }
    return true;
}

bool writeEditsTsv(const std::string& path, const RecordStageResult& r, const std::vector<EmitPiece>& pieces,
                   std::string& error) {
    return writeEditLog(path, formatEditRows(r, pieces), error);
}

// ---- counter lines and report.json ---------------------------------------------------------------
std::string formatLibGuardCounters(const LibGuardStats& s) {
    char b[512];
    std::snprintf(b, sizeof b,
                  "[p2-r2] enabled=%d evaluated=%d fired=%d reason=%d pairs=%zu same_unitig=%zu inward=%zu "
                  "outward=%zu dovetail=%zu same_strand=%zu fr_observations=%zu outward_frac=%.4f fr_fit=%.4f",
                  s.enabled ? 1 : 0, s.evaluated ? 1 : 0, s.fired ? 1 : 0, s.reason, s.pairs, s.sameUnitig, s.inward,
                  s.outward, s.dovetail, s.sameStrand, s.frObservations, s.outwardFrac, s.frFit);
    return b;
}

std::string formatCircCounters(const EmitConfig& c, const RecordStageStats& s) {
    char b[1024];
    std::snprintf(b, sizeof b,
                  "[p2-r3] enabled=%d mode=%d candidates=%zu closure_self=%zu closure_via=%zu closure_repeat_end=%zu "
                  "closure_none=%zu closure_nopath=%zu closure_ends_changed=%zu closure_gapped=%zu isolated=%zu "
                  "pass_j=%zu pass_x=%zu verified=%zu written_circular=%zu written_linear=%zu closed=%zu "
                  "trim_records=%zu trim_bp=%zu insert_records=%zu insert_bp=%zu kminus1_trims=%zu "
                  "scaffold_claims_dropped=%zu reads_placed=%zu window_hi=%d",
                  c.circ != CircMode::Off ? 1 : 0, static_cast<int>(c.circ), s.candidates,
                  s.byMode[static_cast<int>(Closure::Self)], s.byMode[static_cast<int>(Closure::Via)],
                  s.byMode[static_cast<int>(Closure::RepeatEnd)], s.byMode[static_cast<int>(Closure::None)],
                  s.byMode[static_cast<int>(Closure::NoPath)], s.byMode[static_cast<int>(Closure::EndsChanged)],
                  s.byMode[static_cast<int>(Closure::Gapped)], s.isolated, s.passJ, s.passX, s.verified,
                  s.writtenCircular, s.writtenLinear, s.closed, s.trimRecords, s.trimBp, s.insertRecords, s.insertBp,
                  s.kMinusOneTrims, s.scaffoldClaimsDropped, s.verify.readsPlaced, s.verify.windowHi);
    return b;
}

std::vector<std::string> formatCircleLr(const RecordStageResult& r, const std::vector<EmitPiece>& pieces) {
    std::vector<std::string> out;
    if (!r.circleLrLibrary.empty()) out.push_back("[circle-lr] library " + r.circleLrLibrary);
    for (const RecordRow& row : r.rows)
        if (!row.lr.empty()) out.push_back("[circle-lr] " + pieces[row.piece].name + " " + row.lr);
    return out;
}

std::string formatSpikeinCounters(const EmitConfig& c, const RecordStageStats& s) {
    char b[256];
    std::snprintf(b, sizeof b, "[p2-f5] enabled=%d screened=%zu spikein=%zu spikein_bp=%zu spikein_circular=%zu",
                  c.spikein ? 1 : 0, s.screened, s.spikein, s.spikeinBp, s.spikeinCircular);
    return b;
}

namespace {

std::string jstr(const std::string& v) {
    std::string o = "\"";
    for (char ch : v) {
        if (ch == '"' || ch == '\\') { o += '\\'; o += ch; }
        else if (static_cast<unsigned char>(ch) < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", ch); o += b; }
        else o += ch;
    }
    return o + "\"";
}

std::string jnum(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.6g", v);
    return b;
}

}  // namespace

std::string reportJson(const EmitConfig& c, const LibGuardStats& lg, const RecordStageResult* r,
                       const std::vector<EmitPiece>* pieces) {
    return "{\"enabled\": " + std::to_string(c.any() ? 1 : 0) + ", " + reportJsonMembers(c, lg, r, pieces) + "}";
}

std::string reportJsonMembers(const EmitConfig& c, const LibGuardStats& lg, const RecordStageResult* r,
                              const std::vector<EmitPiece>* pieces) {
    static const RecordStageResult kEmpty;
    const RecordStageResult& rr = r ? *r : kEmpty;
    const RecordStageStats& s = rr.st;
    std::string o;
    // R2
    o += "\"r2\": {\"enabled\": " + std::to_string(lg.enabled ? 1 : 0) +
         ", \"evaluated\": " + std::to_string(lg.evaluated ? 1 : 0) + ", \"fired\": " + std::to_string(lg.fired ? 1 : 0) +
         ", \"reason\": " + std::to_string(lg.reason) + ", \"pairs\": " + std::to_string(lg.pairs) +
         ", \"same_unitig\": " + std::to_string(lg.sameUnitig) + ", \"inward\": " + std::to_string(lg.inward) +
         ", \"outward\": " + std::to_string(lg.outward) + ", \"dovetail\": " + std::to_string(lg.dovetail) +
         ", \"same_strand\": " + std::to_string(lg.sameStrand) +
         ", \"fr_observations\": " + std::to_string(lg.frObservations) + ", \"outward_frac\": " + jnum(lg.outwardFrac) +
         ", \"fr_fit\": " + jnum(lg.frFit);
    if (lg.deepVisible > 0) {   // TESSERACT_DEEP_VISIBLE: what `pairs` and `fr_fit` were taken over
        o += ", \"deep_visible\": {\"mode\": " + std::to_string(lg.deepVisible) +
             ", \"input_pairs\": " + std::to_string(lg.inputPairs) + ", \"thinned_pairs\": " + std::to_string(lg.thinnedPairs) +
             ", \"visible_pairs\": " + std::to_string(lg.inputPairs - lg.thinnedPairs) + ", \"tail\": " + jnum(lg.visibleTail) +
             ", \"pairs_are\": " + jstr(lg.pairs != lg.inputPairs ? "visible" : "input") + "}";
    }
    if (lg.enabled) {
        o += ", \"verdict\": " + jstr(libguard::verdict(lg)) + ", \"max_outward_frac\": " + jnum(libguard::kMaxOutwardFrac) +
             ", \"min_fr_fit\": " + jnum(libguard::kMinFrFit);
    }
    o += "}";
    // R3
    const bool r3 = c.circ != CircMode::Off;
    o += ", \"r3\": {\"enabled\": " + std::to_string(r3 ? 1 : 0) + ", \"mode\": " + std::to_string(static_cast<int>(c.circ)) +
         ", \"candidates\": " + std::to_string(s.candidates) +
         ", \"closure_self\": " + std::to_string(s.byMode[static_cast<int>(Closure::Self)]) +
         ", \"closure_via\": " + std::to_string(s.byMode[static_cast<int>(Closure::Via)]) +
         ", \"closure_repeat_end\": " + std::to_string(s.byMode[static_cast<int>(Closure::RepeatEnd)]) +
         ", \"closure_none\": " + std::to_string(s.byMode[static_cast<int>(Closure::None)]) +
         ", \"closure_nopath\": " + std::to_string(s.byMode[static_cast<int>(Closure::NoPath)]) +
         ", \"closure_ends_changed\": " + std::to_string(s.byMode[static_cast<int>(Closure::EndsChanged)]) +
         ", \"closure_gapped\": " + std::to_string(s.byMode[static_cast<int>(Closure::Gapped)]) +
         ", \"isolated\": " + std::to_string(s.isolated) + ", \"pass_j\": " + std::to_string(s.passJ) +
         ", \"pass_x\": " + std::to_string(s.passX) + ", \"verified\": " + std::to_string(s.verified) +
         ", \"written_circular\": " + std::to_string(s.writtenCircular) +
         ", \"written_linear\": " + std::to_string(s.writtenLinear) + ", \"closed\": " + std::to_string(s.closed) +
         ", \"trim_records\": " + std::to_string(s.trimRecords) + ", \"trim_bp\": " + std::to_string(s.trimBp) +
         ", \"insert_records\": " + std::to_string(s.insertRecords) + ", \"insert_bp\": " + std::to_string(s.insertBp) +
         ", \"kminus1_trims\": " + std::to_string(s.kMinusOneTrims) +
         ", \"scaffold_claims_dropped\": " + std::to_string(s.scaffoldClaimsDropped) +
         ", \"reads_placed\": " + std::to_string(s.verify.readsPlaced);
    if (r3) {
        const VerifyThresholds t;
        o += ", \"mode_name\": " + jstr(circModeName(c.circ)) + ", \"window\": [" + std::to_string(s.verify.windowLo) +
             ", " + std::to_string(s.verify.windowHi) + "]" + ", \"thresholds\": {\"min_span\": " + std::to_string(t.minSpan) +
             ", \"min_span_ctrl\": " + jnum(t.minSpanCtrl) + ", \"max_clip_frac\": " + jnum(t.maxClipFrac) +
             ", \"max_exit_ratio\": " + jnum(t.maxExitRatio) + ", \"anchor_k\": " + std::to_string(kAnchorK) + "}";
        o += ", \"circles\": [";
        bool firstRow = true;
        for (const RecordRow& row : rr.rows) {
            if (!row.candidate || !pieces) continue;
            const EmitPiece& p = (*pieces)[row.piece];
            const JunctionStats& j = row.junction;
            o += firstRow ? "" : ", ";
            firstRow = false;
            o += "{\"record\": " + jstr(p.name) + ", \"topology\": " + jstr(row.topology) +
                 ", \"verdict\": " + jstr(row.verdict) + ", \"edit\": " + jstr(row.edit) +
                 ", \"closure\": " + jstr(closureName(row.closure.mode)) +
                 ", \"length_before\": " + std::to_string(row.lenBefore) + ", \"length\": " + std::to_string(row.lenAfter) +
                 ", \"trim_bp\": " + std::to_string(row.trimBp) + ", \"insert_bp\": " + std::to_string(row.insertBp) +
                 ", \"kminus1_trim_bp\": " + std::to_string(row.kMinusOneTrim) +
                 ", \"graph_isolated\": " + std::to_string(row.closure.isolated) +
                 ", \"alts\": " + std::to_string(row.closure.alts) +
                 ", \"circle_len\": " + std::to_string(j.circleLen) + ", \"span_reads\": " + std::to_string(j.spanReads) +
                 ", \"clip_reads\": " + std::to_string(j.clipReads) + ", \"clip_frac\": " + jnum(j.clipFrac) +
                 ", \"ctrl_span\": " + std::to_string(j.ctrlSpan) + ", \"near_join\": " + std::to_string(j.nearJoin) +
                 ", \"exits_near_join\": " + std::to_string(j.exitsNearJoin) + ", \"exit_ratio\": " + jnum(j.exitRatio) +
                 ", \"pass_g\": " + std::to_string(row.passG ? 1 : 0) + ", \"pass_i\": " + std::to_string(row.passI ? 1 : 0) +
                 ", \"pass_j\": " + std::to_string(row.passJ ? 1 : 0) + ", \"pass_x\": " + std::to_string(row.passX ? 1 : 0) +
                 ", \"phix_kmer_frac\": " + jnum(row.phixFrac) + "}";
        }
        o += "]";
    }
    o += "}";
    // F5
    o += ", \"f5\": {\"enabled\": " + std::to_string(c.spikein ? 1 : 0) + ", \"screened\": " + std::to_string(s.screened) +
         ", \"spikein\": " + std::to_string(s.spikein) + ", \"spikein_bp\": " + std::to_string(s.spikeinBp) +
         ", \"spikein_circular\": " + std::to_string(s.spikeinCircular);
    if (c.spikein) {
        o += ", \"set\": \"phiX174 NC_001422.1\", \"min_kmer_frac\": " + jnum(kSpikeinMinFrac) + ", \"records\": [";
        bool firstRow = true;
        for (const RecordRow& row : rr.rows) {
            if (!row.spikein || !pieces) continue;
            o += (firstRow ? "" : ", ") + jstr((*pieces)[row.piece].name);
            firstRow = false;
        }
        o += "]";
    }
    o += "}";
    return o;
}

}  // namespace p2
}  // namespace ts
