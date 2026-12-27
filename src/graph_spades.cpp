// TesserACT v1.8, package WP-G part A: the SPAdes graph ports of
// the port specification sections 5.1-5.8.
//
//   flag (src/v18_flags.h, all default off)     what it switches                     here
//   TESSERACT_SPADES_EC_ORDER        5.1   connections in ascending coverage     removeErroneousConnectionsOrdered
//   TESSERACT_SPADES_BULGE_RATIO     5.2   relative bulge rule, any junction     removeBulgesSpades
//   TESSERACT_SPADES_TIP_TOPOLOGY    5.3   a tip may hang off several trunks     removeTipsSpades(anyTrunks)
//   TESSERACT_SPADES_TIP_REQUEUE     5.4   shortest first, compress, re-queue    removeTipsSpades(requeue)
//   TESSERACT_SPADES_SCHEDULE        5.5   10 ramped iterations, then to quiet   simplifyRun (graph.cpp)
//   TESSERACT_SPADES_ISOLATED_FINAL  5.6   isolated unitigs once, by length      removeIsolatedFinal
//   TESSERACT_SPADES_CLEANUP         5.7   tips and bubbles after gap closing    simplifyAfterGapClose
//   TESSERACT_SPADES_UNITS           5.8   length bounds in k-mers               spadesLengthBound
//
// Only algorithms, conditions and parameter values come from SPAdes; no SPAdes code text is
// reproduced here.
//
// THE SHARED MACHINERY ("delete, compress the neighbourhood, re-queue"). SPAdes removes edges in
// a priority order, re-tests an edge when its turn comes, and compresses the two end vertices
// of every removal at once, so that the edge a removal exposes is judged in the same run and
// against the merged neighbourhood. In TesserACT terms:
//
//   - WorkQueue: a min-heap of (key, unitig id). The key is fixed when the unitig is pushed;
//     ties go to the lower id, so the order is a pure function of the graph.
//   - a unitig taken from the queue is skipped if it has been deleted and is otherwise judged
//     against the full rule on the graph as it stands;
//   - removeAndCompress(u): deleteNode(u), then mergeInto(v, ve) on every end (v, ve) u was
//     attached to, repeated until it refuses. v keeps its id. Only those ends changed degree,
//     so every pair of ends that the deletion made mergeable is found there;
//   - a unitig that absorbed a neighbour is a new unitig under an old id: what was queued for
//     it is void (a stamp per unitig says so) and it is pushed again, with its new key, if it
//     still qualifies. That is SPAdes' "the merged edge enters the queue";
//   - removeDeleted() renumbers the graph, so it runs once, when the pass is over.
//
// Every pass opens with a scan of the whole graph. SPAdes scans on a "primary launch" only and
// otherwise works from what its queue collected; because unitig ids here do not survive the
// compaction between two passes, a queue cannot be carried over, and a scan per pass tests a
// superset of what SPAdes' carried queue holds.
//
// NO DEAD END IS CREATED. Each rule below removes a unitig only when every unitig it is
// attached to keeps another link (tips, connections) or is also attached to the alternative
// that stays (bulges). On a graph from build() the links around a junction form a complete
// block and "one link" would do; the test is made on every link so that it also holds after
// gap closing and on hand-made graphs.
#include "graph.h"
#include "dm_audit.h"
#include "ledger.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <set>
#include <queue>
#include <string>
#include <vector>

#include "ledger.h"
#include "selfcal.h"
#include "v18_flags.h"
#include "steady_sort.h"

namespace ts {

namespace {

struct QueueItem {
    double key;
    uint32_t node;
    uint32_t stamp;
};

struct QueueLater {
    bool operator()(const QueueItem& a, const QueueItem& b) const {
        if (a.key != b.key) return a.key > b.key;
        return a.node > b.node;
    }
};

class WorkQueue {
public:
    explicit WorkQueue(size_t nodeCount) : stamp_(nodeCount, 0), queued_(nodeCount, 0) {}

    // One live entry per unitig: a second push before the first is taken changes nothing.
    bool push(double key, uint32_t node) {
        if (queued_[node]) return false;
        queued_[node] = 1;
        heap_.push(QueueItem{key, node, stamp_[node]});
        return true;
    }
    // The unitig changed (it absorbed a neighbour): its queued entry describes a unitig that
    // no longer exists.
    void invalidate(uint32_t node) {
        ++stamp_[node];
        queued_[node] = 0;
    }
    // The entry with the smallest key that is still current. False when there is none.
    bool peek(QueueItem& out) {
        while (!heap_.empty()) {
            const QueueItem& top = heap_.top();
            if (top.stamp == stamp_[top.node]) {
                out = top;
                return true;
            }
            heap_.pop();   // void: the unitig was merged after this entry was pushed
        }
        return false;
    }
    // Takes the entry peek() returned.
    void pop() {
        queued_[heap_.top().node] = 0;
        heap_.pop();
    }

private:
    std::priority_queue<QueueItem, std::vector<QueueItem>, QueueLater> heap_;
    std::vector<uint32_t> stamp_;
    std::vector<char> queued_;
};

bool hasLink(const std::vector<Link>& links, const Link& l) {
    return std::find(links.begin(), links.end(), l) != links.end();
}

bool selfLinked(const Unitig& U, uint32_t u) {
    for (int e = 0; e < 2; ++e) {
        for (const Link& l : U.ends[e]) {
            if (l.to == u) return true;
        }
    }
    return false;
}

// The dead end of a unitig with exactly one, else -1.
int onlyDeadEnd(const Unitig& U) {
    if (U.ends[0].empty() && !U.ends[1].empty()) return 0;
    if (U.ends[1].empty() && !U.ends[0].empty()) return 1;
    return -1;
}

double quotient(double a, double b) { return b > 0 ? a / b : ledger::kNA; }

}  // namespace

// ---------------------------------------------------------------------------
// Bounds (5.8)
// ---------------------------------------------------------------------------

size_t UnitigGraph::spadesLengthBound(int k, int readLength, double coeff) {
    const int bigK = std::max(0, k - 1);
    const int rl = std::max(0, readLength);
    const double shorter = static_cast<double>(std::min(bigK, rl / 2));   // RL/2: integer division
    const double scaled = std::floor(shorter * coeff + 0.5);              // halves round up
    return static_cast<size_t>(std::max(scaled, static_cast<double>(rl)));
}

size_t UnitigGraph::spadesBulgeMaxKmers(int k) {
    const size_t bigK = static_cast<size_t>(std::max(0, k - 1));
    return std::max(3 * bigK, bigK + 100);
}

// ---------------------------------------------------------------------------
// Shared machinery
// ---------------------------------------------------------------------------

void UnitigGraph::removeAndCompress(uint32_t u, std::vector<uint32_t>& changed, size_t& merged) {
    std::vector<Link> around;
    around.reserve(nodes[u].ends[0].size() + nodes[u].ends[1].size());
    for (int e = 0; e < 2; ++e) {
        for (const Link& l : nodes[u].ends[e]) {
            if (l.to != u) around.push_back(l);
        }
    }
    deleteNode(u);
    for (const Link& end : around) {
        if (nodes[end.to].deleted) continue;   // absorbed by a merge a moment ago
        size_t here = 0;
        // The merged end is the absorbed unitig's far end, so the next round of the loop tests
        // the next junction along; it stops at the first one that still branches.
        while (mergeInto(end.to, end.toEnd)) ++here;
        if (here == 0) continue;
        merged += here;
        changed.push_back(end.to);
    }
}

void UnitigGraph::ledgerRow(const char* rule, uint32_t u, double competitorCov, double ratio,
                            const char* decision, const char* reason) const {
    if (!ledger::enabled()) return;
    const Unitig& U = nodes[u];
    std::string why;
    if (ledgerCleanup_) why = "cleanup:";
    why += reason;
    const uint64_t objKey = ledger::key::unitig(U.seq, k_);
    ledger::graph(k_, ledgerRound_, rule, static_cast<long long>(u),
                  static_cast<long long>(U.seq.size()), U.coverage, competitorCov, ratio,
                  ledgerDepth_, static_cast<int>(U.ends[0].size()),
                  static_cast<int>(U.ends[1].size()), decision, why, objKey);
    if (dmaudit::on()) dmAuditGraph(rule, u, competitorCov, ratio, decision, why, objKey);   // v1.8 SC: audit only
}

// ---------------------------------------------------------------------------
// Tips (5.3, 5.4)
// ---------------------------------------------------------------------------

size_t UnitigGraph::removeTipsSpades(size_t maxLen, double covRatio, size_t absLen,
                                     double absCovBound, bool anyTrunks, bool requeue,
                                     QueuedPassStats* stats) {
    QueuedPassStats ps;
    const size_t lenCap = std::max(maxLen, absLen);
    const bool absBranch = absLen > 0 && absCovBound > 0;
    selfcal::Rung* const sct = (sc_ && sc_->tips() && (!sc_->cfg().additive || sc_->errorsOn())) ? sc_ : nullptr;   // v1.8 SC (TESSERACT_STRAND_TIPS)
    if (sc_) sc_->setPass("removeTipsSpades");

    struct Verdict {
        std::string note;        // v1.8 SC: the strand verdict, for the ledger
        bool clip = false;
        bool relative = false;   // clipped by the relative rule (else by the absolute one)
        bool multiTrunk = false; // hangs on more than one unitig: only anyTrunks clips it
        double bestAlt = 0;      // strongest competitor
        double altRef = 0;       // what the relative rule compared against
    };
    // removeTips' two rules on the graph as it stands. With anyTrunks off the topology is
    // removeTips' too: exactly one link at the attached end, and every other unitig on that
    // junction a competitor.
    auto judge = [&](uint32_t u) {
        Verdict v;
        const Unitig& U = nodes[u];
        if (U.deleted || U.seq.size() > lenCap) return v;
        const int dead = onlyDeadEnd(U);
        if (dead < 0) return v;
        const std::vector<Link>& trunks = U.ends[1 - dead];
        if (!anyTrunks && trunks.size() != 1) return v;
        for (const Link& t : trunks) {
            if (t.to == u) return v;
        }
        double bestAlt = 0;
        uint32_t bestSib = trunks.empty() ? u : trunks[0].to;
        int bestSibEnd = trunks.empty() ? 0 : trunks[0].toEnd;   // v1.8 SC: its end facing the junction
        for (const Link& t : trunks) {
            size_t siblings = 0;
            for (const Link& sib : nodes[t.to].ends[t.toEnd]) {
                if (sib.to == u) continue;
                ++siblings;
                if (anyTrunks) {
                    // A sibling that is also a trunk leaves this junction and comes back to
                    // it: a self-loop. It makes the unitig a tip but does not compete with it.
                    bool loop = false;
                    for (const Link& other : trunks) {
                        if (other.to == sib.to) { loop = true; break; }
                    }
                    if (loop) continue;
                }
                if (nodes[sib.to].coverage > bestAlt || bestSib == t.to) { bestSib = sib.to; bestSibEnd = sib.toEnd; }
                bestAlt = std::max(bestAlt, nodes[sib.to].coverage);
            }
            // Nothing else leaves this trunk: the unitig is its continuation, not a tip, and
            // clipping it would leave the trunk a dead end.
            if (siblings == 0) return v;
        }
        v.multiTrunk = trunks.size() > 1;
        v.bestAlt = bestAlt;
        v.altRef = absBranch ? bestAlt + 1.0 : bestAlt;
        const bool absClip = absBranch && U.seq.size() <= absLen && U.coverage <= absCovBound;
        if (U.seq.size() <= maxLen && U.coverage < covRatio * v.altRef) {
            v.clip = true;
            v.relative = true;
        } else if (absClip) {
            v.clip = true;
        }
        if (sct && U.seq.size() <= maxLen && bestSib != u) {
            // v1.8 SC: a balanced tip is not cut by the coverage rule (above the floor); a one-strand tip may
            // go above the tip ratio, up to the cap. The absolute rule is left as it was.
            const bool relClip = v.clip && v.relative;
            const double tr = v.altRef > 0 ? U.coverage / v.altRef : 1e9;
            if ((relClip && tr > sct->cfg().floorRatio) || (!relClip && tr <= sct->tipCapNow())) {
                const std::vector<std::pair<uint32_t, int>> arm{{u, 0}};
                const std::vector<std::pair<uint32_t, int>> keptSteps{{bestSib, bestSibEnd}};
                const selfcal::Call call = sct->call(*this, arm, &keptSteps, sct->keptWindow());
                const char* why = "";
                const selfcal::Act act = sct->tipAct(call, tr, relClip, &why);
                if (act == selfcal::Act::Keep) {
                    v.clip = absClip;
                    v.relative = false;
                    if (absClip && sct->tip.strandKeep) --sct->tip.strandKeep;   // the absolute rule clips it anyway
                    if (!absClip) v.note = std::string(why) + " " + call.note();
                } else if (act == selfcal::Act::Clip) {
                    v.clip = true;
                    v.relative = true;
                    v.note = std::string(why) + " " + call.note();
                }
            }
        }
        return v;
    };
    auto record = [&](uint32_t u, const Verdict& v) {
        if (sc_ && sc_->dumping()) {   // debug dump (SC-9): every removed tip, whoever decided
            sc_->dumpRemoval(v.multiTrunk ? "tip_multitrunk" : "tip", nodes[u].seq, nodes[u].coverage, quotient(nodes[u].coverage, v.altRef),
                             !v.note.empty() && v.clip ? "strand:error_tip" : v.relative ? "base:cov<ratio*sibling" : "base:abs");
        }
        if (!ledger::enabled()) return;
        // "tip" is removeTips' own rule; a tip on several trunks exists only under 5.3.
        const char* rule = v.multiTrunk ? "tip_multitrunk" : "tip";
        if (!v.note.empty() && v.clip) {
            ledgerRow(rule, u, v.bestAlt, quotient(nodes[u].coverage, v.altRef), "remove", v.note.c_str());
        } else if (v.relative) {
            ledgerRow(rule, u, v.bestAlt, quotient(nodes[u].coverage, v.altRef), "remove",
                      absBranch ? "cov<ratio*(sibling+1)" : "cov<ratio*sibling");
        } else {
            ledgerRow(rule, u, v.bestAlt, ledger::kNA, "remove", "len<=abs_len&cov<=abs_bound");
        }
    };

    if (!requeue) {
        // removeTips' order: by index, or shortest first when the absolute rule is on. No
        // compression inside the pass; the caller compacts.
        std::vector<uint32_t> order;
        order.reserve(nodes.size());
        for (uint32_t u = 0; u < nodes.size(); ++u) {
            if (!nodes[u].deleted && nodes[u].seq.size() <= lenCap) order.push_back(u);
        }
        if (absBranch) {
            ::steady::sort(order.begin(), order.end(), [this](uint32_t a, uint32_t b) {
                return nodes[a].seq.size() < nodes[b].seq.size();
            });
        }
        ps.candidates = order.size();
        for (uint32_t u : order) {
            const Verdict v = judge(u);
            if (!v.clip) { ++ps.kept; continue; }
            record(u, v);
            deleteNode(u);
            ++ps.removed;
        }
        if (stats) *stats = ps;
        return ps.removed;
    }

    auto queueable = [&](uint32_t u) {
        const Unitig& U = nodes[u];
        return !U.deleted && U.seq.size() <= lenCap && onlyDeadEnd(U) >= 0;
    };
    WorkQueue queue(nodes.size());
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (queueable(u) && queue.push(static_cast<double>(nodes[u].seq.size()), u)) ++ps.candidates;
    }
    std::vector<uint32_t> changed;
    QueueItem item;
    while (queue.peek(item)) {
        queue.pop();
        const uint32_t u = item.node;
        if (nodes[u].deleted) continue;
        const Verdict v = judge(u);
        if (!v.clip) { ++ps.kept; continue; }
        record(u, v);
        changed.clear();
        removeAndCompress(u, changed, ps.merged);
        ++ps.removed;
        for (uint32_t m : changed) {
            if (nodes[m].deleted) continue;
            queue.invalidate(m);
            if (queueable(m) && queue.push(static_cast<double>(nodes[m].seq.size()), m)) ++ps.requeued;
        }
    }
    if (ps.removed || ps.merged) removeDeleted();
    if (stats) *stats = ps;
    return ps.removed;
}

// ---------------------------------------------------------------------------
// Bulges (5.2)
// ---------------------------------------------------------------------------

size_t UnitigGraph::removeBulgesSpades(double ratio, double minIdentity, QueuedPassStats* stats,
                                       const BulgeOptions& opt) {
    QueuedPassStats ps;
    if (!(ratio > 0) || k_ < 2) {
        if (stats) *stats = ps;
        return 0;
    }
    // v1.8 SC (TESSERACT_STRAND_BUBBLES): the arm's class decides the pop up to the error-class ratio.
    // Additive mode with the gate closed: the strand rule adds nothing and keeps nothing, so it is not consulted.
    selfcal::Rung* const sc = (sc_ && sc_->bubbles() && (!sc_->cfg().additive || sc_->errorsOn())) ? sc_ : nullptr;
    if (sc) sc->setPass("removeBulgesSpades");
    const double scanRatio = sc ? std::max(ratio, sc->errCapNow()) : ratio;
    const size_t K1 = static_cast<size_t>(k_ - 1);
    const size_t maxKmers = spadesBulgeMaxKmers(k_);
    const double maxCoverage = 1000.0;   // SPAdes max_coverage: an absolute cap on the removed side
    // Wide enough for the length window below, and for 5% of the longest bulge in edits.
    const int band = static_cast<int>(std::max<size_t>(8, (maxKmers + K1) / 10));

    auto kmersOf = [&](const Unitig& U) { return U.seq.size() > K1 ? U.seq.size() - K1 : 1; };

    // What SPAdes queues: short enough, not above the cap, and a sibling at both ends.
    auto candidate = [&](uint32_t u) {
        const Unitig& U = nodes[u];
        if (U.deleted || U.ends[0].empty() || U.ends[1].empty()) return false;
        if (kmersOf(U) > maxKmers || U.coverage > maxCoverage) return false;
        if (selfLinked(U, u)) return false;
        for (int e = 0; e < 2; ++e) {
            const Link& l = U.ends[e][0];
            bool sibling = false;
            for (const Link& s : nodes[l.to].ends[l.toEnd]) {
                if (s.to != u) { sibling = true; break; }
            }
            if (!sibling) return false;
        }
        return true;
    };

    // An alternative to B: one unitig, or (BULGE_PATHS) a path of unitigs. `steps` lists the
    // unitigs with the end each is entered through, from B's start junction to its end junction.
    struct Step {
        uint32_t node;
        int entry;
    };
    struct Alt {
        std::vector<Step> steps;
        double cov = 0;       // length-weighted mean coverage of the steps
        size_t kmers = 0;     // summed k-mers
    };
    std::vector<Alt> alts;
    auto makeAlt = [&](const std::vector<Step>& steps) {
        Alt a;
        a.steps = steps;
        double mass = 0;
        for (const Step& st : steps) {
            const size_t n = kmersOf(nodes[st.node]);
            a.kmers += n;
            mass += nodes[st.node].coverage * static_cast<double>(n);
        }
        a.cov = steps.size() == 1 ? nodes[steps[0].node].coverage
                                  : (a.kmers ? mass / static_cast<double>(a.kmers) : 0.0);
        return a;
    };
    // Every unitig that runs from B's start junction to B's end junction the same way round,
    // within the length window, best covered first.
    auto findAlternatives = [&](uint32_t u) {
        alts.clear();
        const Unitig& U = nodes[u];
        // B leaves a junction and comes back to the same one: there is no "other side".
        for (const Link& a : U.ends[0]) {
            if (hasLink(U.ends[1], a)) return;
        }
        const size_t nB = kmersOf(U);
        const size_t delta = std::max<size_t>(3, nB / 10);   // max(3, floor(0.1 * kmers(B)))
        const Link& first = U.ends[0][0];
        // Does `link` (a node entered at `entry`) hang on every unitig B hangs on at its start?
        auto hangsOnStart = [&](uint32_t node, int entry) {
            const Link aStart{node, static_cast<uint8_t>(entry)};
            for (const Link& t : U.ends[0]) {
                if (!hasLink(nodes[t.to].ends[t.toEnd], aStart)) return false;
            }
            return true;
        };
        // Does `node`, entered at `entry`, leave into every unitig B hangs on at its end?
        auto hangsOnEnd = [&](uint32_t node, int entry) {
            const Link aEnd{node, static_cast<uint8_t>(1 - entry)};
            for (const Link& t : U.ends[1]) {
                if (!hasLink(nodes[t.to].ends[t.toEnd], aEnd)) return false;
            }
            return true;
        };
        for (const Link& s : nodes[first.to].ends[first.toEnd]) {
            if (s.to == u) continue;
            const Unitig& A = nodes[s.to];
            if (A.deleted || selfLinked(A, s.to)) continue;
            const size_t nA = kmersOf(A);
            if ((nA > nB ? nA - nB : nB - nA) > delta) continue;
            // A must hang on every unitig B hangs on, at both ends: then removing B strands
            // nothing, whatever else those junctions carry.
            if (hangsOnStart(s.to, s.toEnd) && hangsOnEnd(s.to, s.toEnd)) {
                alts.push_back(makeAlt({Step{s.to, s.toEnd}}));
            }
        }
        if (opt.paths) {
            // v1.8 PORT 5.12: a simple path of unitigs between the same two junctions. Bounded
            // as SPAdes bounds it: 1000 unitigs in a path, 3000 search steps. No unitig twice,
            // none of B, none of the unitigs B hangs on, none self-linked.
            std::vector<Step> path;
            std::set<uint32_t> used;
            std::set<uint32_t> flanks;
            for (int e = 0; e < 2; ++e) {
                for (const Link& t : U.ends[e]) flanks.insert(t.to);
            }
            size_t steps = 0;
            size_t found = 0;
            std::function<void(uint32_t, int, size_t)> walk = [&](uint32_t node, int entry, size_t kmers) {
                if (++steps > 3000 || path.size() >= 1000 || found >= 64) return;
                path.push_back(Step{node, entry});
                used.insert(node);
                if (hangsOnEnd(node, entry)) {
                    if (path.size() >= 2 && (kmers > nB ? kmers - nB : nB - kmers) <= delta) {
                        alts.push_back(makeAlt(path));
                        ++found;
                    }
                }
                for (const Link& l : nodes[node].ends[1 - entry]) {
                    const uint32_t v = l.to;
                    if (v == u || used.count(v) || flanks.count(v) || nodes[v].deleted ||
                        selfLinked(nodes[v], v)) {
                        continue;
                    }
                    const size_t nv = kmersOf(nodes[v]);
                    if (kmers + nv > nB + delta) continue;
                    walk(v, l.toEnd, kmers + nv);
                }
                used.erase(node);
                path.pop_back();
            };
            for (const Link& s : nodes[first.to].ends[first.toEnd]) {
                if (s.to == u || nodes[s.to].deleted || selfLinked(nodes[s.to], s.to)) continue;
                if (flanks.count(s.to) || !hangsOnStart(s.to, s.toEnd)) continue;
                const size_t n1 = kmersOf(nodes[s.to]);
                if (n1 > nB + delta) continue;
                walk(s.to, s.toEnd, n1);
            }
        }
        ::steady::sort(alts.begin(), alts.end(), [](const Alt& a, const Alt& b) {
            if (a.cov != b.cov) return a.cov > b.cov;
            return a.steps.front().node < b.steps.front().node;
        });
    };
    auto altSeq = [&](const Alt& a) {
        std::string seq;
        for (const Step& st : a.steps) {
            const std::string piece = st.entry == 0 ? nodes[st.node].seq : reverseComplement(nodes[st.node].seq);
            if (seq.empty()) seq = piece;
            else seq += piece.substr(std::min(K1, piece.size()));
        }
        return seq;
    };

    struct Verdict {
        bool remove = false;
        bool hasAlt = false;
        double altCov = 0;        // the alternative that decided (or the best one, when kept)
        const char* reason = "";
        std::string note;         // v1.8 SC: the strand verdict, for the ledger
        Alt chosen;               // the alternative B is removed against
        bool guardBlocked = false;
    };
    auto judge = [&](uint32_t u) {
        Verdict v;
        if (!candidate(u)) return v;
        findAlternatives(u);
        const Unitig& U = nodes[u];
        for (const Alt& a : alts) {
            if (!v.hasAlt) {
                v.hasAlt = true;
                v.altCov = a.cov;
                v.reason = "cov>ratio*alt";
            }
            // Best covered first: once one fails the ratio, every later one does.
            if (!(a.cov > 0) || U.coverage > scanRatio * a.cov) break;
            const std::string as = altSeq(a);
            if (sequenceIdentity(U.seq, as, band) >= minIdentity) {
                if (sc) {
                    const double r = U.coverage / a.cov;
                    selfcal::Call call;
                    if (r > sc->cfg().floorRatio) {
                        const std::vector<std::pair<uint32_t, int>> arm{{u, 0}};
                        std::vector<std::pair<uint32_t, int>> keptSteps;
                        for (const Step& st : a.steps) keptSteps.emplace_back(st.node, st.entry);
                        call = sc->call(*this, arm, &keptSteps);
                    }
                    const selfcal::Verdict sv = sc->bubbleVerdict(call, r, false, r <= ratio);
                    v.note = std::string(sv.reason) + " " + call.note();
                    if (!sv.pop) {
                        v.altCov = a.cov;
                        v.reason = "veto:strand";
                        continue;
                    }
                }
                if (opt.guards) {
                    // v1.8 TESSERACT_BUBBLE_GUARDS (F7, R7): the ratio alone is the pop here.
                    BubbleGuardInput gi;
                    gi.loserCov = U.coverage;
                    gi.winnerCov = a.cov;
                    for (const Link& f : U.ends[0]) gi.srcFlanks.push_back(f.to);
                    for (const Link& f : U.ends[1]) gi.sinkFlanks.push_back(f.to);
                    gi.relativeOnly = true;
                    gi.ratio = ratio;
                    // graph-4: F7(a) is for the relative branch where the ratio alone decides
                    // (r_b >= 0.2); below it BUL.1 pops whatever the edit distance.
                    gi.needSingleEdit = U.coverage >= 0.2 * a.cov;
                    gi.singleEdit = withinOneEdit(U.seq, as);
                    const BubbleGuardVerdict gv = bubbleGuard(gi);
                    if (gv.block) {
                        v.altCov = a.cov;
                        v.reason = gv.reason;
                        v.guardBlocked = true;
                        continue;
                    }
                }
                v.remove = true;
                v.altCov = a.cov;
                v.reason = a.steps.size() > 1 ? "cov<=ratio*alt_path" : "cov<=ratio*alt";
                v.chosen = a;
                return v;
            }
            v.reason = "identity<min";
        }
        return v;
    };

    WorkQueue queue(nodes.size());
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (candidate(u) && queue.push(nodes[u].coverage, u)) ++ps.candidates;
    }
    std::vector<uint32_t> changed;
    QueueItem item;
    while (queue.peek(item)) {
        queue.pop();
        const uint32_t u = item.node;
        if (nodes[u].deleted) continue;
        const Verdict v = judge(u);
        if (!v.remove) {
            ++ps.kept;
            // A bulge with an alternative that the ratio or the identity guard kept: the row
            // that lets another ratio be costed from one run. Written for the weaker of the two
            // only; the stronger one is a candidate too, and is never the one in question.
            if (v.hasAlt && nodes[u].coverage <= v.altCov) {
                ledgerRow("spades_bulge", u, v.altCov, quotient(nodes[u].coverage, v.altCov), "keep",
                          v.reason);
            }
            continue;
        }
        ledgerRow("spades_bulge", u, v.altCov, quotient(nodes[u].coverage, v.altCov), "remove",
                  v.note.empty() ? v.reason : v.note.c_str());
        if (opt.project && v.chosen.kmers > 0) {
            // v1.8 PORT 5.13: the removed unitig's coverage mass moves to the kept path, so that
            // the total (coverage x k-mers) is the same before and after the pop.
            const double add = nodes[u].coverage * static_cast<double>(kmersOf(nodes[u])) /
                               static_cast<double>(v.chosen.kmers);
            for (const Step& st : v.chosen.steps) nodes[st.node].coverage += add;
        }
        changed.clear();
        removeAndCompress(u, changed, ps.merged);
        ++ps.removed;
        for (uint32_t m : changed) {
            if (nodes[m].deleted) continue;
            queue.invalidate(m);
            if (candidate(m) && queue.push(nodes[m].coverage, m)) ++ps.requeued;
        }
    }
    if (ps.removed || ps.merged) removeDeleted();
    if (stats) *stats = ps;
    return ps.removed;
}

// ---------------------------------------------------------------------------
// Erroneous connections (5.1)
// ---------------------------------------------------------------------------

size_t UnitigGraph::removeErroneousConnectionsOrdered(double bound, double fullBound, size_t maxLen,
                                                      double relRatio, QueuedPassStats* stats) {
    QueuedPassStats ps;
    const bool relative = relRatio > 0;
    // v1.8 SC (TESSERACT_STRAND_EC): only where the release has a relative rule.
    selfcal::Rung* const sce = (sc_ && sc_->ec() && (sc_->cfg().additive ? sc_->errorsOn() : relative)) ? sc_ : nullptr;
    if (sc_) sc_->setPass("removeErroneousConnectionsOrdered");

    struct Gate {
        bool open = false;
        double weakestBest = 0;   // the strongest sibling at the junction where that is weaker
        uint32_t weakestNode = 0; // v1.8 SC: that sibling
        int weakestEnd = 0;       // and its end facing the junction
    };
    // SPAdes' alternatives condition, on every link: each unitig this one hangs on keeps
    // another link once it is gone.
    auto gate = [&](uint32_t u) {
        Gate g;
        const Unitig& U = nodes[u];
        if (U.deleted || U.seq.size() > maxLen) return g;
        if (U.ends[0].empty() || U.ends[1].empty()) return g;   // not a connector
        double weakest = std::numeric_limits<double>::infinity();
        uint32_t weakestNode = u;
        int weakestEnd = 0;
        for (int e = 0; e < 2; ++e) {
            double best = 0.0;
            uint32_t bestNode = u;
            int bestEnd = 0;
            for (const Link& l : U.ends[e]) {
                if (l.to == u) return g;
                size_t others = 0;
                for (const Link& sib : nodes[l.to].ends[l.toEnd]) {
                    if (sib.to == u) continue;
                    ++others;
                    if (nodes[sib.to].coverage > best || bestNode == u) { bestNode = sib.to; bestEnd = sib.toEnd; }
                    best = std::max(best, nodes[sib.to].coverage);
                }
                if (others == 0) return g;   // only this unitig: cutting it orphans the neighbour
            }
            if (best < weakest) { weakestNode = bestNode; weakestEnd = bestEnd; }
            weakest = std::min(weakest, best);
        }
        g.open = true;
        g.weakestBest = weakest;
        g.weakestNode = weakestNode;
        g.weakestEnd = weakestEnd;
        return g;
    };
    auto candidate = [&](uint32_t u) {
        const Gate g = gate(u);
        if (!g.open) return false;
        if (relative || nodes[u].coverage <= fullBound) return true;
        // v1.8 SC: a one-strand connector may be cut above the bound, up to the cap
        return sce && g.weakestBest > 0 && nodes[u].coverage <= sce->ecCapNow() * g.weakestBest;
    };

    WorkQueue queue(nodes.size());
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (candidate(u) && queue.push(nodes[u].coverage, u)) ++ps.candidates;
    }
    std::vector<uint32_t> changed;
    QueueItem item;
    while (queue.peek(item)) {
        // The first key above this round's bound ends the pass; it and everything above it
        // stay queued. With the relative test on a better covered connector can still qualify,
        // so the queue is run out.
        if (!relative && !sce && item.key > bound) break;
        queue.pop();
        const uint32_t u = item.node;
        if (nodes[u].deleted) continue;
        const Gate g = gate(u);
        const double cov = nodes[u].coverage;
        const bool belowBound = cov <= bound;
        const bool belowSiblings = relative && cov < relRatio * g.weakestBest;
        std::string strandWhy;
        if (sce && g.open && g.weakestNode != u && g.weakestBest > 0 && std::isfinite(g.weakestBest)) {
            const bool releaseCut = belowBound || belowSiblings;
            const double cr = cov / g.weakestBest;
            if ((releaseCut && cr > sce->cfg().floorRatio) || (!releaseCut && cr <= sce->ecCapNow())) {
                const std::vector<std::pair<uint32_t, int>> arm{{u, 0}};
                const std::vector<std::pair<uint32_t, int>> keptSteps{{g.weakestNode, g.weakestEnd}};
                const selfcal::Call call = sce->call(*this, arm, &keptSteps, sce->keptWindow());
                const char* why = "";
                const selfcal::Act act = sce->connectorAct(call, cr, releaseCut, belowBound, &why);
                if (act == selfcal::Act::Keep) {
                    ++ps.kept;
                    ledgerRow("ec_strand", u, g.weakestBest, cr, "keep", (std::string(why) + " " + call.note()).c_str());
                    continue;
                }
                if (act == selfcal::Act::Clip) strandWhy = std::string(why) + " " + call.note();
            }
        }
        if (!g.open || (!belowBound && !belowSiblings && strandWhy.empty())) { ++ps.kept; continue; }
        if (sc_ && sc_->dumping()) {   // debug dump (SC-9): every removed connector, whoever decided
            sc_->dumpRemoval("connector", nodes[u].seq, cov, g.weakestBest > 0 && std::isfinite(g.weakestBest) ? cov / g.weakestBest : -1.0,
                             belowBound ? "base:cov<=bound" : strandWhy.empty() ? "base:cov<rel*weaker_junction_best" : "strand:error_connector");
        }
        ledgerRow(belowBound ? "ec_order" : (strandWhy.empty() ? "ec_order_relative" : "ec_strand"), u, g.weakestBest,
                  quotient(cov, g.weakestBest), "remove",
                  belowBound ? "cov<=bound" : (strandWhy.empty() ? "cov<rel*weaker_junction_best" : strandWhy.c_str()));
        changed.clear();
        removeAndCompress(u, changed, ps.merged);
        ++ps.removed;
        for (uint32_t m : changed) {
            if (nodes[m].deleted) continue;
            queue.invalidate(m);
            if (candidate(m) && queue.push(nodes[m].coverage, m)) ++ps.requeued;
        }
    }
    while (queue.peek(item)) {
        queue.pop();
        if (!nodes[item.node].deleted) ++ps.leftQueued;
    }
    if (ps.removed || ps.merged) removeDeleted();
    if (stats) *stats = ps;
    return ps.removed;
}

// ---------------------------------------------------------------------------
// After gap closing (5.6, 5.7)
// ---------------------------------------------------------------------------

double UnitigGraph::isolatedErrorBound(double meanCoverage, double errorThreshold) {
    return errorThreshold > 0 ? errorThreshold : std::max(3.0, 0.1 * meanCoverage);
}

size_t UnitigGraph::removeIsolatedFinal(int readLength, double covBound) {
    if (k_ < 1) return 0;
    const size_t K1 = static_cast<size_t>(k_ - 1);
    const size_t maxKmers = static_cast<size_t>(std::max(readLength, 150));
    size_t removed = 0;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        const Unitig& U = nodes[u];
        if (U.deleted) continue;
        if (!U.ends[0].empty() || !U.ends[1].empty()) continue;
        const size_t kmers = U.seq.size() > K1 ? U.seq.size() - K1 : 1;
        if (kmers > maxKmers) {
            if (!(covBound > 0 && U.coverage < covBound)) continue;
            ledgerRow("isolated_final", u, ledger::kNA, ledger::kNA, "remove", "isolated&cov<error_bound");
            deleteNode(u);
            ++removed;
            continue;
        }
        ledgerRow("isolated_final", u, ledger::kNA, ledger::kNA, "remove", "isolated&kmers<=max(RL,150)");
        deleteNode(u);
        ++removed;
    }
    if (removed) removeDeleted();
    return removed;
}

PostGapCloseStats UnitigGraph::simplifyAfterGapClose(double meanCoverage, int readLength,
                                                     bool verbose, double bubbleCoverageLimit,
                                                     double errorThreshold) {
    PostGapCloseStats out;
    const v18::GraphRules rules = v18::graphRules();
    if (!rules.spadesCleanup && !rules.spadesIsolatedFinal) return out;
    out.ran = true;
    if (rules.spadesCleanup) {
        std::vector<SimplifyRoundStats> passes;
        simplifyRun(meanCoverage, readLength, verbose, bubbleCoverageLimit, 0, &passes,
                    errorThreshold, true);
        out.cleanupPasses = static_cast<int>(passes.size());
        for (const SimplifyRoundStats& p : passes) {
            out.tipsRemoved += p.tipsRemoved;
            out.bubblesPopped += p.bubblesPopped;
            out.merged += p.merged;
        }
    }
    if (rules.spadesIsolatedFinal) {
        ledgerRound_ = 0;
        ledgerDepth_ = meanCoverage;
        ledgerReadLen_ = readLength;
        ledgerCleanup_ = false;
        out.isolatedRemoved = removeIsolatedFinal(readLength, isolatedErrorBound(meanCoverage, errorThreshold));
        ledgerDepth_ = -1.0;
    }
    if (verbose) {
        std::fprintf(stderr,
                     "  k=%-3d [spades_post_gapclose] cleanup=%d passes=%d tips=%zu bubbles=%zu "
                     "merged=%zu isolated_final=%d isolated=%zu\n",
                     k_, rules.spadesCleanup ? 1 : 0, out.cleanupPasses, out.tipsRemoved,
                     out.bubblesPopped, out.merged, rules.spadesIsolatedFinal ? 1 : 0,
                     out.isolatedRemoved);
    }
    return out;
}

}  // namespace ts
