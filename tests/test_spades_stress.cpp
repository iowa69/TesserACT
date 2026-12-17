// v1.8, package WP-G part A: randomized checks of the SPAdes-port graph rules on graphs made
// by UnitigGraph::build() (review/v18/spades/PORT_SPEC.md 5.1-5.8; src/graph_spades.cpp).
//
// The unit tests fix each rule's decision on a graph built for it. This one checks what must
// hold on ANY graph, over a few hundred de Bruijn graphs with repeats (junctions with several
// trunks and exits), planted errors (tips, bubbles, indel bubbles, chimeric connections,
// islands), uneven coverage and coverage gaps:
//
//   A. validity: after every pass validate() is clean and every link is an exact (k-1)
//      overlap of the two sequences it joins;
//   B. PLAN's invariant, "no removal increases the dead-end count": the bulge and connection
//      passes leave totalDeadEnds() unchanged and the tip pass lowers it by exactly the number
//      of tips it clipped (a hairpin link that compaction drops is the release behaviour and
//      is allowed for, one dead end each);
//   C. the queued passes leave nothing for compact() to merge and no deleted unitig behind;
//   D. removeTipsSpades without its two options is removeTips, decision for decision;
//   E. simplify() and simplifyAfterGapClose() with every subset of the eight flags leave a
//      valid graph, twice the same; with every flag unset or "0" the result is the release
//      result;
//   F. the ledger is report-only on every one of them.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "counter.h"
#include "graph.h"
#include "ledger.h"
#include "spades_graph_fixture.h"
#include "test_env.h"

using namespace ts;
using sgf::expect;
namespace fs = std::filesystem;

namespace {

struct Made {
    UnitigGraph g;
    int k = 21;
    int readLength = 100;
    double mean = 40.0;
};

// A genome with direct repeats (some diverged by a base), optionally inverted repeats, laid
// down at 40x in stretches that sometimes leave a gap, then errors on top.
Made make(unsigned seed, int k, bool inverted) {
    std::mt19937 rng(seed);
    auto rnd = [&](size_t n) {
        std::string s(n, 'A');
        for (char& c : s) c = "ACGT"[rng() & 3];
        return s;
    };
    auto pick = [&](size_t lo, size_t hi) { return lo + static_cast<size_t>(rng() % (hi - lo + 1)); };
    auto mutate = [&](std::string& s, size_t at) { s[at] = sgf::Builder::other(s[at], 1 + static_cast<int>(rng() % 3)); };

    std::string genome = rnd(pick(3000, 6000));
    const size_t nRepeats = pick(2, 5);
    for (size_t r = 0; r < nRepeats; ++r) {
        const size_t len = pick(static_cast<size_t>(k) + 5, 300);
        const std::string unit = genome.substr(pick(0, genome.size() - len), len);
        const size_t copies = pick(1, 3);
        for (size_t c = 0; c < copies; ++c) {
            std::string copy = unit;
            if (rng() % 3 == 0) mutate(copy, pick(0, len - 1));
            if (inverted && rng() % 2 == 0) copy = sgf::rc(copy);
            genome.replace(pick(0, genome.size() - len), len, copy);
        }
    }

    KmerTable solid;
    // The genome in stretches. Most continue the previous one; some restart 10..k-2 bases
    // back (a gap the gap closer can bridge) and some leave a real hole.
    size_t at = 0;
    while (at < genome.size()) {
        const size_t len = std::min(genome.size() - at, pick(300, 1500));
        sgf::addSeq(solid, genome.substr(at, len), k, static_cast<uint32_t>(pick(25, 60)));
        if (at + len >= genome.size()) break;
        const size_t kind = rng() % 6;
        if (kind == 0) at = at + len - pick(10, static_cast<size_t>(k) - 2);     // bridgeable gap
        else if (kind == 1) at = at + len + pick(1, 40);                          // hole
        else at = at + len - (static_cast<size_t>(k) - 1) - pick(0, 60);          // continuous
    }
    const size_t nErrors = pick(20, 60);
    for (size_t e = 0; e < nErrors; ++e) {
        const size_t len = pick(static_cast<size_t>(k) + 1, static_cast<size_t>(3 * k));
        const size_t pos = pick(0, genome.size() - len);
        std::string s = genome.substr(pos, len);
        const uint32_t count = static_cast<uint32_t>(pick(1, 14));
        switch (rng() % 6) {
            case 0:   // substitution anywhere: a bubble, or a tip when it is near an end
            case 1:
                mutate(s, pick(0, len - 1));
                break;
            case 2:   // a base dropped in the middle: a bubble one k-mer shorter
                s.erase(len / 2, 1);
                break;
            case 3:   // a chimera of two places
                s = s.substr(0, len / 2) + genome.substr(pick(0, genome.size() - len), len / 2 + 1);
                break;
            case 4:   // an island
                s = rnd(pick(static_cast<size_t>(k), 300));
                break;
            default:  // a branch that runs off into noise
                s = s.substr(0, len / 2) + rnd(pick(1, 150));
                break;
        }
        sgf::addSeq(solid, s, k, count);
    }
    // A few strong variants: a second allele at a third to the whole of the local depth.
    for (size_t v = 0, n = pick(0, 4); v < n; ++v) {
        const size_t len = pick(static_cast<size_t>(2 * k), static_cast<size_t>(4 * k));
        std::string s = genome.substr(pick(0, genome.size() - len), len);
        mutate(s, len / 2);
        sgf::addSeq(solid, s, k, static_cast<uint32_t>(pick(12, 45)));
    }

    Made m;
    m.k = k;
    m.g = UnitigGraph::build(solid, k, 1);
    m.g.compact();
    return m;
}

struct Before {
    size_t dead = 0, hairpins = 0;
    explicit Before(const UnitigGraph& g) : dead(g.totalDeadEnds()), hairpins(g.hairpinsDropped()) {}
    size_t dropped(const UnitigGraph& g) const { return g.hairpinsDropped() - hairpins; }
};

std::string tag(const char* what, unsigned seed, int k) {
    return std::string(what) + " (seed " + std::to_string(seed) + ", k " + std::to_string(k) + ")";
}

size_t gTipsClipped = 0, gBulges = 0, gConnections = 0, gMultiTrunk = 0, gRequeued = 0, gMerged = 0;

void passes(unsigned seed, int k, bool inverted) {
    const Made m = make(seed, k, inverted);
    expect(sgf::broken(m.g).empty(), tag("built graph is valid", seed, k) + ": " + sgf::broken(m.g));
    const size_t tipLen = 100, absLen = 210;
    const double absCov = 4.8;

    {   // D: without its options removeTipsSpades is removeTips
        for (int abs = 0; abs < 2; ++abs) {
            UnitigGraph a = m.g, b = m.g;
            const size_t ra = a.removeTips(tipLen, 1.0, abs ? absLen : 0, abs ? absCov : 0.0);
            QueuedPassStats st;
            const size_t rb = b.removeTipsSpades(tipLen, 1.0, abs ? absLen : 0, abs ? absCov : 0.0, false, false, &st);
            bool same = ra == rb && a.nodes.size() == b.nodes.size();
            for (size_t u = 0; same && u < a.nodes.size(); ++u) same = a.nodes[u].deleted == b.nodes[u].deleted;
            expect(same, tag("removeTipsSpades(no options) deletes exactly what removeTips deletes", seed, k));
        }
    }
    for (int mode = 0; mode < 3; ++mode) {   // tips: topology, requeue, both
        const bool anyTrunks = mode != 1, requeue = mode != 0;
        UnitigGraph g = m.g;
        const Before was(g);
        QueuedPassStats st;
        const size_t clipped = g.removeTipsSpades(tipLen, 1.0, absLen, absCov, anyTrunks, requeue, &st);
        if (!requeue) g.compact();
        const std::string bad = sgf::broken(g);
        expect(bad.empty(), tag("A tips", seed, k) + ": " + bad);
        expect(g.totalDeadEnds() + clipped <= was.dead + was.dropped(g) && g.totalDeadEnds() + clipped + was.dropped(g) >= was.dead,
               tag("B tips: dead ends fall by the number clipped", seed, k) + ": " + std::to_string(was.dead) + " -> " +
                   std::to_string(g.totalDeadEnds()) + ", clipped " + std::to_string(clipped));
        if (requeue) {
            expect(sgf::mergeablePairs(g) == 0 && g.liveCount() == g.nodes.size(), tag("C tips: compact, no deleted unitig left", seed, k));
            gRequeued += st.requeued;
            gMerged += st.merged;
        }
        if (mode == 0) {
            UnitigGraph plain = m.g;
            const size_t base = plain.removeTips(tipLen, 1.0, absLen, absCov);
            if (clipped > base) gMultiTrunk += clipped - base;
        }
        gTipsClipped += clipped;
    }
    for (double ratio : {0.2, 0.5, 1.0, 2.0}) {
        UnitigGraph g = m.g;
        const Before was(g);
        QueuedPassStats st;
        const size_t removed = g.removeBulgesSpades(ratio, 0.95, &st);
        const std::string bad = sgf::broken(g);
        expect(bad.empty(), tag("A bulges", seed, k) + ": " + bad);
        expect(g.totalDeadEnds() <= was.dead + was.dropped(g) && g.totalDeadEnds() + was.dropped(g) >= was.dead,
               tag("B bulges: dead ends unchanged", seed, k) + ": " + std::to_string(was.dead) + " -> " +
                   std::to_string(g.totalDeadEnds()));
        expect(sgf::mergeablePairs(g) == 0 && g.liveCount() == g.nodes.size(), tag("C bulges: compact, no deleted unitig left", seed, k));
        expect(st.removed == removed && st.candidates >= removed, tag("bulge counters agree", seed, k));
        gBulges += removed;
        gRequeued += st.requeued;
        // A lower ratio never removes more than a higher one on the first decision; over a
        // whole pass the order can differ, so only the totals over all graphs are reported.
    }
    for (int mode = 0; mode < 3; ++mode) {
        UnitigGraph g = m.g;
        const Before was(g);
        QueuedPassStats st;
        const double bound = mode == 0 ? 2.0 : 4.8, full = 4.8, rel = mode == 2 ? 0.1 : 0.0;
        const size_t removed = g.removeErroneousConnectionsOrdered(bound, full, 209, rel, &st);
        const std::string bad = sgf::broken(g);
        expect(bad.empty(), tag("A connections", seed, k) + ": " + bad);
        expect(g.totalDeadEnds() <= was.dead + was.dropped(g) && g.totalDeadEnds() + was.dropped(g) >= was.dead,
               tag("B connections: dead ends unchanged", seed, k) + ": " + std::to_string(was.dead) + " -> " +
                   std::to_string(g.totalDeadEnds()));
        expect(sgf::mergeablePairs(g) == 0 && g.liveCount() == g.nodes.size(), tag("C connections: compact, no deleted unitig left", seed, k));
        if (rel > 0) expect(st.leftQueued == 0, tag("with the relative ratio the queue is run out", seed, k));
        gConnections += removed;
        gRequeued += st.requeued;
    }
    {   // the final isolated rule removes isolated unitigs only
        UnitigGraph g = m.g;
        size_t isolatedShort = 0;
        for (const Unitig& u : g.nodes) {
            if (!u.deleted && u.ends[0].empty() && u.ends[1].empty() && u.seq.size() - static_cast<size_t>(k) + 1 <= 150) ++isolatedShort;
        }
        const size_t live = g.liveCount();
        expect(g.removeIsolatedFinal(100) == isolatedShort && g.liveCount() == live - isolatedShort && sgf::broken(g).empty(),
               tag("removeIsolatedFinal removes exactly the short isolated unitigs", seed, k));
    }
}

const char* const kFlags[8] = {"TESSERACT_SPADES_EC_ORDER",       "TESSERACT_SPADES_BULGE_RATIO",
                               "TESSERACT_SPADES_TIP_TOPOLOGY",   "TESSERACT_SPADES_TIP_REQUEUE",
                               "TESSERACT_SPADES_SCHEDULE",       "TESSERACT_SPADES_ISOLATED_FINAL",
                               "TESSERACT_SPADES_CLEANUP",        "TESSERACT_SPADES_UNITS"};

void setFlags(unsigned mask, const char* bulge) {
    testenv::clearTesseractEnv();
    for (int i = 0; i < 8; ++i) {
        if (mask & (1u << i)) setenv(kFlags[i], i == 1 ? bulge : "1", 1);
    }
}

struct Pipeline {
    std::vector<std::pair<std::string, double>> graph;
    std::string bad;
    size_t rounds = 0, deadBefore = 0, deadAfter = 0;
    PostGapCloseStats post;
};

// simplify -> gap close -> compact -> simplifyAfterGapClose, as Assembler::iterate runs them.
Pipeline pipeline(const Made& m) {
    UnitigGraph g = m.g;
    Pipeline p;
    p.deadBefore = g.totalDeadEnds();
    std::vector<SimplifyRoundStats> rounds;
    g.simplify(m.mean, m.readLength, false, 0.35, 12, &rounds, 0.0);
    p.rounds = rounds.size();
    p.bad = sgf::broken(g);
    if (g.closeGapsByOverlap(10, nullptr)) g.compact();
    p.post = g.simplifyAfterGapClose(m.mean, m.readLength, false);
    if (p.bad.empty()) p.bad = sgf::broken(g);
    p.deadAfter = g.totalDeadEnds();
    p.graph = sgf::snapshot(g);
    return p;
}

size_t gDiffer = 0, gPipelines = 0;

void flagSubsets(unsigned seed, int k, bool inverted, const fs::path& ledgerDir) {
    const Made m = make(seed, k, inverted);
    testenv::clearTesseractEnv();
    const Pipeline release = pipeline(m);
    expect(release.bad.empty() && !release.post.ran, tag("release pipeline valid, nothing runs after gap closing", seed, k));

    // Every flag set to its off value is the release result. (An empty value is refused by
    // the flag reader, so "0" is the only other spelling of off.)
    {
        testenv::clearTesseractEnv();
        for (const char* f : kFlags) setenv(f, "0", 1);
        const Pipeline p = pipeline(m);
        expect(p.graph == release.graph && p.rounds == release.rounds && !p.post.ran,
               tag("E: every flag set to 0 is the release result", seed, k));
    }

    std::mt19937 rng(seed * 7919u + 13u);
    // Each flag alone, all eight, and a few random subsets.
    std::vector<unsigned> masks;
    for (int i = 0; i < 8; ++i) masks.push_back(1u << i);
    masks.push_back(0xFFu);
    for (int i = 0; i < 3; ++i) masks.push_back(1u + static_cast<unsigned>(rng() % 255));
    for (unsigned mask : masks) {
        const char* bulge = (rng() & 1) ? "0.5" : "0.2";
        setFlags(mask, bulge);
        const Pipeline a = pipeline(m);
        const Pipeline b = pipeline(m);
        const std::string what = "mask " + std::to_string(mask) + " bulge " + bulge;
        expect(a.bad.empty(), tag("E: valid", seed, k) + " " + what + ": " + a.bad);
        expect(a.graph == b.graph && a.rounds == b.rounds, tag("E: deterministic", seed, k) + " " + what);
        if (mask & (1u << 4)) expect(a.rounds >= 11 && a.rounds <= 20, tag("E: SCHEDULE runs 11 to 20 iterations", seed, k));
        if (mask & (1u << 6)) expect(a.post.ran && a.post.cleanupPasses >= 2 && a.post.cleanupPasses <= 10, tag("E: CLEANUP runs 2 to 10 passes", seed, k));
        ++gPipelines;
        if (a.graph != release.graph) ++gDiffer;

        // F: the ledger changes nothing.
        setenv("TESSERACT_LEDGER", "1", 1);
        expect(ledger::open(ledgerDir.string()), "ledger opens");
        const Pipeline c = pipeline(m);
        const size_t rows = ledger::rows();
        ledger::close();
        expect(c.graph == a.graph, tag("F: the same graph with the ledger on", seed, k) + " " + what);
        (void)rows;
    }
    testenv::clearTesseractEnv();
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path dir = fs::temp_directory_path() / ("test_spades_stress_" + std::to_string(::getpid()));
    fs::remove_all(dir);
    fs::create_directories(dir);

    unsigned graphs = 0;
    for (unsigned seed = 1; seed <= 120; ++seed) {
        const int k = (seed % 3 == 0) ? 31 : 21;
        passes(seed, k, seed % 4 == 0);
        ++graphs;
    }
    for (unsigned seed = 1001; seed <= 1030; ++seed) {
        const int k = (seed % 3 == 0) ? 31 : 21;
        flagSubsets(seed, k, seed % 4 == 0, dir);
        ++graphs;
    }
    ledger::close();
    fs::remove_all(dir);

    // The checks above are vacuous on graphs where nothing happens: say what did.
    std::printf("  %u graphs: %zu tips clipped (%zu only on several trunks), %zu bulges, %zu connections; "
                "%zu merges inside passes, %zu unitigs re-queued; %zu of %zu flagged pipelines differ from release\n",
                graphs, gTipsClipped, gMultiTrunk, gBulges, gConnections, gMerged, gRequeued, gDiffer, gPipelines);
    expect(gTipsClipped > 200 && gBulges > 200 && gConnections > 50 && gRequeued > 20 && gMultiTrunk > 0,
           "the random graphs exercise every pass");
    expect(gDiffer * 2 > gPipelines, "most flagged pipelines differ from the release result");
    return sgf::finish("test_spades_stress");
}
