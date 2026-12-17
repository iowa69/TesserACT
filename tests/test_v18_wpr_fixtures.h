// Shared fixtures for the v1.8 resolver-and-joins component tests (tests/test_v18_*.cpp, package
// WP-R). Header only: the Makefile builds tests/test_*.cpp, never this file on its own.
//
// Every graph here is hand-built with real k-1 overlaps and checked with validate(); read pairs
// are spelled from the "genome" each fixture stands for, so anchoring, the insert model and
// the support table are the engine's own.
#pragma once

#include <sstream>

#include "ledger.h"
#include "test_v3_resolve_util.h"

namespace wpr {

using v3r::Pair;
using v3r::dna;
using v3r::rc;

inline void edge(ts::UnitigGraph& g, unsigned a, unsigned b) {
    g.nodes[a].ends[1].push_back({b, 0});
    g.nodes[b].ends[0].push_back({a, 1});
}

// One FR pair: the fragment hap[p, p+len), read 1 its first `read` bases, read 2 the reverse
// complement of its last `read`.
inline void fragment(std::vector<Pair>& out, const std::string& hap, size_t p, size_t len, size_t read = 100) {
    out.push_back({hap.substr(p, read), rc(hap.substr(p + len - read, read))});
}
// Pairs inside one sequence, fragment lengths 250..350 (so the fitted insert window is real:
// mean ~300, sd ~29). They teach the insert model and link nothing.
inline void within(std::vector<Pair>& out, const std::string& seq, size_t step = 7) {
    for (size_t p = 0; p + 350 <= seq.size(); p += step) fragment(out, seq, p, 250 + (p * 37) % 101);
}

struct Run {
    std::vector<std::string> contigs;
    std::vector<ts::ResolvedPath> paths;
    ts::ResolveStats stats;
    std::string log;
    bool has(const std::string& s) const {
        for (const auto& c : contigs)
            if (c.find(s) != std::string::npos || rc(c).find(s) != std::string::npos) return true;
        return false;
    }
};
inline Run resolve(const ts::UnitigGraph& g, const ts::SequenceStore& reads, double tieRatio = 2.0,
                   bool scaffold = false) {
    v3r::StderrCapture cap;
    cap.start();
    Run out;
    {
        ts::PairedResolver r(g, reads, 1, 2, tieRatio, 0.10);
        r.setScaffolding(scaffold);
        r.buildSupport();
        std::vector<double> covs;
        r.resolve(out.contigs, covs);
        out.paths = r.paths();
        out.stats = r.stats();
    }
    out.log = cap.stop();
    return out;
}

// The environment every WP-R resolver fixture starts from: the release defaults (nothing set)
// with the two stages that would add their own joins or bases switched off, so a fixture's
// contigs are decided by the rule under test. Call after testenv::clearTesseractEnv().
inline void resolverBaseline() {
    for (const char* f : {"TESSERACT_GC_FIT_CONVERGE", "TESSERACT_COLLAPSED_CORE", "TESSERACT_LONE_EVIDENCE",
                          "TESSERACT_THREAD_SUPPORT", "TESSERACT_SCAF_RUNNERUP", "TESSERACT_GAPFILL_LOCAL_FLOOR",
                          "TESSERACT_GAPFILL_PROVE_TRUNCATED", "TESSERACT_LEDGER", "TESSERACT_CROSS_SOURCE_EXCLUSION",
                          "TESSERACT_GC_AWARE_REPEAT", "TESSERACT_JOIN_TRACE", "TESSERACT_LOCAL_UNIQUE",
                          "TESSERACT_DROPOUT_LOCAL", "TESSERACT_PAIR_BAR_LOCAL", "TESSERACT_SPADES_RR_AMBIGUOUS_ALL",
                          "TESSERACT_SPADES_RR_REACH_ALL", "TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", "TESSERACT_SPADES_RR_WEIGHT",
                          "TESSERACT_SPADES_SCAF_MUST_OVERLAP", "TESSERACT_SPADES_RR_SUPPORT_RATIO"})
        unsetenv(f);
    setenv("TESSERACT_COMMON_PREFIX", "0", 1);
    setenv("TESSERACT_EXACT_READ_THREADS", "0", 1);
}

// ---- the collapsed-core fixture (E. coli library 2 NODE_140 in miniature) -------------------------
//
//   A1 --\          /-- B1         genome: a1 . c . b1   and   a2 . c . b2
//          C (150 bp)
//   A2 --/          \-- B2
//
// C is a two-copy repeat collapsed into one unitig at 1.5x the single-copy depth: under the
// 1.6x repeat threshold, so the depth test calls it unique. Its pairs come from both copies.
// Counts across the junctions (read pairs):  A1|C 20, A2|C 4, C|B1 4, C|B2 20, and the only
// evidence that knows which copy is which -- pairs spanning the core -- A1..B1 6, A2..B2 6.
struct CoreFixture {
    static constexpr int k = 31;
    std::string a1 = dna(3000, 101), a2 = dna(3000, 102), c = dna(150, 103), b1 = dna(3000, 104), b2 = dna(3000, 105);
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    enum : unsigned { A1 = 0, A2 = 1, C = 2, B1 = 3, B2 = 4 };

    explicit CoreFixture(double coreDepth = 60.0, size_t spanning = 6) {
        const size_t ov = k - 1;
        graph.setK(k);
        graph.nodes.resize(5);
        graph.nodes[A1].seq = a1 + c.substr(0, ov);
        graph.nodes[A2].seq = a2 + c.substr(0, ov);
        graph.nodes[C].seq = c;
        graph.nodes[B1].seq = c.substr(c.size() - ov) + b1;
        graph.nodes[B2].seq = c.substr(c.size() - ov) + b2;
        for (auto& n : graph.nodes) n.coverage = 40.0;
        graph.nodes[C].coverage = coreDepth;
        edge(graph, A1, C);
        edge(graph, A2, C);
        edge(graph, C, B1);
        edge(graph, C, B2);

        for (const std::string* s : {&a1, &a2, &b1, &b2}) within(pairs, *s);
        const std::string h1 = a1 + c + b1, h2 = a2 + c + b2;
        const size_t cs = a1.size();                 // the core's start in both haplotypes
        // left junction: read 1 in the flank, read 2 inside the core
        auto left = [&](const std::string& h, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                const size_t end = cs + 100 + (i * 50) / n;      // fragment end, inside the core
                const size_t len = 260 + (i * 7) % 40;
                fragment(pairs, h, end - len, len);
            }
        };
        // right junction: read 1 inside the core, read 2 in the flank
        auto right = [&](const std::string& h, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                const size_t start = cs + (i * 50) / n;
                fragment(pairs, h, start, 280 + (i * 7) % 40);
            }
        };
        // spanning: read 1 ends in the left flank, read 2 starts in the right flank
        auto span = [&](const std::string& h, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                const size_t x = (i * 5) % 20, y = (i * 3) % 20;
                fragment(pairs, h, cs - 100 - x, 100 + x + c.size() + y + 100);
            }
        };
        left(h1, 20);
        left(h2, 4);
        right(h1, 4);
        right(h2, 20);
        span(h1, spanning);
        span(h2, spanning);
    }
    // 60 bases either side of the core, through it.
    std::string through(const std::string& a, const std::string& b) const {
        return a.substr(a.size() - 60) + c + b.substr(0, 60);
    }
};

// ---- reading a decisions.tsv ---------------------------------------------------------------
struct LedgerRow {
    std::vector<std::string> f;   // the 27 columns
    const std::string& at(size_t i) const { static const std::string none; return i < f.size() ? f[i] : none; }
    // column indices (src/ledger.h)
    const std::string& type() const { return at(1); }
    const std::string& kind() const { return at(13); }
    const std::string& fromNode() const { return at(14); }
    const std::string& fromEnd() const { return at(15); }
    const std::string& toNode() const { return at(16); }
    const std::string& toEnd() const { return at(17); }
    const std::string& pairsFrom() const { return at(18); }
    const std::string& pairsTo() const { return at(19); }
    const std::string& bestRival() const { return at(20); }
    const std::string& rivalPairs() const { return at(21); }
    const std::string& threadReads() const { return at(22); }
    const std::string& split() const { return at(23); }
    const std::string& decision() const { return at(24); }
    const std::string& reason() const { return at(25); }
};
inline std::vector<LedgerRow> readLedger(const std::string& path) {
    std::vector<LedgerRow> rows;
    std::ifstream in(path);
    std::string line;
    bool header = true;
    while (std::getline(in, line)) {
        if (header) { header = false; continue; }
        LedgerRow r;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, '\t')) r.f.push_back(cell);
        rows.push_back(std::move(r));
    }
    return rows;
}
inline std::vector<LedgerRow> joinRows(const std::vector<LedgerRow>& rows, const std::string& kind = "",
                                       const std::string& decision = "") {
    std::vector<LedgerRow> out;
    for (const LedgerRow& r : rows) {
        if (r.type() != "join") continue;
        if (!kind.empty() && r.kind() != kind) continue;
        if (!decision.empty() && r.decision() != decision) continue;
        out.push_back(r);
    }
    return out;
}
// A fresh directory under the system temp directory; removed by the caller.
inline std::string tempDir(const std::string& tag) {
    static int serial = 0;
    const auto dir = std::filesystem::temp_directory_path() /
                     ("tesseract-wpr-" + tag + "-" + std::to_string(getpid()) + "-" + std::to_string(serial++));
    std::filesystem::create_directories(dir);
    return dir.string();
}
// Runs `body` with the ledger open in a fresh directory and returns its rows.
template <typename Body>
std::vector<LedgerRow> withLedger(const std::string& tag, Body body) {
    const std::string dir = tempDir(tag);
    setenv("TESSERACT_LEDGER", "1", 1);
    std::string error;
    if (!ts::ledger::open(dir, &error)) {
        std::fprintf(stderr, "ledger: %s\n", error.c_str());
        std::exit(2);
    }
    body();
    ts::ledger::close();
    unsetenv("TESSERACT_LEDGER");
    const std::vector<LedgerRow> rows = readLedger(dir + "/decisions.tsv");
    std::filesystem::remove_all(dir);
    return rows;
}

}  // namespace wpr
