// Emission-stage fixes, unit level (src/emit_post.*):
//   fix 37 dedup prefilter          -- decisions identical to the release loop, far fewer finds
//   fix 10 boundary-safe trim       -- no lost k-mer classes; equal-length partners cut once
//   fix 22 copy guard               -- a segment at two loci keeps two copies, with evidence
//   fix 25 split post-processing    -- per-piece coverage, circular tag, 2k floor, dedup
//   fix 26 AGP / P-lines v2         -- rows name written records and tile every base
//   fix 17 contig statistics        -- describe the written records
// Every fix is exercised with its switch off (release behaviour asserted) and on.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>
#include <unistd.h>

#include "emit_post.h"
#include "graph.h"
#include "report.h"
#include "steady_sort.h"
#include "base_certainty.h"
#include "test_env.h"   // 1.4-dev: fix 40, clear the ambient TESSERACT_* first

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok) ++failures;
}
std::mt19937 rng(424242);
std::string dna(size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() % 4];
    return s;
}
std::string rc(const std::string& s) { return ts::reverseComplement(s); }

// ---- fix 37: the release loop as the oracle; twins stand in the engine's order with every C++ library ----
std::vector<char> releaseDedup(const std::vector<std::string>& seqs, const std::vector<char>& prot) {
    std::vector<char> contained(seqs.size(), 0);
    std::vector<size_t> byLen(seqs.size());
    for (size_t i = 0; i < byLen.size(); ++i) byLen[i] = i;
    ::steady::sort(byLen.begin(), byLen.end(), [&](size_t a, size_t b) {
        if (seqs[a].size() != seqs[b].size()) return seqs[a].size() > seqs[b].size();
        return seqs[a] < seqs[b];
    });
    std::string text;
    for (size_t idx : byLen) {
        const std::string& s = seqs[idx];
        bool hit = false;
        if (!s.empty() && !text.empty() && !prot[idx]) {
            hit = text.find(s) != std::string::npos;
            if (!hit) hit = text.find(rc(s)) != std::string::npos;
        }
        if (hit) contained[idx] = 1;
        else { text.push_back('\x01'); text.append(s); }
    }
    return contained;
}

void testDedup() {
    size_t diffs = 0, queries = 0;
    for (int round = 0; round < 20; ++round) {
        std::vector<std::string> seqs;
        for (int i = 0; i < 40; ++i) seqs.push_back(dna(200 + rng() % 3000));
        const size_t base = seqs.size();
        for (int i = 0; i < 160; ++i) {
            const std::string& h = seqs[rng() % base];
            const size_t len = 1 + rng() % std::min<size_t>(h.size(), 600);
            const size_t st = rng() % (h.size() - len + 1);
            std::string x = h.substr(st, len);
            switch (rng() % 9) {
                case 0: break;                                   // forward substring
                case 1: x = rc(x); break;                        // reverse-complement substring
                case 2: x[rng() % x.size()] = 'T'; break;        // near miss (or not)
                case 3: x = h; break;                            // forward twin
                case 4: x = rc(h); break;                        // rc twin
                case 5: x = x.substr(0, std::min<size_t>(x.size(), 20)); break;   // < one window
                case 6: x.insert(x.size() / 2, "NNNNN"); break;  // N-run
                case 7: for (char& c : x) if (c == 'A') c = 'n'; break;          // lowercase n
                case 8: { const std::string right = seqs[rng() % base].substr(0, 40); x = seqs[rng() % base].substr(0, 40) + right; break; }
            }
            seqs.push_back(x);
        }
        // shorter than a window, looked for all together: in the long ones, in each other, or nowhere
        for (int i = 0; i < 150; ++i) {
            const std::string& h = seqs[rng() % seqs.size()];
            const size_t len = std::min<size_t>(h.size(), 1 + rng() % 31);
            std::string x = rng() % 3 ? h.substr(rng() % (h.size() - len + 1), len) : dna(len);
            if (rng() % 4 == 0) x = rc(x);
            if (rng() % 8 == 0) x[rng() % x.size()] = "Nacgt"[rng() % 5];
            seqs.push_back(x);
        }
        seqs.push_back("");
        seqs.push_back(std::string(50, 'N'));
        std::vector<char> prot(seqs.size(), 0);
        for (size_t i = 0; i < seqs.size(); ++i) prot[i] = (rng() % 10) == 0;
        ts::DedupStats st;
        const auto a = ts::markContained(seqs, prot, nullptr, &st);
        const auto b = releaseDedup(seqs, prot);
        const auto c = ts::markContained(seqs, prot, nullptr, nullptr, 3);
        for (size_t i = 0; i < seqs.size(); ++i) diffs += a[i] != b[i] || c[i] != b[i];
        queries += seqs.size();
    }
    check(diffs == 0, "fix 37: prefiltered dedup decisions identical to the release loop (" +
                          std::to_string(queries) + " sequences)");
    // Performance: thousands of non-contained contigs against one large text.
    std::vector<std::string> many{dna(2000000)};
    for (int i = 0; i < 3000; ++i) many.push_back(dna(250));
    ts::DedupStats st;
    const auto c = ts::markContained(many, std::vector<char>(many.size(), 0), nullptr, &st);
    size_t dropped = 0;
    for (char x : c) dropped += x;
    check(st.queried == 3000 && st.exactSearches < 60 && dropped == 0,
          "fix 37: 3000 non-contained queries run " + std::to_string(st.exactSearches) +
              " exact finds (release: 6000)");
}

// ---- k-mer class bookkeeping ---------------------------------------------------------------
std::unordered_set<std::string> classes(const std::vector<std::string>& seqs, int k) {
    std::unordered_set<std::string> out;
    for (const std::string& s : seqs)
        for (size_t i = 0; i + static_cast<size_t>(k) <= s.size(); ++i) {
            const std::string f = s.substr(i, static_cast<size_t>(k)), r = rc(f);
            out.insert(std::min(f, r));
        }
    return out;
}
size_t lost(const std::vector<std::string>& before, const std::vector<std::string>& after, int k) {
    const auto a = classes(before, k), b = classes(after, k);
    size_t n = 0;
    for (const auto& x : a) n += b.count(x) ? 0 : 1;
    return n;
}
size_t occurrences(const std::vector<std::string>& seqs, const std::string& x) {
    size_t n = 0;
    const std::string r = rc(x);
    for (const std::string& s : seqs) {
        for (size_t p = s.find(x); p != std::string::npos; p = s.find(x, p + 1)) ++n;
        if (r != x) for (size_t p = s.find(r); p != std::string::npos; p = s.find(r, p + 1)) ++n;
    }
    return n;
}
ts::TrimStats trim(std::vector<std::string>& seqs, int k, bool safe, bool guard,
                   const ts::EndEvidenceFn* ev = nullptr) {
    ts::TrimConfig cfg;
    cfg.minOverlap = static_cast<size_t>(k);
    cfg.k = k;
    cfg.boundarySafe = safe;
    cfg.copyGuard = guard;
    std::vector<size_t> f, b;
    return ts::trimTerminalOverlaps(seqs, cfg, f, b, ev);
}

void testBoundarySafe() {
    const int k = 99;
    // Case 1: X(505)+R(100) against R+Y(600): the release cut drops the 98 classes spanning X|R.
    {
        const std::string X = dna(505), R = dna(100), Y = dna(600);
        const std::vector<std::string> in{X + R, R + Y};
        std::vector<std::string> rel = in, fix = in;
        trim(rel, k, false, false);
        trim(fix, k, true, false);
        check(rel[0] == X && lost(in, rel, k) == 98, "fix 10 off: release cuts the whole overlap, 98 classes lost");
        check(fix[0].size() == X.size() + 98 && lost(in, fix, k) == 0,
              "fix 10 on: the victim keeps k-1 overlap bases, 0 classes lost");
    }
    // Case 2: equal lengths -- release cuts the overlap from both partners.
    {
        const std::string X = dna(600), R = dna(150), Y = dna(600);
        const std::vector<std::string> in{X + R, R + Y};
        std::vector<std::string> rel = in, fix = in;
        trim(rel, k, false, false);
        const ts::TrimStats st = trim(fix, k, true, false);
        check(rel[0] == X && rel[1] == Y && occurrences(rel, R) == 0,
              "fix 10 off: equal-length partners both cut, the overlap vanishes");
        check(occurrences(fix, R) == 1 && lost(in, fix, k) == 0 && st.trimmed == 1,
              "fix 10 on: one victim per physical overlap, overlap kept once, 0 classes lost");
    }
    // Random fixtures, 4 orientations each.
    size_t relLost = 0, fixLost = 0, fixAbsent = 0;
    for (int i = 0; i < 50; ++i) {
        const std::string X = dna(300 + rng() % 700), R = dna(100 + rng() % 300), Y = dna(300 + rng() % 700);
        for (int o = 0; o < 4; ++o) {
            std::vector<std::string> in{X + R, R + Y};
            if (o & 1) in[0] = rc(in[0]);
            if (o & 2) in[1] = rc(in[1]);
            std::vector<std::string> rel = in, fix = in;
            trim(rel, k, false, false);
            trim(fix, k, true, false);
            relLost += lost(in, rel, k);
            fixLost += lost(in, fix, k);
            fixAbsent += occurrences(fix, R) == 0;
        }
    }
    check(relLost > 0 && fixLost == 0 && fixAbsent == 0,
          "fix 10: 200 random fixtures, release loses " + std::to_string(relLost) + " classes, fix 0");
}

// The copy guard writes one audit line per end to stderr; keep the test output readable.
struct QuietStderr {
    int saved = -1;
    QuietStderr() { std::fflush(stderr); saved = dup(2); std::FILE* f = std::freopen("/dev/null", "w", stderr); (void)f; }
    ~QuietStderr() { std::fflush(stderr); dup2(saved, 2); close(saved); clearerr(stderr); }
};

void testCopyGuard() {
    QuietStderr quiet;
    const int k = 127;
    const std::string R = dna(1048);
    std::vector<std::string> flank{dna(1500), dna(1800), dna(2100), dna(2400)};
    ts::EndEvidenceFn supported = [](const std::vector<ts::EndQuery>& q) {
        std::vector<ts::EndEvidence> out(q.size());
        for (auto& e : out) { e.consistent = 12; e.copyRatio = 2.0; }
        return out;
    };
    ts::EndEvidenceFn oneCopy = [](const std::vector<ts::EndQuery>& q) {
        std::vector<ts::EndEvidence> out(q.size());
        for (auto& e : out) { e.consistent = 12; e.copyRatio = 1.0; }
        return out;
    };
    size_t cases = 0, relOnce = 0, guardTwice = 0, noEvidenceSame = 0, lowRatioSame = 0, lossless = 0, lossChecked = 0;
    std::vector<int> perm{0, 1, 2, 3};
    int permIdx = 0;
    do {
        if (permIdx++ % 4) continue;                 // 6 of the 24 length orders
        // A = X R, B = R Y, C = Z R, D = R W: R at two loci, all four flanks walked into it.
        const std::vector<std::string> base{flank[perm[0]] + R, R + flank[perm[1]], flank[perm[2]] + R,
                                            R + flank[perm[3]]};
        std::vector<int> order{0, 1, 2, 3};
        int orderIdx = 0;
        do {
            if (orderIdx++ % 3) continue;            // 8 of the 24 output orders
            for (int o = 0; o < 16; o += 3) {
                std::vector<std::string> in;
                for (int j = 0; j < 4; ++j) in.push_back((o >> j) & 1 ? rc(base[order[j]]) : base[order[j]]);
                std::vector<std::string> rel = in, g = in, none = in, low = in;
                trim(rel, k, false, false);
                trim(g, k, false, true, &supported);
                trim(none, k, false, true, nullptr);
                trim(low, k, false, true, &oneCopy);
                ++cases;
                relOnce += occurrences(rel, R) == 1;
                guardTwice += occurrences(g, R) == 2;
                noEvidenceSame += none == rel;
                lowRatioSame += low == rel;
                if (cases % 32 == 1) { ++lossChecked; lossless += lost(in, g, 31) <= lost(in, rel, 31); }
            }
        } while (std::next_permutation(order.begin(), order.end()));
    } while (std::next_permutation(perm.begin(), perm.end()));
    check(relOnce > 0, "fix 22 off: release keeps a 2-locus segment once in " + std::to_string(relOnce) + "/" +
                           std::to_string(cases) + " cases");
    check(guardTwice == cases, "fix 22 on, supported: two copies kept in " + std::to_string(guardTwice) + "/" +
                                   std::to_string(cases));
    check(noEvidenceSame == cases, "fix 22 on without evidence: release decisions in every case");
    check(lowRatioSame == cases, "fix 22 on, depth says one copy: release decisions in every case");
    check(lossChecked > 0 && lossless == lossChecked, "fix 22 on: never loses more k-mer classes than release (" + std::to_string(lossChecked) + " sampled cases)");
    // Copy-number-1 control: identical to release even with supporting evidence.
    {
        const std::string X = dna(1600), Y = dna(1900);
        const std::vector<std::string> in{X + R, R + Y};
        std::vector<std::string> rel = in, g = in;
        trim(rel, k, false, false);
        trim(g, k, false, true, &supported);
        check(g == rel, "fix 22 on: a one-copy overlap is trimmed exactly as release");
    }
    // Wrong walk longer than the right one: X R W[:600] against R W. Release cuts the correct
    // copy (the shorter). Evidence against the chimeric end hands the copy to the other side.
    {
        const std::string X = dna(1500), W = dna(1500);
        const std::vector<std::string> in{X + R + W.substr(0, 600), R + W};
        ts::EndEvidenceFn caseEv = [](const std::vector<ts::EndQuery>& q) {
            std::vector<ts::EndEvidence> out(q.size());
            for (size_t i = 0; i < q.size(); ++i) {
                if (q[i].seq == 0) { out[i].inconsistent = 9; out[i].consistent = 1; }
                else { out[i].consistent = 11; }
                out[i].copyRatio = 1.0;
            }
            return out;
        };
        std::vector<std::string> rel = in, g = in;
        trim(rel, k, false, false);
        const ts::TrimStats st = trim(g, k, false, true, &caseEv);
        check(rel[0] == in[0] && rel[1] == W.substr(600), "fix 22 off: the correct (shorter) copy is cut");
        check(g[0] == X && g[1] == R + W && st.evidenceSwitched == 1,
              "fix 22 on: contradicted chimeric end is cut, the supported copy kept");
    }
    // A tandem part-copy of R inside one flank: the assembly already holds more of R than the
    // reads' two copies allow once both entering ends keep theirs -- no rescue.
    {
        const std::string Zt = flank[2] + R.substr(448);
        const std::vector<std::string> in{flank[0] + R, R + flank[1], Zt + R, R + flank[3]};
        std::vector<std::string> rel = in, g = in;
        trim(rel, k, false, false);
        const ts::TrimStats st = trim(g, k, false, true, &supported);
        check(g == rel && st.guardApplied == 0 && st.evidenceRefused == 1,
              "fix 22 on: interior copies push the kept count past the reads' copy number -> release decision");
    }
    // Composition with fix 10: boundary-safe cuts under the guard.
    {
        const std::vector<std::string> in{flank[0] + R, R + flank[1], flank[2] + R, R + flank[3]};
        std::vector<std::string> g = in;
        trim(g, k, true, true, &supported);
        check(occurrences(g, R) == 2 && lost(in, g, k) == 0, "fix 10+fix 22: two copies, no k-mer class lost");
    }
}

// ---- fix 25 / fix 26: a tiny graph ----------------------------------------------------------------
ts::UnitigGraph tinyGraph(const std::vector<std::pair<std::string, double>>& unitigs, int k) {
    ts::UnitigGraph g;
    g.setK(k);
    for (const auto& u : unitigs) {
        ts::Unitig n;
        n.seq = u.first;
        n.coverage = u.second;
        g.nodes.push_back(n);
    }
    return g;
}

void testSplitPost() {
    const int k = 31;
    const std::string u0 = dna(200), u1 = dna(150);
    const ts::UnitigGraph g = tinyGraph({{u0, 60.0}, {u1, 180.0}}, k);
    ts::GfaPath path;
    path.oriented = {0 << 1, 1 << 1};
    path.gaps = {0, 5};
    const std::string scaffold = u0 + "NNNNN" + u1.substr(k - 1);   // the release gap-flank rule
    const double scafCov = (60.0 * 200 + 180.0 * 150) / 350.0;
    // Case A: coverage, circular tag, short piece (minLen 150 drops the 120-bp piece).
    {
        auto pieces = ts::splitAtGaps({scaffold}, {"_unk_circular"}, {scafCov});
        ts::SplitPostStats off;
        auto p0 = pieces;
        ts::splitPostprocess(p0, {scaffold}, {path}, &g, {0}, 150, off);
        check(p0.size() == 2 && p0[0].cov == scafCov && p0[1].cov == scafCov && p0[1].tag == "_unk_circular" &&
                  !p0[0].drop && !p0[1].drop && off.pieces == 2 && off.multiPieceScaffolds == 1,
              "fix 25 off: both pieces inherit the scaffold cov and _circular, none dropped");
        ts::SplitPostStats on;
        on.enabled = true;
        ts::splitPostprocess(pieces, {scaffold}, {path}, &g, {0}, 150, on);
        check(pieces[0].cov == 60.0 && pieces[1].cov == 180.0 && on.covRelabelled == 2,
              "fix 25 on: each piece gets its own segment's coverage (60, 180)");
        check(pieces[0].tag == "_unk" && pieces[1].tag == "_unk" && on.circularTagsDropped == 2,
              "fix 25 on: _circular dropped from the pieces of a multi-piece scaffold");
        check(!pieces[0].drop && pieces[1].drop == 1 && on.droppedShort == 1 && on.droppedShortBp == 120,
              "fix 25 on: the 120-bp piece is below the 150-bp floor and dropped");
        // The gap-flank fix renders u1 whole; the mapping must still find it.
        const std::string fixedScaffold = u0 + "NN" + u1;
        auto q = ts::splitAtGaps({fixedScaffold}, {"_chr"}, {scafCov});
        ts::SplitPostStats on2;
        on2.enabled = true;
        ts::splitPostprocess(q, {fixedScaffold}, {path}, &g, {0}, 62, on2);
        check(q[0].cov == 60.0 && q[1].cov == 180.0, "fix 25 on: coverage mapping also under the whole-flank render");
        // A closed gap merges two segments into one piece: a single piece keeps its label.
        const std::string closedScaffold = u0 + "ACGTACG" + u1.substr(k - 1);
        auto c = ts::splitAtGaps({closedScaffold}, {"_chr"}, {scafCov});
        ts::SplitPostStats on3;
        on3.enabled = true;
        ts::splitPostprocess(c, {closedScaffold}, {path}, &g, {0}, 62, on3);
        check(c.size() == 1 && c[0].cov == scafCov && on3.covRelabelled == 0, "fix 25 on: a single piece keeps its label");
        // Two gaps, the first closed: pieces {seg0+seg1, seg2}.
        const std::string u2 = dna(180);
        const ts::UnitigGraph g3 = tinyGraph({{u0, 60.0}, {u1, 180.0}, {u2, 30.0}}, k);
        ts::GfaPath p3;
        p3.oriented = {0 << 1, 1 << 1, 2 << 1};
        p3.gaps = {0, 5, 8};
        const std::string sc3 = u0 + "ACGTACG" + u1.substr(k - 1) + "NNNNNNNN" + u2.substr(k - 1);
        auto d = ts::splitAtGaps({sc3}, {"_chr"}, {1.0});
        ts::SplitPostStats on4;
        on4.enabled = true;
        ts::splitPostprocess(d, {sc3}, {p3}, &g3, {0}, 62, on4);
        check(d.size() == 2 && std::abs(d[0].cov - scafCov) < 1e-9 && d[1].cov == 30.0,
              "fix 25 on: a closed gap's two segments are pooled into one piece's coverage");
    }
    // Case B: a piece that is an exact substring (rc) of a standalone record is dropped,
    // unless its scaffold is a protected call.
    {
        const std::string X = dna(1000), P1 = dna(700);
        const std::string P2 = rc(X.substr(200, 300));
        const std::vector<std::string> sc{X, P1 + "NNNNNNNNNN" + P2};
        for (int prot = 0; prot < 2; ++prot) {
            auto pieces = ts::splitAtGaps(sc, {"_chr", "_chr"}, {10.0, 10.0});
            ts::SplitPostStats on;
            on.enabled = true;
            ts::splitPostprocess(pieces, sc, {ts::GfaPath(), ts::GfaPath()}, nullptr,
                                 {0, static_cast<char>(prot)}, 62, on);
            if (!prot)
                check(pieces.size() == 3 && pieces[2].drop == 2 && on.droppedDup == 1 && on.droppedDupBp == 300,
                      "fix 25 on: a 300-bp piece contained (rc) in a standalone record is dropped");
            else
                check(pieces[2].drop == 0 && on.droppedDup == 0, "fix 25 on: a protected scaffold's piece is kept");
        }
    }
    // Case C: the fix 2 shape -- a partially overwritten N-run leaves 1- and 3-bp pieces.
    {
        const std::string A = dna(400), B = dna(400);
        const std::string sc = A + "N" + "C" + "NNNN" + "TTT" + "N" + B;
        auto pieces = ts::splitAtGaps({sc}, {"_chr"}, {10.0});
        ts::SplitPostStats off, on;
        auto p0 = pieces;
        ts::splitPostprocess(p0, {sc}, {ts::GfaPath()}, nullptr, {0}, 62, off);
        on.enabled = true;
        ts::splitPostprocess(pieces, {sc}, {ts::GfaPath()}, nullptr, {0}, 62, on);
        size_t tinyOff = 0, tinyOn = 0;
        for (const auto& p : p0) tinyOff += (!p.drop && p.seq.size() <= 3);
        for (const auto& p : pieces) tinyOn += (!p.drop && p.seq.size() <= 3);
        check(tinyOff == 2 && tinyOn == 0 && on.droppedShort == 2, "fix 25 on: the 1-bp and 3-bp records are gone");
    }
    // Case D: no shortest contig was asked for (0). What no other record holds stays, however short; what one holds goes.
    {
        const std::string A = dna(400), B = dna(400), own = dna(120);
        const std::string sc = A + "NNNN" + own + "N" + A.substr(7, 3) + "NN" + B;
        auto pieces = ts::splitAtGaps({sc}, {"_unk"}, {10.0});
        ts::SplitPostStats on;
        on.enabled = true;
        ts::splitPostprocess(pieces, {sc}, {ts::GfaPath()}, nullptr, {0}, 0, on);
        check(pieces.size() == 4 && !pieces[0].drop && !pieces[1].drop && pieces[1].seq == own && pieces[2].drop == 2 && !pieces[3].drop && on.droppedShort == 0,
              "fix 25 on, no --min-contig: every letter of the scaffold stands in some record");
    }
}

// Parses an AGP and checks every row against the scaffolds and the written records.
struct AgpCheck { size_t w = 0, n = 0, badSeq = 0, badTile = 0, unknownComp = 0, compInRecords = 0; };
AgpCheck checkAgp(const std::string& path, const std::vector<std::string>& scaffolds,
                  const std::vector<std::string>& scafNames, const std::map<std::string, std::string>& records) {
    AgpCheck c;
    std::map<std::string, std::string> obj;
    for (size_t i = 0; i < scaffolds.size(); ++i) obj[scafNames[i]] = scaffolds[i];
    std::map<std::string, size_t> nextPos;
    std::ifstream f(path);
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream is(line);
        std::string o, type, comp;
        size_t b, e, part;
        is >> o >> b >> e >> part >> type;
        const std::string& s = obj[o];
        if (b != nextPos[o] + 1 || e > s.size()) ++c.badTile;
        nextPos[o] = e;
        const std::string region = s.substr(b - 1, e - b + 1);
        if (type == "N") {
            ++c.n;
            if (region.find_first_not_of("Nn") != std::string::npos) ++c.badSeq;
            continue;
        }
        ++c.w;
        size_t cb, ce;
        char orient;
        is >> comp >> cb >> ce >> orient;
        auto it = records.find(comp);
        if (it == records.end()) { ++c.unknownComp; continue; }
        ++c.compInRecords;
        std::string piece = it->second.substr(cb - 1, ce - cb + 1);
        if (orient == '-') piece = rc(piece);
        if (piece != region) ++c.badSeq;
    }
    for (size_t i = 0; i < scaffolds.size(); ++i) if (nextPos[scafNames[i]] != scaffolds[i].size()) ++c.badTile;
    return c;
}

void testAgpV2() {
    const int k = 99;
    // Scaffold 0: P0 N P1 where P1's tail is an exact copy of scaffold 1's head (a dovetail
    // the trim removes from the shorter partner); scaffold 1: one piece.
    const std::string R = dna(400), P0 = dna(900), X = dna(600), Y = dna(2500);
    const std::string s0 = P0 + std::string(20, 'N') + X + R;
    const std::string s1 = R + Y;
    const std::vector<std::string> sc{s0, s1};
    const std::vector<std::string> names{"S0", "S1"};
    for (int safe = 0; safe < 2; ++safe) {
        auto pieces = ts::splitAtGaps(sc, {"_chr", "_chr"}, {10.0, 10.0});
        std::vector<std::string> seqs;
        for (const auto& p : pieces) seqs.push_back(p.seq);
        ts::TrimConfig cfg;
        cfg.minOverlap = k;
        cfg.k = k;
        cfg.boundarySafe = safe;
        std::vector<size_t> f, b;
        ts::trimTerminalOverlaps(seqs, cfg, f, b, nullptr);
        std::map<std::string, std::string> records;
        for (size_t j = 0; j < pieces.size(); ++j) {
            pieces[j].cutFrontSeq = pieces[j].seq.substr(0, f[j]);
            pieces[j].cutBackSeq = pieces[j].seq.substr(pieces[j].seq.size() - b[j]);
            pieces[j].seq = seqs[j];
            pieces[j].name = "NODE_" + std::to_string(j + 1) + "_length_" + std::to_string(seqs[j].size());
            records[pieces[j].name] = pieces[j].seq;
        }
        const std::string dir = (std::filesystem::temp_directory_path() /
                                 ("v3emit-agp-" + std::to_string(getpid()))).string();
        std::filesystem::create_directories(dir);
        ts::AgpGfaStats st;
        std::string err;
        const bool ok = ts::writeAgpV2(dir + "/s.agp", sc, names, pieces, "paired-ends", st, err);
        const AgpCheck c = checkAgp(dir + "/s.agp", sc, names, records);
        if (getenv("V3EMIT_DEBUG")) {
            std::ifstream in(dir + "/s.agp");
            std::string l;
            while (std::getline(in, l)) std::printf("   agp| %s\n", l.c_str());
            std::printf("   w=%zu n=%zu badSeq=%zu badTile=%zu unknown=%zu partner=%zu unlisted=%zu\n", c.w, c.n,
                        c.badSeq, c.badTile, c.unknownComp, st.wPartner, st.wUnlisted);
        }
        std::filesystem::remove_all(dir);
        check(ok && c.badSeq == 0 && c.badTile == 0 && c.unknownComp == 0 && c.w == 4 && c.n == 1 &&
                  st.wPartner == 1 && st.wUnlisted == 0 && st.nPaired == 1,
              std::string("fix 26 on") + (safe ? " (+fix 10)" : "") +
                  ": every W row names a written record and matches it base for base; the trimmed "
                  "overlap points at the record still holding it");
    }
    // The scaffolds give the trimmed ends up: letters go at an outer end and become part of the gap at an inner one, the tables follow,
    // no contig changes, and no base of a contig stands in the file twice.
    {
        const std::string A = dna(700), B = dna(900), C = dna(800), f(30, 'N');
        auto cut = [](std::string s, size_t front, size_t back) { return s.substr(front, s.size() - front - back); };
        std::vector<std::string> given{A + f + B + f + C, C + f + A, B}, texts = given, judged = given;
        judged[2] += "A";                                     // judged as another text: this one stays as it is
        auto pieces = ts::splitAtGaps(texts, {"", "", ""}, {1.0, 1.0, 1.0});
        const std::vector<std::pair<size_t, size_t>> trims{{100, 40}, {0, 0}, {25, 60}, {0, 50}, {70, 0}, {10, 10}};
        std::vector<std::string> contigs;
        std::map<std::string, std::string> records;
        for (size_t i = 0; i < pieces.size(); ++i) {
            ts::EmitPiece& p = pieces[i];
            p.cutFrontSeq = p.seq.substr(0, trims[i].first);
            p.cutBackSeq = p.seq.substr(p.seq.size() - trims[i].second);
            p.seq = cut(p.seq, trims[i].first, trims[i].second);
            p.name = "C" + std::to_string(i);
            contigs.push_back(p.seq);
            records[p.name] = p.seq;
        }
        std::vector<ts::certainty::Site> sites;
        const std::vector<std::pair<size_t, size_t>> at{{0, 99}, {0, 100}, {0, 659}, {0, 660}, {0, 1000}, {0, 2399}, {1, 749}, {1, 750}, {1, 1529}, {2, 5}};
        for (const auto& x : at) {
            ts::certainty::Site y;
            y.record = x.first;
            y.position = x.second;
            y.written = given[x.first][x.second];
            sites.push_back(y);
        }
        const size_t changed = ts::giveUpHeldTwice(pieces, texts, judged, sites);
        bool fine = changed == 2 && texts[2] == B && judged[2] == B + "A" && judged[0] == texts[0] && judged[1] == texts[1];
        fine = fine && texts[0] == cut(A, 100, 40) + std::string(70, 'N') + B + std::string(55, 'N') + cut(C, 25, 60);
        fine = fine && texts[1] == cut(C, 0, 50) + std::string(150, 'N') + cut(A, 70, 0);
        for (size_t i = 0; i < 5; ++i)
            fine = fine && pieces[i].seq == contigs[i] && pieces[i].cutFrontSeq.empty() && pieces[i].cutBackSeq.empty() &&
                   texts[pieces[i].scaffold].substr(pieces[i].objBegin, pieces[i].objEnd - pieces[i].objBegin) == contigs[i];
        check(fine, "trimmed ends: a scaffold is its contigs and its gaps, the contigs are what they were");
        std::vector<std::pair<size_t, size_t>> left;
        bool letters = true;
        for (const ts::certainty::Site& y : sites) { left.push_back({y.record, y.position}); letters = letters && texts[y.record][y.position] == y.written; }
        check(letters && left == std::vector<std::pair<size_t, size_t>>({{0, 0}, {0, 559}, {0, 900}, {0, 2299}, {1, 749}, {1, 1529}, {2, 5}}),
              "trimmed ends: the judged bases move with their letters, those of the trimmed letters go");
        check(ts::giveUpHeldTwice(pieces, texts, judged, sites) == 0 && sites.size() == 7, "trimmed ends: once is enough");
        const std::string file = (std::filesystem::temp_directory_path() / ("v3emit-cut-" + std::to_string(getpid()) + ".agp")).string();
        ts::AgpGfaStats st;
        std::string err;
        const bool ok = ts::writeAgpV2(file, {texts[0], texts[1]}, {"S0", "S1"}, std::vector<ts::EmitPiece>(pieces.begin(), pieces.begin() + 5), "paired-ends", st, err);
        const AgpCheck c = checkAgp(file, {texts[0], texts[1]}, {"S0", "S1"}, records);
        std::filesystem::remove(file);
        check(ok && c.badSeq == 0 && c.badTile == 0 && c.unknownComp == 0 && c.w == 5 && c.n == 3 && st.wPartner == 0 && st.wUnlisted == 0,
              "trimmed ends: every contig stands once in the AGP");
    }
    // The pieces that are no record because another one holds them go the same way: at an outer end with the gap that led to them (two
    // letters are enough to be held by chance), between two gaps into one gap; a scaffold of nothing else goes, and the others move up.
    // One whose letters no record shows any more stays.
    for (int threads = 1; threads <= 3; threads += 2) {
        const std::string A = dna(900), B = dna(700), C = dna(1200), D = dna(300), f(20, 'N'), x = A.substr(200, 150), y = rc(C.substr(300, 180)), two = B.substr(8, 2);
        std::vector<std::string> given{x + f + y, A + f + y, two + f + B + f + x + f + C, C.substr(0, 90) + D + f + D.substr(0, 250)}, texts = given, judged = given;
        auto pieces = ts::splitAtGaps(texts, {"", "", "", ""}, {1.0, 1.0, 1.0, 1.0});
        const std::vector<int> drop{2, 2, 0, 2, 2, 0, 2, 0, 0, 2};
        std::map<std::string, std::string> records;
        for (size_t i = 0; i < pieces.size(); ++i) {
            pieces[i].drop = static_cast<uint8_t>(drop[i]);
            pieces[i].name = "C" + std::to_string(i);
        }
        pieces[8].seq = pieces[8].seq.substr(0, 200);         // opened by a later step: nobody holds the last piece now
        pieces[8].cutBackSeq = given[3].substr(200, 190);
        for (const ts::EmitPiece& p : pieces) if (!p.drop) records[p.name] = p.seq;
        std::vector<ts::certainty::Site> sites;
        const std::vector<std::pair<size_t, size_t>> at{{0, 3}, {1, 899}, {1, 925}, {2, 1}, {2, 22}, {2, 21 + 700}, {2, 22 + 700 + 25}, {2, given[2].size() - 1}, {3, 0}, {3, 415}};
        for (const auto& p : at) { ts::certainty::Site q; q.record = p.first; q.position = p.second; q.written = given[p.first][p.second]; sites.push_back(q); }
        const size_t changed = ts::giveUpHeldTwice(pieces, texts, judged, sites, threads);
        const std::vector<size_t> kept = ts::dropEmptyScaffolds(pieces, texts, sites);
        check(changed == 4 && texts[0].empty() && kept == std::vector<size_t>({1, 2, 3}), "held twice: a scaffold of held pieces alone goes");
        ts::keepOnly(kept, texts);
        ts::keepOnly(kept, judged);
        const std::string last = given[3].substr(0, 200) + std::string(210, 'N') + D.substr(0, 250);
        check(texts == std::vector<std::string>({A, B + std::string(20 + 150 + 20, 'N') + C, last}) && judged == texts,
              "held twice: a piece that another record holds goes at an end and is gap between two; one that nobody holds stays");
        std::vector<std::pair<size_t, size_t>> left;
        bool letters = true;
        for (const auto& q : sites) { left.push_back({q.record, q.position}); letters = letters && texts[q.record][q.position] == q.written; }
        check(letters && left == std::vector<std::pair<size_t, size_t>>({{0, 899}, {1, 0}, {1, 699}, {1, texts[1].size() - 1}, {2, 0}, {2, 415}}), "held twice: the judged bases follow");
        check(ts::giveUpHeldTwice(pieces, texts, judged, sites, threads) == 0, "held twice: once is enough");
        const std::string file = (std::filesystem::temp_directory_path() / ("v3emit-held-" + std::to_string(getpid()) + ".agp")).string();
        ts::AgpGfaStats st;
        std::string err;
        const std::vector<std::string> names{"S0", "S1", "S2"};
        const bool ok = ts::writeAgpV2(file, texts, names, pieces, "paired-ends", st, err, threads);
        const AgpCheck c = checkAgp(file, texts, names, records);
        std::filesystem::remove(file);
        check(ok && c.badSeq == 0 && c.badTile == 0 && c.w == 5 && c.n == 2 && st.wPartner == 0 && st.wUnlisted == 1, "held twice: every contig stands once in the AGP, a gap is one row");
    }
    // A later step parted the record that held such a piece: its letters stand in the two parts, some of them in both, and only the place between them is in no record.
    // It goes like one that is held whole. Where a letter between the parts is missing it stays.
    for (int turned = 0; turned < 2; ++turned) for (const int missing : {0, 1}) {
        const std::string x = dna(211), left = dna(252) + x.substr(0, 98), right = x.substr(missing ? 99 : 13) + dna(80), f(100, 'N'), B = dna(527);
        std::vector<std::string> texts{(turned ? rc(x) : x) + f + B, left, turned ? right : rc(right)}, judged = texts;
        auto pieces = ts::splitAtGaps(texts, {"", "", ""}, {1.0, 1.0, 1.0});
        pieces[0].drop = 2;
        for (size_t i = 0; i < pieces.size(); ++i) pieces[i].name = "C" + std::to_string(i);
        std::map<std::string, std::string> records{{"C1", B}, {"C2", texts[1]}, {"C3", texts[2]}};
        std::vector<ts::certainty::Site> sites;
        const size_t changed = ts::giveUpHeldTwice(pieces, texts, judged, sites, 1 + turned);
        check(changed == (missing ? 0u : 1u) && (missing ? texts[0].size() == 211 + 100 + 527 : texts[0] == B) && judged == texts, "held in two parts: a piece goes when all of its letters stand in records, and stays when one does not");
        const std::string file = (std::filesystem::temp_directory_path() / ("v3emit-parted-" + std::to_string(getpid()) + ".agp")).string();
        ts::AgpGfaStats st;
        std::string err;
        const bool ok = ts::writeAgpV2(file, texts, {"S0", "S1", "S2"}, pieces, "paired-ends", st, err);
        const AgpCheck c = checkAgp(file, texts, {"S0", "S1", "S2"}, records);
        std::filesystem::remove(file);
        check(ok && c.badSeq == 0 && c.badTile == 0 && st.wUnlisted == static_cast<size_t>(missing), "held in two parts: the AGP names contigs alone");
    }
    // A shared piece whose owners have it as their own copy (drop 4): its scaffold gives up the letters that are the end of an arm, and the AGP
    // shows the rest in the copy. The contig of the arm is used once, letter by letter, whichever end the molecules come in by.
    for (int turned = 0; turned < 2; ++turned) {
        const size_t shared = 98;
        const std::string arm = dna(700), piece = arm.substr(arm.size() - shared) + dna(450), f(20, 'N'), D = dna(300), one = turned ? rc(piece) : piece;
        std::vector<std::string> texts{arm, turned ? D + f + one : one + f + D}, judged = texts;
        auto pieces = ts::splitAtGaps(texts, {"", ""}, {1.0, 1.0});
        const size_t x = turned ? 2 : 1;
        for (size_t i = 0; i < pieces.size(); ++i) pieces[i].name = "C" + std::to_string(i);
        pieces[0].ownBack = piece.substr(shared);
        pieces[x].drop = 4;
        (turned ? pieces[x].cutBackSeq : pieces[x].cutFrontSeq) = turned ? one.substr(one.size() - shared) : one.substr(0, shared);
        std::vector<ts::certainty::Site> sites(1);
        sites[0].record = 1;
        sites[0].position = turned ? 5 : texts[1].size() - 5;
        sites[0].written = texts[1][sites[0].position];
        const size_t changed = ts::giveUpHeldTwice(pieces, texts, judged, sites);
        const std::string rest = turned ? rc(piece.substr(shared)) : piece.substr(shared);
        check(changed == 1 && texts[0] == arm && texts[1] == (turned ? D + f + rest : rest + f + D) && judged == texts && sites.size() == 1 && texts[1][sites[0].position] == sites[0].written,
              "own copy instead of a record: the scaffold keeps all but the end of the arm");
        std::map<std::string, std::string> records{{"C0", arm + piece.substr(shared)}, {pieces[3 - x].name, D}};
        const std::string file = (std::filesystem::temp_directory_path() / ("v3emit-spare-" + std::to_string(getpid()) + ".agp")).string();
        ts::AgpGfaStats st;
        std::string err;
        const bool ok = ts::writeAgpV2(file, texts, {"S0", "S1"}, pieces, "paired-ends", st, err);
        const AgpCheck c = checkAgp(file, texts, {"S0", "S1"}, records);
        std::filesystem::remove(file);
        check(ok && c.badSeq == 0 && c.badTile == 0 && c.unknownComp == 0 && c.w == 3 && c.n == 1 && st.wPartner == 1 && st.wUnlisted == 0, "own copy instead of a record: the AGP shows it in the contig that has it");
    }
    // The same piece where a join over it has written it into the middle of a contig, on either strand: no scaffold shows it a second time.
    for (int turned = 0; turned < 2; ++turned) {
        const std::string piece = dna(255), whole = dna(100) + piece + dna(700), D = dna(300), f(20, 'N'), one = turned ? rc(piece) : piece;
        std::vector<std::string> texts{whole, one, D + f + one}, judged = texts;
        auto pieces = ts::splitAtGaps(texts, {"", "", ""}, {1.0, 1.0, 1.0});
        for (size_t i = 0; i < pieces.size(); ++i) pieces[i].name = "C" + std::to_string(i);
        for (const size_t x : {size_t{1}, size_t{3}}) { pieces[x].drop = 4; pieces[x].cutFrontSeq = one.substr(0, 98); }
        std::vector<ts::certainty::Site> sites;
        {
            auto as = pieces;
            auto same = texts, sameJudged = judged;
            auto none = sites;
            ts::giveUpHeldTwice(as, same, sameJudged, none);
            check(!same[1].empty() && same[2].size() > D.size() + f.size(), "a shared piece that stands inside a contig: without joins over shared pieces the scaffolds keep it");
        }
        const size_t changed = ts::giveUpHeldTwice(pieces, texts, judged, sites, 1, true);
        check(changed == 2 && texts[0] == whole && texts[1].empty() && texts[2] == D && judged == texts, "a shared piece that stands inside a contig: its scaffolds give it up");
        const std::vector<size_t> kept = ts::dropEmptyScaffolds(pieces, texts, sites);
        check(kept == std::vector<size_t>({0, 2}) && pieces[1].drop == 3 && pieces[3].drop == 4, "a shared piece that stands inside a contig: the scaffold that was nothing else goes");
    }
    {   // The circles stand in the order of the texts, and the pieces that are no record are not among them.
        auto pieces = ts::splitAtGaps({dna(300), dna(400), dna(500), dna(600)}, {"", "_plas_circular", "_chr_circular", ""}, {1.0, 1.0, 1.0, 1.0});
        pieces[2].drop = 2;
        check(ts::circlesOf(pieces, {3, 1, 0}) == std::vector<char>({0, 1, 0}) && ts::circlesOf(pieces, {1, 0, 3}) == std::vector<char>({1, 0, 0}), "circles are named in the order of the texts");
    }
    // P-lines: a piece that is exactly its own gap-free walk gets one, named as the record.
    {
        const int kp = 31;
        const std::string u0 = dna(200), u1 = dna(150);
        const ts::UnitigGraph g = tinyGraph({{u0, 60.0}, {u1, 180.0}}, kp);
        ts::GfaPath path;
        path.oriented = {0 << 1, 1 << 1};
        path.gaps = {0, 5};
        for (int whole = 0; whole < 2; ++whole) {
            const std::string scaf = u0 + "NNNNN" + (whole ? u1 : u1.substr(kp - 1));
            auto pieces = ts::splitAtGaps({scaf}, {"_chr"}, {1.0});
            for (size_t j = 0; j < pieces.size(); ++j) pieces[j].name = "NODE_" + std::to_string(j + 1);
            ts::AgpGfaStats st;
            const auto paths = ts::contigPathsV2({scaf}, {path}, g, pieces, st);
            bool spelled = true;
            for (const auto& p : paths) {
                const size_t j = static_cast<size_t>(std::stoul(p.name.substr(5))) - 1;
                spelled = spelled && ts::spellWalk(p.oriented, g) == pieces[j].seq;
            }
            if (!whole)
                check(paths.size() == 1 && paths[0].name == "NODE_1" && st.pEmitted == 1 && st.pDropped == 1 && spelled,
                      "fix 26 on: P-line for the piece its walk spells; the k-1-short piece is dropped");
            else
                check(paths.size() == 2 && st.pEmitted == 2 && st.pDropped == 0 && spelled,
                      "fix 26 on: with the whole-flank render both pieces get exact P-lines");
        }
    }
}

// The bases no record of their own holds: every row names the first record that has them, as they are or else turned -- as a plain
// search from record to record says, for any number of threads.
void testAgpLost() {
    size_t found = 0, turned = 0, unlisted = 0, brief = 0, twice = 0, wrong = 0, differ = 0;
    const std::string file = (std::filesystem::temp_directory_path() / ("v3emit-lost-" + std::to_string(getpid()) + ".agp")).string();
    for (int round = 0; round < 200; ++round) {
        std::vector<std::string> pool, sc, names;
        for (int i = 0; i < 6; ++i) pool.push_back(dna(1 + rng() % (i < 2 ? 40 : 300)));
        auto text = [&](size_t n) { std::string x; while (x.size() < n) { const std::string& u = pool[rng() % pool.size()]; x += rng() % 3 ? rng() % 2 ? u : rc(u) : dna(1 + rng() % 120); } return x; };
        for (int i = 0; i < 12; ++i) {
            std::string x = text(1 + rng() % 500);
            while (rng() % 3) { const std::string more = text(1 + rng() % 400); x += std::string(1 + rng() % 30, 'N') + more; }
            sc.push_back(x);
            names.push_back("S" + std::to_string(i));
        }
        auto pieces = ts::splitAtGaps(sc, std::vector<std::string>(sc.size(), "_chr"), std::vector<double>(sc.size(), 1.0));
        std::vector<std::string> lost;             // in the order of the rows
        for (size_t i = 0; i < pieces.size(); ++i) {
            auto& q = pieces[i];
            q.name = "P" + std::to_string(i);
            if (rng() % 3 == 0) { q.drop = 1; lost.push_back(q.seq); continue; }
            const size_t f = rng() % 3 ? 0 : rng() % q.seq.size(), b = rng() % 3 ? 0 : rng() % (q.seq.size() - f);
            q.cutFrontSeq = q.seq.substr(0, f);
            q.cutBackSeq = q.seq.substr(q.seq.size() - b);
            q.seq = q.seq.substr(f, q.seq.size() - f - b);
            if (f) lost.push_back(q.cutFrontSeq);
            if (b) lost.push_back(q.cutBackSeq);
        }
        std::vector<std::string> want;             // record, first base, strand; "-" when no record has them
        for (const std::string& x : lost) {
            std::string row = "-";
            size_t places = 0;
            for (int minus = 0; minus < 2 && row == "-"; ++minus) for (const auto& q : pieces) {
                const size_t at = q.drop ? std::string::npos : q.seq.find(minus ? rc(x) : x);
                if (at == std::string::npos) continue;
                if (!places++) row = q.name + " " + std::to_string(at + 1) + (minus ? " -" : " +");
            }
            want.push_back(row);
            brief += x.size() < 32; twice += places > 1; unlisted += row == "-"; found += row.back() == '+'; turned += row != "-" && row.back() == '-';
        }
        std::string first;
        for (const int threads : {1, 3, 8}) {
            ts::AgpGfaStats st;
            std::string err, l, all;
            if (!ts::writeAgpV2(file, sc, names, pieces, "paired-ends", st, err, threads)) ++wrong;
            std::ifstream in(file);
            size_t next = 0;
            while (std::getline(in, l)) {
                all += l + "\n";
                std::istringstream is(l);
                std::string o, b, e, part, type, comp, from, to, strand;
                is >> o >> b >> e >> part >> type >> comp >> from >> to >> strand;
                if (l[0] == '#' || type != "W") continue;
                const bool none = comp.find("_unlisted_") != std::string::npos;
                const auto& own = none ? pieces[0] : pieces[std::stoul(comp.substr(1))];
                const size_t begin = std::stoul(b) - 1;
                if (!none && names[own.scaffold] == o && own.objBegin + own.cutFrontSeq.size() == begin) continue;   // the record itself
                const std::string row = none ? "-" : comp + " " + from + " " + strand;
                wrong += next >= want.size() || row != want[next];
                ++next;
            }
            wrong += next != want.size();
            if (threads == 1) first = all; else differ += all != first;
        }
    }
    std::filesystem::remove(file);
    std::printf("     lost texts: found %zu, turned %zu, in no record %zu; under 32 bases %zu, in several records %zu\n", found, turned, unlisted, brief, twice);
    check(wrong == 0, "fix 26 on: lost bases point at the first record that holds them, " + std::to_string(wrong) + " rows do not");
    check(differ == 0, "fix 26 on: the same rows for 1, 3 and 8 threads");
    check(found > 100 && turned > 100 && unlisted > 100 && brief > 100 && twice > 100, "fix 26 on: every kind of lost text was there");
}

void testStats() {
    ts::AssemblyReport rep;
    ts::computeContigStats({"ACGT", "ACGT", "AAAA", "CCC"}, {"ACGTNACGT", "AAAANNNNNNNNNNNCCC"}, rep);
    check(rep.contigPieces == 4 && rep.scaffoldGaps == 2 && rep.contigTotal == 15 && rep.contigLargest == 4 &&
              rep.contigN50 == 4,
          "fix 17: stats from the written records; a 1-N run counts as a gap");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_FIXES", "0", 1);   // 1.4.0: unset would follow the default umbrella (on)
    testDedup();
    testBoundarySafe();
    testCopyGuard();
    testSplitPost();
    testAgpV2();
    testAgpLost();
    testStats();
    std::printf("test_v3_emit_post: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
