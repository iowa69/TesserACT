// v1.8 evaluation-completion (review items 4 to 9): the open items of the evaluator,
// each behind its own flag (src/v18_flags.h EvalRules), default off, each tested on and off.
//
//   evaluation-4  LINK_ALL         the linkage pass maps every read pair and uses the unscaled floors
//                 PARITY_UNKNOWN   a strict break in a stretch with an unmeasured step is PARITY_UNKNOWN, not odd or even
//                 R10              census R10: REFUTED only when all break conditions hold, else FLAGGED
//   evaluation-5  ARMS             bubble-arm composite rows; the junction rows reconciled with the allele-site table
//   evaluation-6  COMPOSITE        composite core rows over several unitigs; a pair span must dominate PA and AP
//   evaluation-7  EVENTS           rows merged into events (evaluation.events.tsv, summary, report.json)
//   evaluation-8  GRAPH_NA         refuted is n/a without a graph; a SPAdes FASTG with contigs.paths is a graph
//   evaluation-9  GC_FIT_LONG      the GC fit uses contigs of at least 20 kb
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>
#include <zlib.h>

#include "envflags.h"
#include "evaluate.h"
#include "gfa.h"
#include "graph.h"
#include "report.h"
#include "seqio.h"
#include "test_env.h"
#include "v18_flags.h"

using namespace ts;
namespace fs = std::filesystem;

namespace {

int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}
bool has(const std::string& hay, const std::string& needle) { return hay.find(needle) != std::string::npos; }
std::string slurp(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}
void spit(const fs::path& p, const std::string& text, bool executable = false) {
    { std::ofstream out(p, std::ios::binary); out << text; }
    if (executable) ::chmod(p.c_str(), 0755);
}

std::mt19937 rng(20261216);
std::string randomSeq(size_t n) {
    static const char* b = "ACGT";
    std::string s(n, 'A');
    for (char& c : s) c = b[rng() & 3];
    return s;
}
char otherBase(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

constexpr int K = 31;
constexpr size_t OV = K - 1;

const evaluate::Junction* row(const evaluate::Detail& d, const std::string& kind, int nth = 0) {
    for (const evaluate::Junction& j : d.junctions)
        if (j.kind == kind && nth-- == 0) return &j;
    return nullptr;
}
size_t kindCount(const std::vector<evaluate::Junction>& v, const std::string& kind) {
    size_t n = 0;
    for (const evaluate::Junction& j : v) n += j.kind == kind ? 1 : 0;
    return n;
}
std::string value(const evaluate::Detail& d, const std::string& key) {
    for (const auto& kv : d.summary) if (kv.first == key) return kv.second;
    return "<absent>";
}

// ---- SAM by hand -----------------------------------------------------------------------------------

// One read: `pos` 0-based, a CIGAR of the shape "100M", "70M30S" or "30S70M", the contig's bases at the aligned
// positions except where `flips` names a position (the other base there); clipped bases are random.
struct Read {
    size_t pos = 0;
    std::string cigar = "100M";
    std::vector<size_t> flips;
};

struct Sam {
    std::string contig, name;
    std::string text;
    int n = 0;
    Sam(const std::string& nm, const std::string& c) : contig(c), name(nm) {
        text = "@HD\tVN:1.6\n@SQ\tSN:" + nm + "\tLN:" + std::to_string(c.size()) + "\n";
    }
    static void split(const std::string& cig, size_t& left, size_t& mid, size_t& right) {
        left = mid = right = 0;
        size_t i = 0;
        const size_t a = std::strtoul(cig.c_str(), nullptr, 10);
        while (i < cig.size() && cig[i] >= '0' && cig[i] <= '9') ++i;
        if (cig[i] == 'S') {   // nS mM
            left = a;
            ++i;
            mid = std::strtoul(cig.c_str() + i, nullptr, 10);
        } else {               // mM or mM nS
            mid = a;
            ++i;
            if (i < cig.size()) right = std::strtoul(cig.c_str() + i, nullptr, 10);
        }
    }
    std::string seqOf(const Read& r) const {
        size_t l, m, rr;
        split(r.cigar, l, m, rr);
        const std::string behind = randomSeq(rr);
        std::string s = randomSeq(l) + contig.substr(r.pos, m) + behind;
        for (size_t f : r.flips)
            if (f >= r.pos && f < r.pos + m) s[l + (f - r.pos)] = otherBase(s[l + (f - r.pos)]);
        return s;
    }
    size_t alignedEnd(const Read& r) const {
        size_t l, m, rr;
        split(r.cigar, l, m, rr);
        return r.pos + m;
    }
    void pair(const Read& a, const Read& b, int mapq = 60) {
        const std::string q = "q" + std::to_string(n++);
        const long tlen = static_cast<long>(alignedEnd(b)) - static_cast<long>(a.pos);
        for (int which = 0; which < 2; ++which) {
            const Read& r = which == 0 ? a : b;
            const Read& m = which == 0 ? b : a;
            const std::string s = seqOf(r);
            text += q + "\t" + (which == 0 ? "99" : "147") + "\t" + name + "\t" + std::to_string(r.pos + 1) + "\t" + std::to_string(mapq) + "\t" +
                    r.cigar + "\t=\t" + std::to_string(m.pos + 1) + "\t" + std::to_string(which == 0 ? tlen : -tlen) + "\t" + s + "\t" +
                    std::string(s.size(), 'I') + "\n";
        }
    }
    // a read whose mate is not on this contig: it contributes to one site only
    void solo(const Read& r, int mapq = 60) {
        const std::string s = seqOf(r);
        text += "s" + std::to_string(n++) + "\t0\t" + name + "\t" + std::to_string(r.pos + 1) + "\t" + std::to_string(mapq) + "\t" + r.cigar +
                "\t*\t0\t0\t" + s + "\t" + std::string(s.size(), 'I') + "\n";
    }
};

evaluate::Input inputOf(const std::vector<std::string>& names, const std::vector<std::string>& seqs, const fs::path& out) {
    evaluate::Input in;
    in.outDir = out.string();
    in.names = &names;
    in.seqs = &seqs;
    in.k = K;
    in.threads = 1;
    return in;
}

evaluate::Result runSam(const evaluate::Input& in, const std::string& sam, const fs::path& dir, evaluate::Detail& d,
                        const std::function<void(evaluate::Options&)>& tune = nullptr) {
    const fs::path f = dir / "t.sam";
    spit(f, sam);
    evaluate::Options o;
    o.samPath = f.string();
    o.verbose = false;
    o.writeFiles = false;
    if (tune) tune(o);
    return evaluate::evaluateAssembly(in, o, &d);
}

// ---- 1. the flags ----------------------------------------------------------------------------------------

void flags() {
    testenv::clearTesseractEnv();
    const char* names[] = {"TESSERACT_EVAL_LINK_ALL", "TESSERACT_EVAL_PARITY_UNKNOWN", "TESSERACT_EVAL_R10", "TESSERACT_EVAL_ARMS",
                           "TESSERACT_EVAL_COMPOSITE", "TESSERACT_EVAL_EVENTS", "TESSERACT_EVAL_GRAPH_NA", "TESSERACT_EVAL_GC_FIT_LONG"};
    check(!v18::evalRules().any(), "flags: all off with an empty environment");
    const auto base = v18::evalEffective();
    check(static_cast<int>(base.size()) == v18::kEvalFlagCount, "flags: eight flags listed");
    for (size_t i = 0; i < 8; ++i) {
        const env::Spec* s = env::find(names[i]);
        check(s && s->kind == env::Kind::Binary, std::string(names[i]) + " is a registered 0/1 flag");
        setenv(names[i], "1", 1);
        const auto rows = v18::evalEffective();
        bool only = rows.size() == base.size();
        for (size_t j = 0; only && j < rows.size(); ++j) only = (j == i) ? rows[j].second == "1" : rows[j].second == "0";
        check(only && v18::evalRules().any(), std::string(names[i]) + "=1 changes its own field only");
        setenv(names[i], "0", 1);
        check(v18::evalEffective() == base, std::string(names[i]) + "=0 reads as unset");
        unsetenv(names[i]);
    }
    setenv("TESSERACT_EVAL_COMPLETE", "1", 1);
    const v18::EvalRules all = v18::evalRules();
    check(all.linkAll && all.parityUnknown && all.r10 && all.arms && all.composite && all.events && all.graphNa && all.gcFitLong,
          "flags: TESSERACT_EVAL_COMPLETE=1 switches all eight on");
    evaluate::Options o;
    evaluate::applyEvalRules(o);
    check(o.linkAll && o.parityUnknown && o.r10 && o.arms && o.composite && o.events && o.graphNa && o.gcFitLong, "flags: applyEvalRules copies them into Options");
    testenv::clearTesseractEnv();
    evaluate::Options off;
    evaluate::applyEvalRules(off);
    check(!off.linkAll && !off.parityUnknown && !off.r10 && !off.arms && !off.composite && !off.events && !off.graphNa && !off.gcFitLong,
          "flags: Options stay off with an empty environment");
}

// ---- 2. the linkage fixtures -----------------------------------------------------------------------------

// Two sites 150 bp apart on a 2000 bp contig; templates by allele pair. `solos` pad the minor allele of each site to
// the candidate-site bar without adding a template that is informative for both.
struct Link2 {
    std::string contig = randomSeq(2000);
    size_t s1 = 800, s2 = 950;
    Sam sam{"ctg", contig};
    void templ(bool a1, bool a2, int count) {
        for (int i = 0; i < count; ++i) {
            Read r1, r2;
            r1.pos = 750 + static_cast<size_t>(i % 20);
            r2.pos = 900 + static_cast<size_t>(i % 20);
            if (a1) r1.flips.push_back(s1);
            if (a2) r2.flips.push_back(s2);
            sam.pair(r1, r2);
        }
    }
    void soloAt(size_t site, bool alt, int count) {
        for (int i = 0; i < count; ++i) {
            Read r;
            r.pos = site - 50 + static_cast<size_t>(i % 10);
            if (alt) r.flips.push_back(site);
            sam.solo(r);
        }
    }
};

void linkageFlags(const fs::path& dir) {
    // ---- evaluation-4 R10 ----
    {
        // a clean chimera, then a skewed one (RA = 40, AR = 6: min < 0.2 x max)
        for (int skewed = 0; skewed < 2; ++skewed) {
            Link2 f;
            f.templ(false, true, 40);
            f.templ(true, false, skewed ? 6 : 40);
            if (skewed) { f.soloAt(f.s1, true, 40); f.soloAt(f.s1, false, 40); f.soloAt(f.s2, false, 40); f.soloAt(f.s2, true, 40); }
            const std::vector<std::string> names = {"ctg"}, seqs = {f.contig};
            const evaluate::Input in = inputOf(names, seqs, dir);
            evaluate::Detail off, on;
            const evaluate::Result ro = runSam(in, f.sam.text, dir, off);
            const evaluate::Result rn = runSam(in, f.sam.text, dir, on, [](evaluate::Options& o) { o.r10 = true; });
            const evaluate::Junction* a = row(off, "linkage");
            const evaluate::Junction* b = row(on, "linkage");
            const std::string tag = skewed ? "R10 skewed: " : "R10 clean: ";
            check(a && a->verdict == "REFUTED", tag + "flag off, the odd-parity hit is REFUTED");
            if (!skewed) {
                check(b && b->verdict == "REFUTED" && has(b->note, "r10_break") && rn.linkageBreaks == 1 && rn.verdict == "SUSPECT",
                      tag + "flag on, every condition holds: still a REFUTED break (" + (b ? b->note : "no row") + ")");
            } else {
                check(b && b->verdict == "FLAGGED" && has(b->note, "skewed") && rn.linkageFlagged == 1 && rn.linkageBreaks == 0 && rn.breakpoints == 0,
                      tag + "flag on, RA 40 against AR 6: FLAGGED, no break (" + (b ? b->verdict + " " + b->note : "no row") + ")");
                check(rn.verdict == "REVIEW" && rn.readSupportedN50 == 2000 && ro.readSupportedN50 < 2000,
                      tag + "FLAGGED is a REVIEW reason and no cut (" + rn.verdict + ")");
                check(on.contigs.size() == 1 && on.contigs[0].status == "REVIEW" && off.contigs[0].status == "SUSPECT",
                      tag + "the contig is REVIEW with the flag (SUSPECT without), never PASS");
                const size_t tf = rn.json.find("\"top_findings\"");
                check(tf != std::string::npos && rn.json.find("\"FLAGGED\"", tf) < tf + 120,
                      tag + "report.json top_findings lists the FLAGGED row");
            }
        }
        // a break near a contig end: both sides must keep 500 bp
        const std::string contig = randomSeq(1200);
        Sam sam("ctg", contig);
        auto t = [&](bool a1, bool a2, int n) {
            for (int i = 0; i < n; ++i) {
                Read r1, r2;
                r1.pos = 50 + static_cast<size_t>(i % 20);
                r2.pos = 200 + static_cast<size_t>(i % 20);
                if (a1) r1.flips.push_back(100);
                if (a2) r2.flips.push_back(250);
                sam.pair(r1, r2);
            }
        };
        t(false, true, 30);
        t(true, false, 30);
        const std::vector<std::string> names = {"ctg"}, seqs = {contig};
        const evaluate::Input in = inputOf(names, seqs, dir);
        evaluate::Detail off, on;
        runSam(in, sam.text, dir, off);
        runSam(in, sam.text, dir, on, [](evaluate::Options& o) { o.r10 = true; });
        const evaluate::Junction* a = row(off, "linkage");
        const evaluate::Junction* b = row(on, "linkage");
        check(a && a->verdict == "REFUTED" && b && b->verdict == "FLAGGED" && has(b->note, "short_side"),
              "R10: a break 175 bp from the contig end is FLAGGED (short_side) with the flag, REFUTED without it");
    }
    // ---- evaluation-4 parity unknown ----
    {
        // sites 800 and 950 form a strict break; a third site at 1100 has reads (single) but no template informative with 950
        Link2 f;
        f.templ(false, true, 40);
        f.templ(true, false, 40);
        const size_t s3 = 1100;
        for (int i = 0; i < 30; ++i) { Read r; r.pos = s3 - 40 + static_cast<size_t>(i % 10); if (i % 2) r.flips.push_back(s3); f.sam.solo(r); }
        const std::vector<std::string> names = {"ctg"}, seqs = {f.contig};
        const evaluate::Input in = inputOf(names, seqs, dir);
        evaluate::Detail off, on;
        const evaluate::Result ro = runSam(in, f.sam.text, dir, off);
        const evaluate::Result rn = runSam(in, f.sam.text, dir, on, [](evaluate::Options& o) { o.parityUnknown = true; });
        const evaluate::Junction* a = row(off, "linkage");
        const evaluate::Junction* b = row(on, "linkage");
        check(ro.linkageUnmeasured >= 1 && a && a->verdict == "REFUTED", "parity: flag off, the stretch with an unmeasured step is called odd: REFUTED");
        check(b && b->verdict == "PARITY_UNKNOWN" && has(b->note, "unmeasured_steps=") && rn.linkageParityUnknown == 1 && rn.linkageBreaks == 0 && rn.breakpoints == 0,
              "parity: flag on, the same stretch is PARITY_UNKNOWN (" + (b ? b->verdict + " " + b->note : "no row") + ")");
        check(rn.verdict == "REVIEW" && rn.readSupportedN50 == 2000, "parity: PARITY_UNKNOWN is REVIEW and no cut (" + rn.verdict + ")");
        bool reason = false;
        for (const std::string& s : rn.verdictReasons) reason = reason || has(s, "parity is unknown");
        check(reason, "parity: the reason is listed");
    }
    // ---- evaluation-4 R10: a site pair straddling the break is linked ----
    {
        // sites 800, 880 (alt reads present) and 950: (800,880) and (880,950) are linked, (880,950) breaks nothing, but
        // build a break at (880, 950) while (800, 950) is linked
        const std::string contig = randomSeq(2000);
        Sam sam("ctg", contig);
        const size_t a = 800, m = 880, c = 950;
        auto t = [&](size_t p1, std::vector<size_t> f1, size_t p2, std::vector<size_t> f2, int n) {
            for (int i = 0; i < n; ++i) {
                Read r1, r2;
                r1.pos = p1 + static_cast<size_t>(i % 8);
                r2.pos = p2 + static_cast<size_t>(i % 8);
                r1.flips = f1;
                r2.flips = f2;
                sam.pair(r1, r2);
            }
        };
        // (a, m): linked, with both alleles
        t(765, {}, 840, {}, 30);
        t(765, {a}, 840, {m}, 30);
        // (m, c): a strict break
        t(800, {}, 920, {c}, 25);
        t(800, {m}, 920, {}, 25);
        // (a, c): linked
        t(765, {}, 920, {}, 30);
        t(765, {a}, 920, {c}, 30);
        const std::vector<std::string> names = {"ctg"}, seqs = {contig};
        const evaluate::Input in = inputOf(names, seqs, dir);
        evaluate::Detail off, on;
        runSam(in, sam.text, dir, off);
        runSam(in, sam.text, dir, on, [](evaluate::Options& o) { o.r10 = true; });
        const evaluate::Junction* x = row(off, "linkage");
        const evaluate::Junction* y = row(on, "linkage");
        check(x && x->verdict == "REFUTED", "R10 linked-across: flag off, the break between 880 and 950 is REFUTED");
        check(y && y->verdict == "FLAGGED" && has(y->note, "direct_pair_linked"),
              "R10 linked-across: flag on, 800-950 are linked across the break: FLAGGED (" + (y ? y->verdict + " " + y->note : "no row") + ")");
    }
}

// ---- 3. a graph: one collapsed repeat X between two entries and two exits ---------------------------------

struct Rep {
    std::string a = randomSeq(700), b = randomSeq(700), x = randomSeq(200), c = randomSeq(700), d = randomSeq(700);
    UnitigGraph g;
    std::vector<GfaPath> paths;
    std::vector<std::string> names, seqs;
    Rep() {
        if (a.back() == b.back()) b.back() = otherBase(b.back());
        if (c.front() == d.front()) d.front() = otherBase(d.front());
        g.setK(K);
        const uint32_t ua = node(a + x.substr(0, OV), 50), ub = node(b + x.substr(0, OV), 50), ux = node(x, 100);
        const uint32_t uc = node(x.substr(x.size() - OV) + c, 50), ud = node(x.substr(x.size() - OV) + d, 50);
        link(ua, 1, ux, 0);
        link(ub, 1, ux, 0);
        link(ux, 1, uc, 0);
        link(ux, 1, ud, 0);
        names = {"fwd"};
        seqs = {a + x + c};
        GfaPath p;
        p.name = "fwd";
        for (uint32_t u : {ua, ux, uc}) p.oriented.push_back(static_cast<uint64_t>(u) << 1);
        p.gaps.assign(3, 0);
        paths.push_back(p);
    }
    uint32_t node(const std::string& seq, double cov) {
        Unitig u;
        u.seq = seq;
        u.coverage = cov;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    void link(uint32_t u, int ue, uint32_t v, int ve) {
        g.nodes[u].ends[ue].push_back({v, static_cast<uint8_t>(ve)});
        g.nodes[v].ends[ve].push_back({u, static_cast<uint8_t>(ue)});
    }
    evaluate::Input input(const fs::path& out) const {
        evaluate::Input in = inputOf(names, seqs, out);
        in.paths = &paths;
        in.graph = &g;
        return in;
    }
};

// Fragments across the core [700, 900): `pp` with both ends the contig's way, `pa` that enter with the contig and leave
// by clipping at the right edge, `ap` that clip at the left edge and leave with the contig.
void corePairs(Sam& sam, int pp, int pa, int ap) {
    for (int i = 0; i < pp; ++i) { Read r1, r2; r1.pos = 640 + static_cast<size_t>(i % 5); r2.pos = 840 + static_cast<size_t>(i % 5); sam.pair(r1, r2); }
    for (int i = 0; i < pa; ++i) { Read r1, r2; r1.pos = 640 + static_cast<size_t>(i % 5); r2.pos = 830; r2.cigar = "70M30S"; sam.pair(r1, r2); }
    for (int i = 0; i < ap; ++i) { Read r1, r2; r1.pos = 700; r1.cigar = "30S70M"; r2.pos = 840 + static_cast<size_t>(i % 5); sam.pair(r1, r2); }
}

void composite(const fs::path& dir) {
    // ---- evaluation-6 pair dominance ----
    Rep f;
    const evaluate::Input in = f.input(dir);
    for (int dominant = 0; dominant < 2; ++dominant) {
        Sam sam("fwd", f.seqs[0]);
        corePairs(sam, dominant ? 24 : 10, 5, 5);
        evaluate::Detail off, on;
        runSam(in, sam.text, dir, off);
        runSam(in, sam.text, dir, on, [](evaluate::Options& o) { o.composite = true; });
        const evaluate::Junction* a = row(off, "core");
        const evaluate::Junction* b = row(on, "core");
        const std::string tag = dominant ? "composite dominant: " : "composite not dominant: ";
        check(a && a->pairSpan == (dominant ? 24u : 10u) && a->span == 0 && a->pa == 5 && a->ap == 5, tag + "the counts are as built (PP " + (a ? std::to_string(a->pairSpan) : "?") + ", PA " + (a ? std::to_string(a->pa) : "?") + ")");
        check(a && a->verdict == "VERIFIED", tag + "flag off: pairs verify the core whatever PA and AP say (" + (a ? a->verdict : "?") + ")");
        if (dominant) check(b && b->verdict == "VERIFIED", tag + "flag on: PP 24 >= 3 x 5, still VERIFIED");
        else check(b && b->verdict == "UNVERIFIED" && b->note == "pair_span_not_dominant", tag + "flag on: PP 10 < 3 x 5: UNVERIFIED, pair_span_not_dominant (" + (b ? b->verdict + " " + b->note : "?") + ")");
    }
    // ---- evaluation-7 events, evaluation-5 reconcile ----
    {
        // PA = AP = 10 by allele at both window-edge bases (699 before, 900 after), PP = 0: veto on the core, a linkage break on the sites
        Sam sam("fwd", f.seqs[0]);
        for (int i = 0; i < 10; ++i) { Read r1, r2; r1.pos = 640 + static_cast<size_t>(i % 5); r2.pos = 840 + static_cast<size_t>(i % 5); r2.flips = {900}; sam.pair(r1, r2); }
        for (int i = 0; i < 10; ++i) { Read r1, r2; r1.pos = 640 + static_cast<size_t>(i % 5); r2.pos = 840 + static_cast<size_t>(i % 5); r1.flips = {699}; sam.pair(r1, r2); }
        evaluate::Detail off, on;
        const evaluate::Result ro = runSam(in, sam.text, dir, off);
        const evaluate::Result rn = runSam(in, sam.text, dir, on, [](evaluate::Options& o) { o.events = true; });
        const evaluate::Junction* core = row(on, "core");
        const evaluate::Junction* lk = row(on, "linkage");
        check(core && core->verdict == "REFUTED" && lk && lk->verdict == "REFUTED", "events: a REFUTED core and a REFUTED linkage row over the same sites");
        check(ro.events == 0 && off.events.empty() && value(off, "events") == "<absent>", "events: flag off: no event, no summary key");
        check(rn.events == 1 && on.events.size() == 1 && rn.eventsRefuted == 1 && on.events[0].rows == 2 && on.events[0].kinds == "core+linkage",
              "events: the two rows are one event (" + std::to_string(rn.events) + " events, kinds " + (on.events.empty() ? "?" : on.events[0].kinds) + ")");
        check(core && lk && core->event == 1 && lk->event == 1 && value(on, "events") == "1" && value(on, "events_refuted") == "1" && value(on, "refuted_events") == "1",
              "events: both rows carry the event id, evaluation.tsv has events and events_refuted");
        check(rn.findings.size() == 1 && has(rn.findings[0], "EVENT REFUTED fwd:"), "events: one finding line for the event (" + std::to_string(rn.findings.size()) + ")");
        check(has(rn.json, "\"events_total\": 1") && has(rn.json, "\"events\": [{") && !has(ro.json, "events_total"), "events: report.json has the event list only with the flag");
        check(has(rn.html, "Events") && !has(ro.html, "<h4>Events</h4>"), "events: report.html lists the event only with the flag");
        // a reconcile on the same data: the core row is confirmed by the allele-site table
    }
    // ---- evaluation-5: the junction rows against the direct allele-site pair ----
    {
        // the core REFUTED by clips (PA = AP = 10, PP = 0). Sites 699, 800 (inside the core), 900: chain steps (699,800) and
        // (800,900) are linked; the direct pair (699,900) is either a break (confirms) or linked (contradicts the veto)
        for (int linked = 0; linked < 2; ++linked) {
            Sam sam("fwd", f.seqs[0]);
            corePairs(sam, 0, 10, 10);
            auto t = [&](size_t p1, std::vector<size_t> f1, size_t p2, std::vector<size_t> f2, int n) {
                for (int i = 0; i < n; ++i) {
                    Read r1, r2;
                    r1.pos = p1 + static_cast<size_t>(i % 8);
                    r2.pos = p2 + static_cast<size_t>(i % 8);
                    r1.flips = f1;
                    r2.flips = f2;
                    sam.pair(r1, r2);
                }
            };
            t(640, {}, 750, {}, 30);               // (699, 800) both ours; read 2 covers 800 only
            t(640, {699}, 750, {800}, 30);         // both other
            t(750, {}, 810, {}, 30);               // (800, 900)
            t(750, {800}, 810, {900}, 30);
            if (linked) { t(640, {}, 810, {}, 30); t(640, {699}, 810, {900}, 30); }
            else { t(640, {}, 810, {900}, 20); t(640, {699}, 810, {}, 20); }
            evaluate::Detail off, on;
            runSam(in, sam.text, dir, off);
            const evaluate::Result rn = runSam(in, sam.text, dir, on, [](evaluate::Options& o) { o.arms = true; });
            const evaluate::Junction* a = row(off, "core");
            const evaluate::Junction* b = row(on, "core");
            const std::string tag = linked ? "reconcile linked: " : "reconcile break: ";
            check(a && a->verdict == "REFUTED" && has(a->note, "veto"), tag + "flag off: the core is REFUTED by the veto (" + (a ? a->verdict + " " + a->note : "?") + ")");
            if (!linked) check(b && b->verdict == "REFUTED" && has(b->note, "linkage_confirms"), tag + "flag on: the allele sites confirm it (" + (b ? b->verdict + " " + b->note : "?") + ")");
            else check(b && b->verdict == "REFUTED" && has(b->note, "linkage_contradicts_the_veto") && rn.refuted >= 1,
                       tag + "flag on: the sites are linked across the core, the veto stays REFUTED and is annotated (" + (b ? b->verdict + " " + b->note : "?") + ")");
        }
    }
    // ---- evaluation-5: a break the chain walked past, with no junction row to confirm it ----
    {
        const std::string contig = randomSeq(2000);
        Sam sam("ctg", contig);
        const size_t a = 800, m = 880, c = 950;
        auto t = [&](size_t p1, std::vector<size_t> f1, size_t p2, std::vector<size_t> f2, int n) {
            for (int i = 0; i < n; ++i) {
                Read r1, r2;
                r1.pos = p1 + static_cast<size_t>(i % 8);
                r2.pos = p2 + static_cast<size_t>(i % 8);
                r1.flips = f1;
                r2.flips = f2;
                sam.pair(r1, r2);
            }
        };
        t(765, {}, 840, {}, 30);  t(765, {a}, 840, {m}, 30);       // (800, 880) linked
        t(800, {}, 920, {}, 30);  t(800, {m}, 920, {c}, 30);       // (880, 950) linked
        t(765, {}, 920, {c}, 20); t(765, {a}, 920, {}, 20);        // (800, 950) a break
        const std::vector<std::string> names = {"ctg"}, seqs = {contig};
        const evaluate::Input in2 = inputOf(names, seqs, dir);
        evaluate::Detail off, on;
        runSam(in2, sam.text, dir, off);
        const evaluate::Result rn = runSam(in2, sam.text, dir, on, [](evaluate::Options& o) { o.arms = true; });
        const evaluate::Junction* lk = row(on, "linkage");
        check(row(off, "linkage") == nullptr, "direct pair: flag off, the chain sees no break and there is no row");
        check(lk && lk->verdict == "FLAGGED" && has(lk->note, "direct_pair") && rn.linkageFlagged == 1 && rn.breakpoints == 0 && rn.verdict != "SUSPECT",
              "direct pair: flag on, the break between 800 and 950 is a FLAGGED row, no cut (" + (lk ? lk->verdict + " " + lk->note : "no row") + ")");
        check(on.contigs.size() == 1 && on.contigs[0].status == "REVIEW", "direct pair: the contig is REVIEW, not PASS");
    }
}

// ---- 4. composite and arm rows from the graph ---------------------------------------------------------------

struct Chain {
    UnitigGraph g;
    std::vector<GfaPath> paths;
    std::vector<std::string> names, seqs;
    uint32_t node(const std::string& s, double cov) {
        Unitig u;
        u.seq = s;
        u.coverage = cov;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    void link(uint32_t u, int ue, uint32_t v, int ve) {
        g.nodes[u].ends[ue].push_back({v, static_cast<uint8_t>(ve)});
        g.nodes[v].ends[ve].push_back({u, static_cast<uint8_t>(ue)});
    }
    void walk(const std::string& name, const std::vector<uint32_t>& steps, const std::string& seq) {
        GfaPath p;
        p.name = name;
        for (uint32_t u : steps) p.oriented.push_back(static_cast<uint64_t>(u) << 1);
        p.gaps.assign(steps.size(), 0);
        paths.push_back(p);
        names.push_back(name);
        seqs.push_back(seq);
    }
    evaluate::Input input(const fs::path& out) const {
        evaluate::Input in = inputOf(names, seqs, out);
        in.paths = &paths;
        in.graph = &g;
        return in;
    }
};

void inventories(const fs::path& dir) {
    const evaluate::Thresholds thr;
    // two cores X1 and X2 joined by a bubble M (two arms): walk P X1 Ma X2 S
    {
        Chain c;
        const std::string x1 = randomSeq(200), x2 = randomSeq(200), pa = randomSeq(300), pb = randomSeq(300), sa = randomSeq(300), sb = randomSeq(300);
        const std::string ma = randomSeq(20), mb = randomSeq(20);
        auto head = [&](const std::string& s) { return s.substr(0, OV); };
        auto tail = [&](const std::string& s) { return s.substr(s.size() - OV); };
        const uint32_t uPa = c.node(pa + head(x1), 40), uPb = c.node(pb + head(x1), 40), uX1 = c.node(x1, 80);
        const uint32_t uMa = c.node(tail(x1) + ma + head(x2), 40), uMb = c.node(tail(x1) + mb + head(x2), 40), uX2 = c.node(x2, 80);
        const uint32_t uSa = c.node(tail(x2) + sa, 40), uSb = c.node(tail(x2) + sb, 40);
        c.link(uPa, 1, uX1, 0); c.link(uPb, 1, uX1, 0);
        c.link(uX1, 1, uMa, 0); c.link(uX1, 1, uMb, 0);
        c.link(uMa, 1, uX2, 0); c.link(uMb, 1, uX2, 0);
        c.link(uX2, 1, uSa, 0); c.link(uX2, 1, uSb, 0);
        const std::string contig = pa + x1 + ma + x2 + sa;
        c.walk("ctg", {uPa, uX1, uMa, uX2, uSa}, contig);
        const evaluate::Input in = c.input(dir);
        const auto plain = evaluate::junctionInventory(in);
        check(plain.size() == 4 + 2, "inventory: 4 links and 2 cores without the flags (" + std::to_string(plain.size()) + ")");
        const auto comp = evaluate::junctionInventory(in, false, true, thr);
        size_t n = 0;
        const evaluate::Junction* cj = nullptr;
        for (const auto& j : comp) if (j.kind == "composite") { ++n; cj = &j; }
        check(n == 1 && cj && cj->core && cj->start == 300 && cj->segmentIds.size() == 5,
              "inventory: composite on, one composite row over X1 .. X2 from 300 (" + std::to_string(n) + ", start " + (cj ? std::to_string(cj->start) : "?") + ")");
        check(cj && cj->end == 720, "inventory: the composite window is [300, 720) (" + (cj ? std::to_string(cj->end) : "?") + ")");
        evaluate::Thresholds tight;
        tight.compositeMaxLength = 300;
        check(kindCount(evaluate::junctionInventory(in, false, true, tight), "composite") == 0, "inventory: a composite window over compositeMaxLength is not emitted");
        const auto armsOnly = evaluate::junctionInventory(in, true, false, thr);
        check(kindCount(armsOnly, "arm") == 0 && kindCount(armsOnly, "composite") == 0, "inventory: one bubble arm is no arm pair: no arm row");
        check(kindCount(plain, "composite") == 0 && kindCount(plain, "arm") == 0, "inventory: no composite or arm row without the flags");
    }
    // two bubbles M and N with two plain unitigs between: walk S M Q R N T; the arm pair spans 4 unitigs
    {
        Chain c;
        const std::string sSeq = randomSeq(300), tSeq = randomSeq(300), q = randomSeq(150), r = randomSeq(150);
        const std::string ma = randomSeq(20), mb = randomSeq(20), na = randomSeq(20), nb = randomSeq(20);
        auto tail = [&](const std::string& s) { return s.substr(s.size() - OV); };
        auto head = [&](const std::string& s) { return s.substr(0, OV); };
        const uint32_t uS = c.node(sSeq, 40);
        const uint32_t uMa = c.node(tail(sSeq) + ma + head(q), 20), uMb = c.node(tail(sSeq) + mb + head(q), 20);
        const uint32_t uQ = c.node(q, 40), uR = c.node(tail(q) + r, 40);
        const uint32_t uNa = c.node(tail(r) + na + head(tSeq), 20), uNb = c.node(tail(r) + nb + head(tSeq), 20);
        const uint32_t uT = c.node(tSeq, 40);
        c.link(uS, 1, uMa, 0); c.link(uS, 1, uMb, 0);
        c.link(uMa, 1, uQ, 0); c.link(uMb, 1, uQ, 0);
        c.link(uQ, 1, uR, 0);
        c.link(uR, 1, uNa, 0); c.link(uR, 1, uNb, 0);
        c.link(uNa, 1, uT, 0); c.link(uNb, 1, uT, 0);
        const std::string contig = sSeq + ma + q + r.substr(0) + na + tSeq;
        // the walk spells: S, Ma (overlap OV), Q, R, Na, T
        std::string spelled = sSeq;
        for (uint32_t u : {uMa, uQ, uR, uNa, uT}) spelled += c.g.nodes[u].seq.substr(OV);
        c.walk("ctg", {uS, uMa, uQ, uR, uNa, uT}, spelled);
        const evaluate::Input in = c.input(dir);
        evaluate::Thresholds thr2;
        const auto plain = evaluate::junctionInventory(in);
        const auto arms = evaluate::junctionInventory(in, true, false, thr2);
        size_t n = 0;
        const evaluate::Junction* aj = nullptr;
        for (const auto& j : arms) if (j.kind == "arm") { ++n; aj = &j; }
        check(plain.size() == 5 && n == 1 && aj, "arms: five links without the flag; with it one arm row (" + std::to_string(n) + ")");
        if (aj) {
            // from the first base after Ma's own stretch to the first own base of Na
            check(aj->core && aj->segmentIds.size() == 4 && aj->start < aj->end && aj->coreLen == aj->end - aj->start,
                  "arms: the row spans Ma .. Na over 4 unitigs, window " + std::to_string(aj->start) + "-" + std::to_string(aj->end));
        }
        (void)contig;
    }
}

// ---- 5. no graph: n/a ---------------------------------------------------------------------------------------

void graphNa(const fs::path& dir) {
    Rep f;
    Sam sam("fwd", f.seqs[0]);
    corePairs(sam, 10, 0, 0);
    evaluate::Input in = inputOf(f.names, f.seqs, dir);   // no graph
    evaluate::Detail off, on;
    const evaluate::Result ro = runSam(in, sam.text, dir, off);
    const evaluate::Result rn = runSam(in, sam.text, dir, on, [](evaluate::Options& o) { o.graphNa = true; });
    check(value(off, "refuted") == "<absent>" || value(off, "refuted") == "0", "graph n/a: flag off, refuted is the number 0 without a graph (" + value(off, "refuted") + ")");
    check(value(on, "refuted") == "n/a" && value(on, "verified") == "n/a" && value(on, "junctions") == "n/a" && value(on, "graph_used") == "0",
          "graph n/a: flag on, no refuted, verified or junction number without a graph (" + value(on, "refuted") + ")");
    check(has(rn.json, "\"refuted\": null") && has(rn.json, "\"graph_used\": false") && has(ro.json, "\"refuted\": 0"),
          "graph n/a: report.json has null with the flag and 0 without");
    check(has(rn.html, "n/a") && !has(ro.html, "no graph, so no junction"), "graph n/a: report.html says n/a with the flag only");
    // with a graph: numbers
    const evaluate::Input ig = f.input(dir);
    evaluate::Detail with;
    runSam(ig, sam.text, dir, with, [](evaluate::Options& o) { o.graphNa = true; });
    check(value(with, "refuted") == "0" && value(with, "graph_used") == "1", "graph n/a: with a graph the numbers stay (" + value(with, "refuted") + ")");
}

// ---- 6. GC fit on the long contigs ---------------------------------------------------------------------------

void gcFit(const fs::path& dir) {
    const std::string longContig = randomSeq(26000), shortContig = randomSeq(1600);
    const std::vector<std::string> names = {"long", "short"}, seqs = {longContig, shortContig};
    std::string sam = "@HD\tVN:1.6\n@SQ\tSN:long\tLN:26000\n@SQ\tSN:short\tLN:1600\n";
    int n = 0;
    auto add = [&](const std::string& nm, const std::string& contig, size_t pos) {
        const std::string q = "r" + std::to_string(n++);
        const std::string s = contig.substr(pos, 100);
        sam += q + "\t0\t" + nm + "\t" + std::to_string(pos + 1) + "\t60\t100M\t*\t0\t0\t" + s + "\t" + std::string(100, 'I') + "\n";
    };
    for (size_t p = 0; p + 100 <= 26000; p += 100) add("long", longContig, p);
    for (size_t p = 0; p + 100 <= 1600; p += 25) add("short", shortContig, p);
    const evaluate::Input in = inputOf(names, seqs, dir);
    evaluate::Detail off, on;
    const evaluate::Result ro = runSam(in, sam, dir, off);
    const evaluate::Result rn = runSam(in, sam, dir, on, [](evaluate::Options& o) { o.gcFitLong = true; });
    check(ro.gcFitWindows == 69 && !ro.gcFitLong, "gc fit: flag off, the fit uses the windows of every contig (" + std::to_string(ro.gcFitWindows) + ")");
    check(rn.gcFitWindows == 65 && rn.gcFitLong && rn.gcFitWindows < ro.gcFitWindows, "gc fit: flag on, only the windows of the 26 kb contig (" + std::to_string(rn.gcFitWindows) + ")");
    check(value(on, "gc_fit_windows") != "<absent>" && value(off, "gc_fit_windows") == "<absent>", "gc fit: the summary key exists with the flag only");
    // with no contig that long, every window
    const std::vector<std::string> n2 = {"short"}, s2 = {shortContig};
    std::string sam2 = "@HD\tVN:1.6\n@SQ\tSN:short\tLN:1600\n";
    sam = sam2;
    n = 0;
    for (size_t p = 0; p + 100 <= 1600; p += 25) add("short", shortContig, p);
    const evaluate::Input in2 = inputOf(n2, s2, dir);
    evaluate::Detail d2;
    const evaluate::Result r2 = runSam(in2, sam, dir, d2, [](evaluate::Options& o) { o.gcFitLong = true; });
    check(!r2.gcFitLong && r2.gcFitWindows == 4, "gc fit: no contig of 20 kb: the fit falls back to every window (" + std::to_string(r2.gcFitWindows) + ")");
}

// ---- 7. LINK_ALL with a stand-in mapper ------------------------------------------------------------------------

void linkAll(const fs::path& dir) {
    Link2 f;
    f.templ(false, true, 40);
    f.templ(true, false, 40);
    const fs::path bin = dir / "bin";
    fs::create_directories(bin);
    const fs::path sam = dir / "fixed.sam", log = dir / "mapper.log";
    spit(sam, f.sam.text);
    // the stand-in counts the lines it is fed and answers with the prepared alignments
    spit(bin / "minimap2", "#!/bin/sh\nn=$(wc -l)\necho $n >> '" + log.string() + "'\ncat '" + sam.string() + "'\n", true);
    // a library of 400 pairs of 100 bp over a 2000 bp contig: 40x
    const fs::path r1 = dir / "R1.fq", r2 = dir / "R2.fq";
    {
        std::ofstream a(r1), b(r2);
        for (int i = 0; i < 400; ++i) {
            const std::string s = randomSeq(100), t = randomSeq(100);
            a << "@p" << i << "/1\n" << s << "\n+\n" << std::string(100, 'I') << "\n";
            b << "@p" << i << "/2\n" << t << "\n+\n" << std::string(100, 'I') << "\n";
        }
    }
    Library lib;
    lib.r1 = r1.string();
    lib.r2 = r2.string();
    const std::vector<Library> libs = {lib};
    const std::vector<std::string> names = {"ctg"}, seqs = {f.contig};
    evaluate::Input in = inputOf(names, seqs, dir);
    in.libraries = &libs;
    auto lines = [&]() {
        std::vector<long> v;
        std::istringstream s(slurp(log));
        long x;
        while (s >> x) v.push_back(x);
        return v;
    };
    for (int all = 0; all < 2; ++all) {
        fs::remove(log);
        evaluate::Options o;
        o.mapper = (bin / "minimap2").string();
        o.targetDepth = 10;   // a quarter of the 40x library
        o.verbose = false;
        o.writeFiles = false;
        o.linkAll = all == 1;
        evaluate::Detail d;
        const evaluate::Result r = evaluate::evaluateAssembly(in, o, &d);
        const std::vector<long> v = lines();
        check(r.readAudit && v.size() == 2, std::string(all ? "link all: " : "link sampled: ") + "two mapper runs (" + std::to_string(v.size()) + ")");
        if (v.size() == 2) {
            check(std::llabs(v[0] - 800) <= 16, "pass 1 is fed a quarter of the 3200 lines (" + std::to_string(v[0]) + ")");
            check(all ? v[1] == 3200 : v[1] == v[0],
                  std::string(all ? "link all: " : "link sampled: ") + "pass 2 feeds " + std::to_string(v[1]) + " lines against " + std::to_string(v[0]) + " in pass 1");
        }
        check(std::fabs(r.linkageFraction - (all ? 1.0 : r.sampledFraction)) < 1e-9, std::string(all ? "link all: " : "link sampled: ") + "linkage_fraction is " + std::to_string(r.linkageFraction));
    }
}

// ---- 8. SPAdes: a FASTG graph and contigs.paths --------------------------------------------------------------

void spades(const fs::path& dir) {
    // SPAdes edges overlap by its k (here 31): e1 -> {e2, e3}, e2 and e3 -> e4, a bubble; contig = e1 e2 e4
    const size_t k = 31;
    const std::string s1 = randomSeq(300), b2 = randomSeq(60), b3 = randomSeq(60), s4 = randomSeq(300);
    const std::string e1 = s1, e2 = s1.substr(s1.size() - k) + b2 + s4.substr(0, k), e3 = s1.substr(s1.size() - k) + b3 + s4.substr(0, k), e4 = s4;
    auto rcOf = [](const std::string& s) {
        std::string o(s.rbegin(), s.rend());
        for (char& c : o) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
        return o;
    };
    auto name = [&](int id, const std::string& s, double cov, bool rc) {
        return "EDGE_" + std::to_string(id) + "_length_" + std::to_string(s.size()) + "_cov_" + std::to_string(cov) + (rc ? "'" : "");
    };
    std::string fastg;
    auto rec = [&](int id, const std::string& s, double cov, std::vector<std::pair<int, bool>> next, const std::vector<std::string>& seqs, const std::vector<double>& covs) {
        fastg += ">" + name(id, s, cov, false);
        for (size_t i = 0; i < next.size(); ++i) fastg += (i ? "," : ":") + name(next[i].first, seqs[static_cast<size_t>(next[i].first) - 1], covs[static_cast<size_t>(next[i].first) - 1], next[i].second);
        fastg += ";\n" + s + "\n";
    };
    const std::vector<std::string> seqs = {e1, e2, e3, e4};
    const std::vector<double> covs = {80, 40, 40, 80};
    rec(1, e1, 80, {{2, false}, {3, false}}, seqs, covs);
    rec(2, e2, 40, {{4, false}}, seqs, covs);
    rec(3, e3, 40, {{4, false}}, seqs, covs);
    rec(4, e4, 80, {}, seqs, covs);
    // the reverse complements, with the predecessors as successors (enough for a symmetric graph)
    fastg += ">" + name(2, e2, 40, true) + ":" + name(1, e1, 80, true) + ";\n" + rcOf(e2) + "\n";
    fastg += ">" + name(3, e3, 40, true) + ":" + name(1, e1, 80, true) + ";\n" + rcOf(e3) + "\n";
    fastg += ">" + name(4, e4, 80, true) + ":" + name(2, e2, 40, true) + "," + name(3, e3, 40, true) + ";\n" + rcOf(e4) + "\n";
    fastg += ">" + name(1, e1, 80, true) + ";\n" + rcOf(e1) + "\n";
    const std::string contig = e1 + e2.substr(k) + e4.substr(k);
    const fs::path out = dir / "sp";
    fs::create_directories(out);
    spit(out / "graph.fastg", fastg);
    spit(out / "contigs.fasta", ">NODE_1_length_" + std::to_string(contig.size()) + "_cov_80\n" + contig + "\n");
    spit(out / "contigs.paths", "NODE_1_length_" + std::to_string(contig.size()) + "_cov_80\n1+,2+,4+\nNODE_1_length_" + std::to_string(contig.size()) + "_cov_80'\n4-,2-,1-\n");
    const std::string cmd = (out / "o").string();
    std::vector<std::string> args = {"evaluate", "--contigs", (out / "contigs.fasta").string(), "--fastg", (out / "graph.fastg").string(),
                                     "--spades-paths", (out / "contigs.paths").string(), "-o", cmd};
    std::vector<char*> argv;
    for (std::string& a : args) argv.push_back(a.data());
    const int rc = evaluate::cliMain(static_cast<int>(argv.size()), argv.data());
    const std::string tsv = slurp(out / "o" / "evaluation.tsv");
    check(rc == 0, "spades: the evaluator accepts --fastg and --spades-paths");
    check(has(tsv, "records_with_path\t1\n") && has(tsv, "links\t2\n"), "spades: the contig has a walk over the FASTG edges with 2 links:\n" + tsv.substr(0, 400));
    const std::string junc = slurp(out / "o" / "evaluation.junctions.tsv");
    check(has(junc, "1+,2+") && has(junc, "2+,4+"), "spades: the link rows name the SPAdes edge ids");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_evaluate_completion_" + std::to_string(::getpid()));
    fs::remove_all(root);
    fs::create_directories(root);
    flags();
    linkageFlags(root);
    composite(root);
    inventories(root);
    graphNa(root);
    gcFit(root);
    linkAll(root);
    spades(root);
    fs::remove_all(root);
    std::printf("test_evaluate_completion: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED", checks, failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
