// TIPS (TESSERACT_TIPS): contig tips judged with base qualities, src/tip_overlap.{h,cpp} (overlapping
// tips) and src/dropout_bridge.cpp 4c (reads that cross a dropout without an exact anchor).
//
// 1. decideTips() and apartOdds(): the four alternatives, each refused where it holds; the bases and
//    their marks; no calibration.
// 2. tipov::run(tips) on simulated libraries at 0.3, 1, 10 and 100 times the depth of the rest: a true
//    overlap is joined with the true bases; an exact and a diverged two-copy repeat, a tandem with
//    another copy number and a library without decoys are left open; mode 2 and mode 0 change nothing.
// 3. bridgeDropouts() on FASTQ libraries: crossing reads with a doubtful base in the anchor window are
//    used, the tips' wrong bases are settled; a second partner, sure contrary reads and flag 0 are not.
// 4. tandem arrays (periods 12 to 60) and short dispersed elements at the junction, one molecule copied with
//    its mates swapped, a short K, reads without qualities.
// 5. with TESSERACT_SINGLE_GUARD: one fragment supports one join, a bridge on one fragment needs both rules.
#include "steady_draws.h"
#include "tip_overlap.h"

#include <cmath>
#include <random>
#include <set>

#include "dropout_bridge.h"
#include "graph.h"
#include "seqio.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;
using ts::tipov::Stats;
using ts::tipov::TipsEvidence;
using ts::tipov::TipsVerdict;

namespace {

char other(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }
bool has(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

void show(TipsEvidence& e, int site, int base, int n, double err = 0.001, int strand = -1) {
    for (int i = 0; i < n; ++i) e.site[site].push_back({static_cast<int8_t>(base), static_cast<uint8_t>(strand < 0 ? i & 1 : strand), static_cast<float>(err)});
}
TipsEvidence good() {
    TipsEvidence e;
    e.base.sites = 1;
    e.base.covA = e.base.covB = 30;
    e.base.errorRate = 0.003;
    e.base.shape = 20;
    e.base.controls = 128;
    e.base.spanning = 5;
    e.base.oneSided = 3;
    e.base.spanShare = 0.6;
    e.base.chimera = 0.001;
    e.decoys.assign(60, {1, 50});
    e.priorTandem = 0.1;
    e.priorApart = 0.1;
    e.base.spanConc = 50;
    e.direct = 3;
    e.fragments = 12;
    e.leavingRate = 0.02;
    show(e, 0, 0, 8);
    return e;
}
std::string say(const TipsVerdict& v) {
    char b[200];
    std::snprintf(b, sizeof b, " [%s best=%d weak=%d wrong=%.2g apart=%.2g tandem=%.2g versions=%.2g]", v.reason, v.best, v.weak, v.wrongBase[0], v.pApart, v.pTandem, v.pVersions);
    return b;
}

void decisionTests() {
    std::printf("decideTips()\n");
    auto refuses = [](const TipsEvidence& e, const char* reason, const std::string& what) {
        const TipsVerdict v = ts::tipov::decideTips(e);
        expect(!v.join && std::string(v.reason) == reason, "MUST REFUSE " + what + say(v));
    };
    const TipsVerdict v = ts::tipov::decideTips(good());
    expect(v.join && v.best == 0 && v.weak == 0, "five fragments across, eight sure bases: joined, no mark" + say(v));
    TipsEvidence e = good();
    e.base.spanning = 0;
    refuses(e, "too_few_spanning", "no fragment across");
    e.base.spanning = 1;
    refuses(e, "too_few_spanning", "one fragment across");
    e = good(); e.base.spanning = 2; e.base.oneSided = 200;
    refuses(e, "too_few_spanning", "two across where two hundred stop (chimeras in a repeat)");
    e = good(); e.decoys.clear();
    refuses(e, "no_calibration", "a library without a measured rate of false links");
    e = good(); e.decoys.assign(60, {15, 35}); e.base.spanning = 2;
    refuses(e, "two_copies_not_excluded", "two across in a library where one link in three is false");
    e = good(); e.priorApart = 1; e.base.spanning = 18; e.base.oneSided = 13; for (int i = 0; i < 3; ++i) e.decoys[i] = {18, 25};
    refuses(e, "two_copies_not_excluded", "even prior odds: eighteen across where three decoys of sixty show as many false links");
    e = good(); e.decoys.assign(2, {0, 5}); e.base.spanning = 2;
    refuses(e, "two_copies_not_excluded", "two across, and only two decoys to compare with");
    e = good(); e.direct = 0; e.longerOdds = 0.5;
    refuses(e, "tandem_not_excluded", "pairs whose lengths fit one more copy as well");
    e.longerOdds = 0.001;
    expect(ts::tipov::decideTips(e).join, "no single read across, but the pairs' lengths exclude another copy: joined" + say(ts::tipov::decideTips(e)));
    e = good(); e.otherDistance = 1;
    refuses(e, "another_copy_number", "a read with both flanks at another distance");
    e = good(); e.leaving = 6;
    refuses(e, "reads_leave_the_layout", "half of the fragments turning into another sequence");
    e = good(); e.base.covB = 3000;
    refuses(e, "abundance_differs", "ends at 1 : 100");
    e = good(); e.base.flankP = 0.001;
    refuses(e, "second_version_in_flank", "a second version in the flanks");
    e = good(); e.base.controls = 63;
    refuses(e, "no_calibration", "63 control windows");
    for (int n : {8, 80, 800, 8000}) {
        e = good(); e.site[0].clear(); show(e, 0, 0, n / 2); show(e, 0, 1, n / 2);
        refuses(e, "two_versions_in_reads", "two versions in like numbers, " + std::to_string(n) + " fragments");
    }
    // The bases.
    e = good(); e.site[0].clear(); show(e, 0, 1, 5); show(e, 0, 0, 2, 0.3);
    TipsVerdict w = ts::tipov::decideTips(e);
    expect(w.join && w.best == 1 && w.weak == 0, "five sure bases against two doubtful ones: tip B's, no mark" + say(w));
    e = good(); e.site[0].clear();
    w = ts::tipov::decideTips(e);
    expect(w.join && w.weak == 1, "no read shows the base: joined and marked" + say(w));
    show(e, 0, 1, 1, 0.2);
    w = ts::tipov::decideTips(e);
    expect(w.join && w.best == 1 && w.weak == 1, "one doubtful base: marked" + say(w));
    e = good(); e.site[0].clear(); show(e, 0, 0, 12, 0.001, 0); show(e, 0, 1, 1, 0.001, 1);
    w = ts::tipov::decideTips(e);
    expect(!w.join || w.weak == 1, "one strand against a sure base of the other: marked or open" + say(w));
    // apartOdds.
    const std::vector<ts::tipov::Decoy> few(60, {1, 100});
    expect(ts::tipov::apartOdds(2, 24, 0.7, std::vector<ts::tipov::Decoy>(30, {2, 20})) > 1, "a high rate of false links does not turn stops into evidence for the join");
    expect(ts::tipov::apartOdds(600, 300, 0.6, few) < 1e-3 && ts::tipov::apartOdds(9000, 9000, 0.6, std::vector<ts::tipov::Decoy>(30, {50, 50})) > 0.01, "neither side vanishes at depth");
    expect(ts::tipov::apartOdds(0, 0, 0.6, few) > 0.99, "no fragment says nothing");
    expect(ts::tipov::apartOdds(3, 0, 0.6, few) < ts::tipov::apartOdds(2, 0, 0.6, few) && ts::tipov::apartOdds(2, 9, 0.6, few) > ts::tipov::apartOdds(2, 0, 0.6, few),
           "more across lowers the odds of two copies, more that stop raise them");
    expect(ts::tipov::apartOdds(2, 2, 0, few) > 1e6, "no share at the control windows: never joined");
}

// ---- 2. ----------------------------------------------------------------------------------------

struct G {
    ts::UnitigGraph g;
    G() { g.setK(127); }
    uint32_t node(const std::string& s, double cov = 30) {
        ts::Unitig u;
        u.seq = s;
        u.coverage = static_cast<float>(cov);
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    int live(const std::string& s) const {   // a live unitig that is, or holds, s
        for (const ts::Unitig& u : g.nodes) if (!u.deleted && (has(u.seq, s) || has(rc(u.seq), s))) return 1;
        return 0;
    }
};
void sample(std::vector<Pair>& pairs, const std::string& genome, double depth, unsigned seed, size_t holeLo = 0, size_t holeHi = 0, double keep = 0) {
    std::mt19937 rng(seed);
    const size_t n = static_cast<size_t>(depth * static_cast<double>(genome.size()) / 200.0);
    auto noisy = [&](std::string s) {
        for (char& c : s) if (draws::uniform_real_distribution<double>(0, 1)(rng) < 0.002) c = other(c);
        return s;
    };
    for (size_t i = 0; i < n; ++i) {
        const size_t len = 250 + rng() % 101, at = rng() % (genome.size() - len + 1);
        if (at < holeHi && at + len > holeLo && draws::uniform_real_distribution<double>(0, 1)(rng) >= keep) continue;
        const std::string f = genome.substr(at, len);
        std::string a = f.substr(0, 100), b = rc(f).substr(0, 100);
        if (rng() & 1) std::swap(a, b);
        pairs.push_back({noisy(a), noisy(b)});
    }
}
// 170 kb with `copies` repeats of 100 bases, each twice: the decoys.
std::string chromosome(int copies) {
    std::string s = dna(170000, 31);
    for (int i = 0; i < copies; ++i) {
        const std::string r = dna(100, 900 + static_cast<unsigned>(i));
        s.replace(3000 + static_cast<size_t>(i) * 2500, 100, r);
        s.replace(90000 + static_cast<size_t>(i) * 2500, 100, r);
    }
    return s;
}
struct Outcome { Stats st; std::string log; };
Outcome runOn(ts::UnitigGraph& g, const ts::SequenceStore& reads, int mode, int threads = 2) {
    Outcome o;
    StderrCapture cap;
    cap.start();
    o.st = ts::tipov::run(g, reads, threads, mode, ts::tipov::kAlpha, ts::tipov::kMinControls, true);
    o.log = cap.stop();
    return o;
}
std::string pairLine(const Outcome& o) {
    std::string out = " |";
    for (const std::string& l : lines(o.log, "[tips] ")) out += " " + l.substr(l.find("spanning="));
    for (const std::string& l : lines(o.log, "[tips-control] ")) out += " | " + l;
    return out;
}

void overlapTests() {
    std::printf("run(tips)\n");
    const std::string chrom = chromosome(30);
    std::vector<Pair> rest;
    sample(rest, chrom, 30, 41);
    int joinedAt[4] = {0, 0, 0, 0}, trueBases = 0, joinedAll = 0;
    const double depths[4] = {0.3, 1, 10, 100};
    for (int d = 0; d < 4; ++d) {
        const double cov = 30 * depths[d];
        int exact = 0, diverged = 0, tandem = 0;
        for (unsigned s = 0; s < 6; ++s) {
            const std::string locus = dna(4200, 320 + s);
            {   // the true overlap of 80 where the reads are thin: a quarter of them left
                std::vector<Pair> p = rest;
                sample(p, locus, cov, 60 + s, 1990, 2090, 0.25);
                const ts::SequenceStore reads = store(p, "tips-true");
                G f;
                f.node(chrom);
                std::string a = locus.substr(0, 2080), b = locus.substr(2000);
                a[a.size() - 7] = other(a[a.size() - 7]);
                b[9] = other(b[9]);
                f.node(a, cov); f.node(b, cov);
                const Outcome o = runOn(f.g, reads, 1);
                joinedAt[d] += o.st.joined == 1;
                joinedAll += o.st.joined == 1;
                trueBases += o.st.joined == 1 && f.live(locus);
                if (o.st.joined != 1) std::printf("    open at %.1fx%s\n", depths[d], pairLine(o).c_str());
                expect(o.st.error.empty() && f.g.validate().empty(), "the graph validates");
            }
            for (int kind = 0; kind < 3; ++kind) {
                const std::string x1 = dna(1500, 501 + s * 10), y1 = dna(1500, 502 + s * 10), x2 = dna(1500, 503 + s * 10), y2 = dna(1500, 504 + s * 10);
                const std::string r = dna(90, 505 + s * 10);
                std::string r2 = r;
                if (kind == 1) { r2[20] = other(r2[20]); r2[70] = other(r2[70]); }
                std::vector<Pair> p = rest;
                if (kind < 2) {
                    sample(p, x1 + r + y1, cov, 70 + s, 1590, 1610, 0);
                    sample(p, x2 + r2 + y2, cov, 80 + s, 1480, 1500, 0);
                } else {
                    sample(p, x1 + r + r + r + y2, cov, 90 + s);   // three copies; the tips show one
                }
                const ts::SequenceStore reads = store(p, "tips-false");
                G f;
                f.node(chrom);
                std::string a = x1 + r;
                if (kind != 1) a[a.size() - 9] = other(a[a.size() - 9]);
                f.node(a, cov); f.node(r2 + y2, cov);
                const Outcome o = runOn(f.g, reads, 1);
                (kind == 0 ? exact : kind == 1 ? diverged : tandem) += o.st.joined;
                if (o.st.joined) std::printf("    WRONG at %.1fx%s\n", depths[d], pairLine(o).c_str());
            }
        }
        char tag[200];
        std::snprintf(tag, sizeof tag, "MUST REFUSE at %.1fx: exact repeat %d, diverged repeat %d, tandem %d joined of 6 each", depths[d], exact, diverged, tandem);
        expect(exact + diverged + tandem == 0, tag);
    }
    char tag[200];
    std::snprintf(tag, sizeof tag, "true overlaps joined, of 6: 0.3x %d, 1x %d, 10x %d, 100x %d", joinedAt[0], joinedAt[1], joinedAt[2], joinedAt[3]);
    expect(joinedAt[1] >= 1 && joinedAt[2] >= 4 && joinedAt[3] >= 4, tag);
    expect(trueBases == joinedAll, "every join spells the locus (" + std::to_string(trueBases) + " of " + std::to_string(joinedAll) + ")");

    const std::string locus = dna(4200, 330);
    for (int decoys : {30, 0}) {
        const std::string c = chromosome(decoys);
        std::vector<Pair> p;
        sample(p, c, 30, 42);
        sample(p, locus, 30, 43);
        const ts::SequenceStore reads = store(p, "tips-modes");
        G f;
        f.node(c);
        std::string a = locus.substr(0, 2080), b = locus.substr(2000);
        a[a.size() - 7] = other(a[a.size() - 7]);
        f.node(a); f.node(b);
        const ts::UnitigGraph was = f.g;
        auto same = [&](const ts::UnitigGraph& g) {
            if (g.nodes.size() != was.nodes.size()) return false;
            for (size_t i = 0; i < was.nodes.size(); ++i)
                if (g.nodes[i].seq != was.nodes[i].seq || g.nodes[i].deleted != was.nodes[i].deleted || g.nodes[i].ends[0].size() != was.nodes[i].ends[0].size() || g.nodes[i].ends[1].size() != was.nodes[i].ends[1].size()) return false;
            return true;
        };
        if (decoys == 0) {
            const Outcome none = runOn(f.g, reads, 1);
            expect(none.st.joined == 0 && same(f.g), "no repeat to measure false links on: nothing joined" + pairLine(none));
            continue;
        }
        const Outcome off = runOn(f.g, reads, 0);
        expect(same(f.g) && off.log.empty(), "mode 0: no work, no line, graph untouched");
        const Outcome audit = runOn(f.g, reads, 2);
        expect(same(f.g) && audit.st.joined == 0 && audit.st.decided == 1, "mode 2: decided, graph untouched" + pairLine(audit));
        const Outcome one = runOn(f.g, reads, 2, 1);
        expect(pairLine(one) == pairLine(audit), "one thread or two: the same line");
        const Outcome on = runOn(f.g, reads, 1);
        expect(on.st.joined == 1 && f.live(locus), "mode 1: joined, the true sequence" + pairLine(on));
    }
}

// ---- 3. ----------------------------------------------------------------------------------------

struct Read { std::string s, q; };
struct Fastq {
    std::vector<std::pair<Read, Read>> pairs;
    void add(const std::string& frag, size_t len = 150) {
        const std::string a = frag.substr(0, len), b = rc(frag).substr(0, len);
        pairs.push_back({{a, std::string(a.size(), 'I')}, {b, std::string(b.size(), 'I')}});
    }
    void cover(const std::string& g, double depth, unsigned seed, size_t lo, size_t hi) {
        std::mt19937 rng(seed);
        const size_t n = static_cast<size_t>(depth * static_cast<double>(g.size()) / 300.0);
        for (size_t i = 0; i < n; ++i) {
            const size_t len = 310 + rng() % 81, at = rng() % (g.size() - len);
            if (at < hi && at + len > lo) continue;
            add(rng() & 1 ? g.substr(at, len) : rc(g.substr(at, len)));
        }
    }
    ts::SequenceStore load() const {
        static int serial = 0;
        const auto dir = std::filesystem::temp_directory_path() / ("tesseract-tips-" + std::to_string(getpid()) + "-" + std::to_string(serial++));
        std::filesystem::create_directories(dir);
        ts::Library lib;
        lib.r1 = (dir / "1.fq").string();
        lib.r2 = (dir / "2.fq").string();
        {
            std::ofstream a(lib.r1), b(lib.r2);
            for (size_t i = 0; i < pairs.size(); ++i) {
                a << "@" << i << "/1\n" << pairs[i].first.s << "\n+\n" << pairs[i].first.q << "\n";
                b << "@" << i << "/2\n" << pairs[i].second.s << "\n+\n" << pairs[i].second.q << "\n";
            }
        }
        ts::SequenceStore st;
        std::string error;
        if (!st.load({lib}, 2, error)) { std::fprintf(stderr, "load: %s\n", error.c_str()); std::exit(2); }
        std::filesystem::remove_all(dir);
        return st;
    }
};

void bridgeTests() {
    std::printf("bridgeDropouts(tips)\n");
    constexpr size_t cut = 30000, gap = 20;
    // kind 0: a true crossing whose reads carry doubtful bases in the anchor window, and a wrong base in tip a.
    // kind 1: the same and a read that crosses from the same tip into another dead end.
    // kind 2: the same and reads that leave the tip into something else with sure bases.
    auto scene = [&](int kind, Fastq& lib, G& f, std::string& truth) {
        truth = dna(60000, 77);
        const std::string third = dna(9000, 78);
        lib.cover(truth, 20, 79, cut - 250, cut + gap + 250);
        lib.cover(third, 20, 80, 0, 200);
        lib.add(truth.substr(cut - 350, 350));
        lib.add(truth.substr(cut + gap, 350));
        for (size_t before : {75u, 68u}) {   // doubtful bases 25 from either tip: no exact 31-mer in the 60 next to them
            lib.add(truth.substr(cut - before, 380));
            Read& r = lib.pairs.back().first;
            for (size_t at : {before - 25, before + gap + 25}) { r.s[at] = other(r.s[at]); r.q[at] = '#'; }
        }
        if (kind == 1) lib.add(truth.substr(cut - 75, 75) + third.substr(0, 305));
        if (kind == 2) for (size_t b : {90u, 85u, 80u}) lib.add(truth.substr(cut - b, b) + dna(300, 81));
        f.g.setK(61);
        std::string a = truth.substr(0, cut);
        a[a.size() - 6] = other(a[a.size() - 6]);
        f.node(a, 20);
        f.node(truth.substr(cut + gap), 20);
        f.node(third, 20);
    };
    for (int kind = 0; kind < 3; ++kind) {
        for (const char* mode : {"0", "2", "1"}) {
            Fastq lib;
            G f;
            std::string truth;
            scene(kind, lib, f, truth);
            setenv("TESSERACT_TIPS", mode, 1);
            const ts::SequenceStore reads = lib.load();
            StderrCapture cap;
            cap.start();
            const ts::DropoutBridgeStats st = ts::bridgeDropouts(f.g, reads, 2, 2, false);
            const std::string log = cap.stop();
            unsetenv("TESSERACT_TIPS");
            std::string say;
            for (const std::string& l : lines(log, "[tips-bridge")) say += " | " + l.substr(0, 420);
            const std::string name = "kind " + std::to_string(kind) + ", mode " + mode + ": ";
            if (mode[0] == '0') { expect(st.bridged == 0 && say.empty(), name + "open, no line"); continue; }
            expect((reads.hasSequencedQualities() && !reads.hasOriginalQualities()), name + "the qualities are kept, for TIPS only");
            if (mode[0] == '2') { expect(st.bridged == 0, name + "graph untouched" ); continue; }
            if (kind == 0) expect(st.error.empty() && st.bridged == 1 && f.live(truth) && f.g.validate().empty(), name + "bridged, the true sequence" + say);
            else expect(st.bridged == 0, name + "MUST REFUSE" + say);
        }
    }
}

// A second replicon at 0.3, 1, 10 and 100 times the chromosome's depth, cut in two with 20 bases missing.
// true: two reads cross with a doubtful base in either anchor window. chimera: the reads run up to both
// ends in full numbers and one read joins them to the wrong partner (the end of a third sequence).
void depthTests() {
    std::printf("bridgeDropouts(tips) by depth\n");
    constexpr size_t cut = 7000, gap = 20;
    int withOf = 0, ofAlone = 0, ofClean = 0, tipsClean = 0, onePair = 0;
    int joined[4] = {0, 0, 0, 0}, wrongBases = 0, wrongJoins = 0;
    const double depths[4] = {0.3, 1, 10, 100};
    for (int d = 0; d < 4; ++d)
        for (unsigned s = 0; s < 3; ++s)
            for (int kind = 0; kind < 7; ++kind) {   // 0 true, two reads; 1 chimera; 2 the same with OF on; 3 true, one read and one pair of mates; 4 the chimera with OF alone; 5, 6 as 4 and 2 where the tip has no wrong base
                const bool chimera = kind == 1 || kind == 2 || kind >= 4;
                const std::string chrom = dna(60000, 600 + s), locus = dna(14000, 610 + s), third = dna(14000, 620 + s);
                const double cov = 20 * depths[d];
                Fastq lib;
                lib.cover(chrom, 20, 630 + s, 0, 0);
                if (chimera) {
                    lib.cover(locus.substr(0, cut), cov, 640 + s, 0, 0);
                    lib.cover(third.substr(cut), cov, 641 + s, 0, 0);
                    lib.add(locus.substr(cut - 75, 75) + third.substr(cut, 305));
                } else {
                    lib.cover(locus, cov, 640 + s, cut - 100, cut + gap + 100);
                    for (size_t before : {75u, 68u}) {
                        if (kind == 3 && before == 68u) { lib.add(locus.substr(cut - 190, 390)); continue; }   // its reads end 40 before and start 30 behind the gap
                        lib.add(locus.substr(cut - before, 380));
                        Read& r = lib.pairs.back().first;
                        for (size_t at : {before - 25, before + gap + 25}) { r.s[at] = other(r.s[at]); r.q[at] = '#'; }
                    }
                }
                G f;
                f.g.setK(61);
                f.node(chrom, 20);
                std::string a = locus.substr(0, cut);
                if (kind < 5) a[a.size() - 6] = other(a[a.size() - 6]);
                f.node(a, cov);
                f.node(chimera ? third.substr(cut) : locus.substr(cut + gap), cov);
                if (kind != 4 && kind != 5) setenv("TESSERACT_TIPS", "1", 1);
                if (kind == 2 || kind >= 4) setenv("TESSERACT_DROPOUT_SINGLE", "1", 1);
                const ts::SequenceStore reads = lib.load();
                StderrCapture cap;
                cap.start();
                const ts::DropoutBridgeStats st = ts::bridgeDropouts(f.g, reads, 2, 2, false);
                const std::string log = cap.stop();
                unsetenv("TESSERACT_TIPS");
                unsetenv("TESSERACT_DROPOUT_SINGLE");
                if (kind >= 4) { (kind == 4 ? ofAlone : kind == 5 ? ofClean : tipsClean) += static_cast<int>(st.bridged); continue; }
                if (kind == 2) { withOf += static_cast<int>(st.bridged); continue; }
                if (kind == 3) onePair += st.bridged == 1 && f.live(locus);
                else if (chimera) wrongJoins += static_cast<int>(st.bridged);
                else { joined[d] += st.bridged == 1; wrongBases += st.bridged == 1 && !f.live(locus); }
                if (chimera == (st.bridged > 0))
                    for (const std::string& l : lines(log, "[tips-bridge")) std::printf("    %.1fx kind=%d: %s\n", depths[d], kind, l.substr(0, 330).c_str());
            }
    char tag[200];
    std::snprintf(tag, sizeof tag, "MUST REFUSE one chimeric read between ends that reads fill, 0.3x to 100x: %d joined of 12", wrongJoins);
    expect(wrongJoins == 0, tag);
    std::snprintf(tag, sizeof tag, "true crossings joined, of 3: 0.3x %d, 1x %d, 10x %d, 100x %d; %d spell another sequence", joined[0], joined[1], joined[2], joined[3], wrongBases);
    std::printf("  one chimeric read with OF on, joined of 12: wrong tip base: OF alone %d, OF and TIPS %d; clean tip: OF alone %d, OF and TIPS %d (limit of one fragment)\n",
                ofAlone, withOf, ofClean, tipsClean);
    expect(onePair >= 9, "one crossing read and one pair of mates over the gap: " + std::to_string(onePair) + " joined of 12, the true sequence");
    expect(joined[0] + joined[1] + joined[2] + joined[3] >= 6 && wrongBases == 0, tag);
}

// The one-read bridge marks what it marks without TIPS: the qualities TIPS keeps are not seen by it.
void marksTest() {
    const std::string chrom = dna(60000, 700), locus = dna(14000, 701);
    Fastq lib;
    lib.cover(chrom, 20, 702, 0, 0);
    lib.cover(locus, 20, 703, 6900, 7120);
    lib.add(locus.substr(7000 - 75, 380));
    G f;
    f.g.setK(61);
    f.node(chrom, 20);
    f.node(locus.substr(0, 7000), 20);
    f.node(locus.substr(7020), 20);
    size_t weak[2] = {0, 0}, made[2] = {0, 0}, inserted[2] = {0, 0};
    for (int m = 0; m < 2; ++m) {
        G h = f;
        setenv("TESSERACT_DROPOUT_SINGLE", "1", 1);
        if (m == 1) setenv("TESSERACT_TIPS", "2", 1);
        const ts::SequenceStore reads = lib.load();
        const ts::DropoutBridgeStats st = ts::bridgeDropouts(h.g, reads, 2, 2, false);
        made[m] = st.singleBridged;
        for (const auto& row : st.singleDecisions) { weak[m] += row.weak; inserted[m] += row.inserted; }
        unsetenv("TESSERACT_TIPS");
        unsetenv("TESSERACT_DROPOUT_SINGLE");
    }
    expect(made[0] == 1 && inserted[0] == 20 && weak[0] > 0, "one-read bridge without TIPS: 20 bases, some marked: " + std::to_string(weak[0]));
    expect(made[1] == made[0] && weak[1] == weak[0], "the same marks with TIPS=2: " + std::to_string(weak[1]) + " of " + std::to_string(weak[0]));
}

// ---- 4. arrays, short elements, copied molecules -------------------------------------------------

// The written path against itself, and the read that settles the distance.
void distanceTests() {
    std::printf("selfShifts(), pinsDistance(), distanceOdds()\n");
    using ts::tipov::pinsDistance;
    using ts::tipov::selfShifts;
    int chance = 0;
    for (unsigned s = 0; s < 100; ++s) chance += !selfShifts(dna(1200, 5000 + s), 600, 610, 150).empty();
    expect(chance <= 5, "unrelated sequence shows a shift by chance in " + std::to_string(chance) + " of 100 paths");
    for (int period : {1, 5, 12, 24, 45, 90}) {
        const std::string x = dna(500, 5200 + static_cast<unsigned>(period)), y = dna(500, 5300 + static_cast<unsigned>(period));
        std::string u = dna(static_cast<size_t>(period), 5400 + static_cast<unsigned>(period)), arr;
        while (arr.size() < 60 || arr.size() < 2 * u.size()) arr += u;
        const std::string path = x + arr + y;
        const int lo = 500, hi = 500 + static_cast<int>(arr.size()), tipA = lo + 20, startB = lo + 30;
        const auto shifts = selfShifts(path, tipA, startB, 250);
        bool found = false;
        for (const auto& w : shifts) found = found || w.by == period;
        const std::string name = "period " + std::to_string(period) + ": ";
        expect(found, name + "the array is seen");
        auto pins = [&](int from, int to, double e) {
            const std::string r = path.substr(static_cast<size_t>(from), static_cast<size_t>(to - from));
            return pinsDistance(r, std::vector<double>(r.size(), e), from, path, tipA, startB, shifts);
        };
        expect(pins(lo - 20, hi + 20, 0.001), name + "a read over the whole array and 20 bases on both sides settles it");
        expect(!pins(lo - 60, hi - 2, 0.001) && !pins(lo + 2, hi + 60, 0.001), name + "MUST REFUSE a read that ends inside, on either side");
        expect(!pins(lo - 1, hi + 1, 0.001), name + "MUST REFUSE one base beyond the array: a unit may differ at one");
        expect(!pins(lo - 4, hi + 4, 0.74), name + "MUST REFUSE flanks without a base the sequencer vouches for");
    }
    // The tips overlap by more than a unit, and the read ends inside the array.
    {
        const std::string u = dna(18, 5600), path = dna(500, 5601) + u + u + u + u + dna(500, 5602);   // the array: 500 to 572
        const int tipA = 565, startB = 517;
        const auto shifts = selfShifts(path, tipA, startB, 250);
        auto pins = [&](size_t from, size_t to) { const std::string r = path.substr(from, to - from); return pinsDistance(r, std::vector<double>(r.size(), 0.001), static_cast<int>(from), path, tipA, startB, shifts); };
        expect(!shifts.empty() && !pins(440, 570) && !pins(505, 640) && pins(470, 600), "tips that overlap by 48 in units of 18: MUST REFUSE reads that end inside, a read over the array settles it");
    }
    // Units that differ at one base in twelve.
    {
        std::string u = dna(24, 5500), arr;
        for (int i = 0; i < 4; ++i) { std::string v = u; v[static_cast<size_t>(3 + 5 * i)] = other(v[static_cast<size_t>(3 + 5 * i)]); arr += v; }
        const std::string path = dna(500, 5501) + arr + dna(500, 5502);
        const auto shifts = selfShifts(path, 520, 540, 250);
        bool found = false;
        for (const auto& w : shifts) found = found || w.by == 24;
        const std::string r = path.substr(440, 140);   // ends 16 bases before the array does
        expect(found && !pinsDistance(r, std::vector<double>(r.size(), 0.001), 440, path, 520, 540, shifts), "diverged units: seen, and MUST REFUSE a read that ends inside");
    }
    // Pairs: fragments of 300 to 380.
    std::vector<uint32_t> lengths(1000, 0);
    for (size_t f = 300; f <= 380; ++f) lengths[f] = 50;
    int at = 0;
    std::vector<int64_t> sums;
    for (int i = 0; i < 20; ++i) sums.push_back(300 + 4 * i - 20);
    expect(ts::tipov::distanceOdds(sums, 20, lengths, -60, at) < 3, "twenty pairs at the written distance agree with it");
    expect(ts::tipov::distanceOdds(sums, -40, lengths, -60, at) > 10 && at > -40, "the same pairs refute a distance 60 too short (they say " + std::to_string(at) + ")");
    expect(ts::tipov::distanceOdds(sums, 120, lengths, -60, at) > 10 && at < 120, "and one 100 too long (they say " + std::to_string(at) + ")");
    expect(ts::tipov::distanceOdds({300}, -100, std::vector<uint32_t>(10, 1), -60, at) == 0, "no lengths measured: they say nothing");
    // One period more is not one overlap more.
    TipsEvidence e = good();
    e.shorter = 24; e.direct = 0; e.longerOdds = 1e-9;
    TipsVerdict v = ts::tipov::decideTips(e);
    expect(!v.join && std::string(v.reason) == "shorter_overlap_fits", "MUST REFUSE pairs alone where a shorter overlap fits too" + say(v));
    e.direct = 1; e.longerOdds = 1e-3;
    expect(ts::tipov::decideTips(e).join, "one read from flank to flank: joined" + say(ts::tipov::decideTips(e)));
    // A file without qualities: two versions are still two versions.
    e = good(); e.site[0].clear(); show(e, 0, 0, 10, 0.0167); show(e, 0, 1, 10, 0.0167); e.sureError = 1.0;
    v = ts::tipov::decideTips(e);
    expect(!v.join, "MUST REFUSE two versions in like numbers without qualities" + say(v));
}

struct Bridged { int made = 0; bool truth = false; std::string log; bool valid = true; };
Bridged bridgeOn(const Fastq& lib, const std::vector<std::pair<std::string, double>>& nodes, const std::string& truth, bool of, int k = 61) {
    G f;
    f.g.setK(k);
    for (const auto& n : nodes) f.node(n.first, n.second);
    setenv("TESSERACT_TIPS", "1", 1);
    setenv("TESSERACT_DROPOUT_SINGLE", of ? "1" : "0", 1);
    const ts::SequenceStore reads = lib.load();
    StderrCapture cap;
    cap.start();
    const ts::DropoutBridgeStats st = ts::bridgeDropouts(f.g, reads, 2, 2, false);
    Bridged r;
    r.log = cap.stop();
    unsetenv("TESSERACT_TIPS");
    unsetenv("TESSERACT_DROPOUT_SINGLE");
    r.made = static_cast<int>(st.bridged);
    r.truth = f.live(truth) != 0;
    r.valid = st.error.empty() && f.g.validate().empty();
    return r;
}
std::string why(const Bridged& r) {
    std::string out;
    for (const std::string& l : lines(r.log, "[tips-bridge] ")) out += " " + l.substr(l.find("reason="), 40);
    return out;
}

// Both tips in a tandem array, at 0.3, 1, 10 and 100 times the chromosome's depth. Reads that run out of
// the flank and end inside the array: left open. A read that holds the array: joined, the true sequence.
void arrayBridgeTests() {
    std::printf("bridgeDropouts(tips) in tandem arrays\n");
    int wrong = 0, right = 0, spelled = 0, scenes = 0, holds = 0;
    for (double depth : {0.3, 1.0, 10.0, 100.0})
        for (int p : {12, 18, 24, 30, 45, 60})
            for (unsigned s = 0; s < 2; ++s)
                for (int whole = 0; whole < 2; ++whole) {
                    const int n = std::max(3, 96 / p + 1);
                    const std::string chrom = dna(60000, 1600 + s), u = dna(static_cast<size_t>(p), 1700 + s + static_cast<unsigned>(p));
                    const std::string x = dna(7000, 1610 + s), y = dna(7000, 1620 + s);
                    std::string arr;
                    for (int i = 0; i < n; ++i) arr += u;
                    const std::string locus = x + arr + y;
                    const size_t A = 7000, E = A + arr.size(), ea = A + static_cast<size_t>(p + p / 2), sb = E - static_cast<size_t>(p + p / 4);
                    const size_t rl = whole ? arr.size() + 60 : 100;
                    if (whole && rl > 230) continue;
                    Fastq lib;
                    lib.cover(chrom, 20, 1630 + s, 0, 0);
                    lib.cover(locus, 20 * depth, 1640 + s, A - 40, E + 40);
                    if (whole) for (size_t before : {35u, 28u}) lib.add(locus.substr(A - before, 380), rl);
                    else for (size_t before : {60u, 45u}) lib.add(locus.substr(A - before, 380), rl);
                    const Bridged r = bridgeOn(lib, {{chrom, 20}, {locus.substr(0, ea), 20 * depth}, {locus.substr(sb), 20 * depth}}, locus, true);
                    ++(whole ? holds : scenes);
                    if (whole) { right += r.made; spelled += r.made && r.truth; }
                    wrong += r.made && !r.truth;
                    if (r.made && !r.truth) std::printf("    WRONG p=%d %.1fx whole=%d%s\n", p, depth, whole, why(r).c_str());
                }
    expect(wrong == 0, "MUST REFUSE a guessed copy number: " + std::to_string(wrong) + " wrong of " + std::to_string(scenes + holds));
    expect(right == spelled && right * 2 >= holds, "reads that hold the array: " + std::to_string(right) + " joined of " + std::to_string(holds) + ", " + std::to_string(spelled) + " true");
}

// The reads run out of tip a into a short element; tip b, elsewhere, begins with another copy of it.
void elementTests() {
    std::printf("bridgeDropouts(tips) beside short elements\n");
    int wrong = 0, scenes = 0, joined = 0, truth = 0, alone = 0, aloneOf = 0, like = 0, paired = 0, pairedOf = 0, mated = 0, matedOf = 0;
    for (size_t len : {18u, 22u, 30u, 40u})
        for (double depth : {0.3, 1.0, 10.0, 100.0})
            for (int kind = 0; kind < 6; ++kind) {   // 5 = 3 with the true neighbour, whose own bases the mates hold; 4 the same with mates that no unitig holds and a pair over the gap; 0 copies inside unitigs; 1 the same, the copies differ at a base; 2 true neighbour, the reads run on beyond the element; 3 no other copy in the graph
                const unsigned s = static_cast<unsigned>(len);
                const std::string el = dna(len, 1900 + s);
                std::string chrom = dna(60000, 1910 + s);
                for (size_t i = 0; kind < 3 && i < 20; ++i) {
                    std::string c = el;
                    if (kind == 1 && i > 0) c[(i * 7) % len] = other(c[(i * 7) % len]);
                    chrom.replace(2000 + i * 2500, len, c);
                }
                const std::string la = dna(14000, 1920 + s), lb = dna(14000, 1930 + s);
                const std::string A = la.substr(0, 7000) + el + la.substr(7000), B = lb.substr(0, 7000) + el + lb.substr(7000);
                Fastq lib;
                lib.cover(chrom, 20, 1940 + s, 0, 0);
                lib.cover(A, 20 * depth, 1950 + s, 7000 - 5, 7000 + len + 40);
                const bool same = kind == 2 || kind >= 4;
                if (!same) lib.cover(B, 20 * depth, 1960 + s, 7000 - 60, 7000 + 5);
                for (size_t over : {len, len - 1}) {
                    const size_t at = 7000 + over + (kind == 2 ? 25 : 0) - 150;
                    lib.add(kind == 4 ? A.substr(at, 150) + dna(230, 1970 + s + static_cast<unsigned>(over)) : A.substr(at, 380));
                }
                if (kind == 4) lib.add(A.substr(7000 - 200, 420));   // its mates end at 7000 - 100 and begin at 7000 + 120
                const Bridged r = bridgeOn(lib, {{chrom, 20}, {A.substr(0, 7000), 20 * depth}, {same ? A.substr(7000) : B.substr(7000), 20 * depth}}, A, true);
                if (kind == 3) { (len < 31 ? alone : like) += r.made; aloneOf += len < 31; continue; }
                if (kind == 5) { ++matedOf; mated += r.made && r.truth; continue; }
                if (kind == 4) { ++pairedOf; paired += r.made && r.truth; continue; }
                if (same) { ++joined; truth += r.made && r.truth; continue; }
                ++scenes;
                wrong += r.made;
                if (r.made) std::printf("    WRONG len=%zu %.1fx kind=%d%s\n", len, depth, kind, why(r).c_str());
            }
    expect(wrong == 0, "MUST REFUSE an element with copies in the graph: " + std::to_string(wrong) + " joined of " + std::to_string(scenes));
    expect(truth * 4 >= joined * 3, "the true neighbour, reads that run 25 bases beyond the element: " + std::to_string(truth) + " joined of " + std::to_string(joined));
    expect(alone == 0, "MUST REFUSE an element below 31 bases whose only other copy is the wrong end itself: " + std::to_string(alone) + " joined of " + std::to_string(aloneOf));
    expect(paired * 4 >= pairedOf * 3, "a short hold on the true neighbour with a pair of mates over it: " + std::to_string(paired) + " joined of " + std::to_string(pairedOf));
    expect(mated * 4 >= matedOf * 3, "a short hold on the true neighbour, the crossing read's mate further inside it: " + std::to_string(mated) + " joined of " + std::to_string(matedOf));
    std::printf("  the same with 40 bases: %d joined of 4 (the limit of OF's 31-base word)\n", like);
}

// One chimeric molecule, sequenced twice with R1 and R2 swapped: one fragment, in both stages.
void copyTests() {
    std::printf("one molecule copied with its mates swapped\n");
    int bridged = 0, overlapped = 0, two = 0;
    for (unsigned s = 0; s < 6; ++s) {
        const std::string chrom = dna(60000, 1800 + s), locus = dna(14000, 1810 + s), third = dna(14000, 1820 + s);
        Fastq lib;
        lib.cover(chrom, 20, 1830 + s, 0, 0);
        lib.cover(locus.substr(0, 7000), 20, 1840 + s, 0, 0);
        lib.cover(third.substr(7000), 20, 1841 + s, 0, 0);
        const std::string chimera = locus.substr(7000 - 90, 90) + third.substr(7000, 90);
        lib.add(chimera);
        lib.add(rc(chimera));
        bridged += bridgeOn(lib, {{chrom, 20}, {locus.substr(0, 7000), 20}, {third.substr(7000), 20}}, locus, false).made;
    }
    const std::string chrom = chromosome(30);
    std::vector<Pair> rest;
    sample(rest, chrom, 30, 41);
    for (int kind = 0; kind < 2; ++kind)   // 0: the chimera and its swapped copy; 1: two different molecules of a true overlap
        for (unsigned s = 0; s < 6; ++s) {
            const std::string x1 = dna(1500, 3001 + s * 10), y1 = dna(1500, 3002 + s * 10), x2 = dna(1500, 3003 + s * 10), y2 = dna(1500, 3004 + s * 10), r = dna(90, 3005 + s * 10);
            std::vector<Pair> v = rest;
            if (kind == 0) {
                sample(v, x1 + r + y1, 30, 3100 + s, 1500, 1590, 0);
                sample(v, x2 + r + y2, 30, 3200 + s, 1500, 1590, 0);
                const std::string c = x1.substr(1500 - 105) + r + y2.substr(0, 105);
                const std::string a = c.substr(0, 100), b = rc(c).substr(0, 100);
                v.push_back({a, b});
                v.push_back({b, a});
            } else {
                sample(v, x1 + r + y2, 30, 3100 + s, 1540, 1550, 0.25);
            }
            const ts::SequenceStore reads = store(v, "tips-copies");
            G f;
            f.node(chrom);
            std::string a = x1 + r;
            a[a.size() - 9] = other(a[a.size() - 9]);
            f.node(a);
            f.node(r + y2);
            (kind == 0 ? overlapped : two) += static_cast<int>(runOn(f.g, reads, 1).st.joined);
        }
    expect(bridged == 0, "MUST REFUSE, reads that cross: " + std::to_string(bridged) + " joined of 6");
    expect(overlapped == 0, "MUST REFUSE, overlapping tips: " + std::to_string(overlapped) + " joined of 6");
    expect(two >= 5, "different molecules over a true overlap: " + std::to_string(two) + " joined of 6");
}

// Overlapping tips in an array whose period is shorter than the overlap: the shown overlap is a unit too
// long, the true one below the 60 bases looked at. With reads of flank and flank the array is settled.
void arrayOverlapTests() {
    std::printf("run(tips) in tandem arrays\n");
    const std::string chrom = chromosome(30);
    std::vector<Pair> rest;
    sample(rest, chrom, 30, 41);
    int wrong = 0, wrongOv = 0, scenes = 0, held = 0, heldOf = 0;
    for (int p : {12, 18, 24, 30, 40, 60})
        for (double keep : {0.1, 0.25, 1.0})
            for (unsigned s = 0; s < 3; ++s) {
                const std::string u = dna(static_cast<size_t>(p), 2000 + s * 7 + static_cast<unsigned>(p)), x = dna(2000, 2100 + s), y = dna(2000, 2200 + s);
                const size_t shown = 50 + static_cast<size_t>(p), tot = 50 + 2 * static_cast<size_t>(p);
                std::string arr;
                while (arr.size() < tot) arr += u;
                arr.resize(tot);
                const std::string locus = x + arr + y;
                std::vector<Pair> v = rest;
                sample(v, locus, 30, 2300 + s, 2000 + tot / 2 - 5, 2000 + tot / 2 + 5, keep);
                const ts::SequenceStore reads = store(v, "tips-array");
                G f;
                f.node(chrom);
                std::string a = locus.substr(0, 2000 + shown), b = locus.substr(2000 + static_cast<size_t>(p));
                a[a.size() - 4] = other(a[a.size() - 4]);
                f.node(a);
                f.node(b);
                G h = f;
                wrong += static_cast<int>(runOn(f.g, reads, 1).st.joined);
                StderrCapture cap;
                cap.start();
                wrongOv += static_cast<int>(ts::tipov::run(h.g, reads, 2, 1, ts::tipov::kAlpha, ts::tipov::kMinControls, false, true).joined);
                cap.stop();
                ++scenes;
            }
    for (unsigned s = 0; s < 6; ++s) {   // three units of 24, the tips overlap by all of them: reads of 100 hold both flanks
        const std::string u = dna(24, 2400 + s), locus = dna(2000, 2410 + s) + u + u + u + dna(2000, 2420 + s);
        std::vector<Pair> v = rest;
        sample(v, locus, 60, 2430 + s);
        const ts::SequenceStore reads = store(v, "tips-array");
        G f;
        f.node(chrom);
        std::string a = locus.substr(0, 2072), b = locus.substr(2000);
        a[a.size() - 4] = other(a[a.size() - 4]);
        f.node(a);
        f.node(b);
        ++heldOf;
        const Outcome o = runOn(f.g, reads, 1);
        held += o.st.joined == 1 && f.live(locus);
        if (o.st.joined != 1) std::printf("    open%s\n", pairLine(o).c_str());
    }
    expect(wrong == 0, "MUST REFUSE a period shorter than the overlap: " + std::to_string(wrong) + " joined of " + std::to_string(scenes));
    expect(wrongOv == 0, "MUST REFUSE the same in OV while TIPS acts: " + std::to_string(wrongOv) + " joined of " + std::to_string(scenes));
    std::printf("  arrays that single reads hold with both flanks: %d joined truly of %d\n", held, heldOf);
}

// A short K: the last bases at the other end of a short unitig are its link's, and stay.
void shortKTests() {
    std::printf("bridgeDropouts(tips) at K = 31\n");
    int valid = 0, joined = 0;
    for (unsigned s = 0; s < 4; ++s) {
        const std::string chrom = dna(60000, 2500 + s), locus = dna(14000, 2510 + s);
        const size_t gapAt = 7000, shortLen = 64;
        Fastq lib;
        lib.cover(chrom, 20, 2520 + s, 0, 0);
        lib.cover(locus, 20, 2530 + s, gapAt - 20, gapAt + 40);
        for (size_t before : {75u, 68u, 60u}) lib.add(locus.substr(gapAt - before, 380));
        G f;
        f.g.setK(31);
        f.node(chrom, 20);
        f.node(locus.substr(0, gapAt), 20);
        std::string piece = locus.substr(gapAt + 20, shortLen);
        std::string rest = locus.substr(gapAt + 20 + shortLen - 30);
        for (size_t at : {40u, 50u}) { piece[at] = other(piece[at]); if (at >= shortLen - 30) rest[at - (shortLen - 30)] = other(rest[at - (shortLen - 30)]); }
        const uint32_t b = f.node(piece, 20), c = f.node(rest, 20);
        f.g.nodes[b].ends[1].push_back({c, 0});
        f.g.nodes[c].ends[0].push_back({b, 1});
        setenv("TESSERACT_TIPS", "1", 1);
        setenv("TESSERACT_DROPOUT_SINGLE", "1", 1);
        const ts::SequenceStore reads = lib.load();
        StderrCapture cap;
        cap.start();
        const ts::DropoutBridgeStats st = ts::bridgeDropouts(f.g, reads, 2, 2, false);
        cap.stop();
        unsetenv("TESSERACT_TIPS");
        unsetenv("TESSERACT_DROPOUT_SINGLE");
        valid += st.error.empty() && f.g.validate().empty();
        joined += static_cast<int>(st.bridged);
    }
    expect(valid == 4, "the graph stays valid beside a unitig of 64 bases: " + std::to_string(valid) + " of 4 (" + std::to_string(joined) + " joined)");
}

// ---- 5. TIPS and SINGLE together -----------------------------------------------------------------

struct Flags { const char* single; const char* guard; const char* tips; };
struct Joint { int made = 0; std::vector<std::string> seqs; std::string log; std::set<uint64_t> spent; bool valid = true; };
Joint jointOn(const Fastq& lib, const std::vector<std::pair<std::string, double>>& nodes, Flags f) {
    G h;
    h.g.setK(61);
    for (const auto& n : nodes) h.node(n.first, n.second);
    setenv("TESSERACT_DROPOUT_SINGLE", f.single, 1);
    setenv("TESSERACT_SINGLE_GUARD", f.guard, 1);
    setenv("TESSERACT_TIPS", f.tips, 1);
    const ts::SequenceStore reads = lib.load();
    Joint r;
    StderrCapture cap;
    cap.start();
    const ts::DropoutBridgeStats st = ts::bridgeDropouts(h.g, reads, 2, 2, false, &r.spent);
    r.log = cap.stop();
    for (const char* v : {"TESSERACT_DROPOUT_SINGLE", "TESSERACT_SINGLE_GUARD", "TESSERACT_TIPS"}) unsetenv(v);
    r.made = static_cast<int>(st.bridged);
    r.valid = st.error.empty() && h.g.validate().empty();
    for (const ts::Unitig& u : h.g.nodes) if (!u.deleted) r.seqs.push_back(u.seq);
    return r;
}
std::string reasonsOf(const Joint& r) {
    std::string out;
    for (const char* tag : {"[dropout-single] ", "[tips-bridge] "})
        for (const std::string& l : lines(r.log, tag)) out += std::string(" ") + tag + l.substr(l.find("reason="), 60);
    return out;
}

void togetherTests() {
    std::printf("TIPS and SINGLE together\n");
    const double depths[4] = {0.3, 1, 10, 100};
    // One fragment whose two reads cross two thin places, 210 bases apart: it may join one of them.
    {
        int ofBoth = 0, one = 0, more = 0, said = 0;
        for (double d : depths)
            for (unsigned s = 0; s < 3; ++s) {
                const std::string chrom = dna(120000, 6000 + s), locus = dna(14000, 6010 + s);
                const size_t c1 = 7000, c2 = 7230;   // gaps of 20: [7000, 7020) and [7230, 7250)
                Fastq lib;
                lib.cover(chrom, 20, 6020 + s, 0, 0);
                lib.cover(locus, 20 * d, 6030 + s, 6940, 7310);
                lib.add(locus.substr(c1 - 75, 400));
                const std::vector<std::pair<std::string, double>> nodes = {{chrom, 20}, {locus.substr(0, c1), 20 * d}, {locus.substr(c1 + 20, c2 - c1 - 20), 20 * d}, {locus.substr(c2 + 20), 20 * d}};
                const Joint of = jointOn(lib, nodes, {"1", "0", "0"}), both = jointOn(lib, nodes, {"0", "1", "1"});
                ofBoth += of.made == 2;
                one += both.made == 1;
                more += both.made > 1;
                said += has(both.log, "fragment_spent");
                expect(both.valid && of.spent.empty() && (both.made == 0 || !both.spent.empty()), "graph valid; OF alone keeps no list, SINGLE and TIPS do");
                if (both.made != 1) std::printf("    %.1fx made=%d%s\n", d, both.made, reasonsOf(both).c_str());
            }
        std::printf("  one fragment over two places, of 12: OF alone joins both %d times; SINGLE and TIPS join one %d times\n", ofBoth, one);
        expect(more == 0, "MUST REFUSE a second join on the same fragment: " + std::to_string(more) + " of 12 made two");
        expect(ofBoth > 0 && one > 0 && said > 0, "the case is real: OF alone joins both places in " + std::to_string(ofBoth) + " of 12, and the refusal is named " + std::to_string(said) + " times");
    }
    // A chimeric read, a wrong base at the tip, and pairs of mates that name the true partner of the end.
    {
        int withOf = 0, withGuard = 0;
        for (double d : depths)
            for (unsigned s = 0; s < 3; ++s) {
                const std::string chrom = dna(120000, 6100 + s), locus = dna(14000, 6110 + s), third = dna(14000, 6120 + s);
                Fastq lib;
                lib.cover(chrom, 20, 6130 + s, 0, 0);
                lib.cover(locus.substr(0, 7000), 20 * d, 6140 + s, 0, 0);
                lib.cover(locus.substr(7100), 20 * d, 6141 + s, 0, 0);
                lib.cover(third.substr(7000), 20 * d, 6142 + s, 0, 0);
                lib.add(locus.substr(7000 - 75, 75) + third.substr(7000, 305));
                for (size_t i = 0; i < 6; ++i) lib.add(locus.substr(6835 - 3 * i, 440), 150);   // reads end before the hole and start behind it
                std::string a = locus.substr(0, 7000);
                a[a.size() - 6] = other(a[a.size() - 6]);
                const std::vector<std::pair<std::string, double>> nodes = {{chrom, 20}, {a, 20 * d}, {third.substr(7000), 20 * d}, {locus.substr(7100), 20 * d}};
                withOf += jointOn(lib, nodes, {"1", "0", "1"}).made;
                withGuard += jointOn(lib, nodes, {"0", "1", "1"}).made;
            }
        std::printf("  chimera at a doubtful tip, six pairs name the true partner, joined of 12: OF and TIPS %d, SINGLE and TIPS %d\n", withOf, withGuard);
        expect(withGuard == 0, "MUST REFUSE a bridge of TIPS on one fragment that SINGLE's pairs contradict: " + std::to_string(withGuard) + " joined");
    }
    // Two reads cross with a doubtful base each: TIPS decides as without SINGLE; an audit of SINGLE changes nothing.
    {
        int alone[4] = {0, 0, 0, 0}, joint[4] = {0, 0, 0, 0}, differ = 0;
        for (int i = 0; i < 4; ++i)
            for (unsigned s = 0; s < 3; ++s) {
                const std::string chrom = dna(60000, 600 + s), locus = dna(14000, 610 + s);
                const double cov = 20 * depths[i];
                Fastq lib;
                lib.cover(chrom, 20, 630 + s, 0, 0);
                lib.cover(locus, cov, 640 + s, 6900, 7120);
                for (size_t before : {75u, 68u}) {
                    lib.add(locus.substr(7000 - before, 380));
                    Read& r = lib.pairs.back().first;
                    for (size_t at : {before - 25, before + 45}) { r.s[at] = other(r.s[at]); r.q[at] = '#'; }
                }
                std::string a = locus.substr(0, 7000);
                a[a.size() - 6] = other(a[a.size() - 6]);
                const std::vector<std::pair<std::string, double>> nodes = {{chrom, 20}, {a, cov}, {locus.substr(7020), cov}};
                const Joint t = jointOn(lib, nodes, {"0", "0", "1"}), b = jointOn(lib, nodes, {"0", "1", "1"}), audit = jointOn(lib, nodes, {"0", "2", "1"});
                alone[i] += t.made;
                joint[i] += b.made;
                differ += b.seqs != t.seqs || audit.seqs != t.seqs;
                const Joint off = jointOn(lib, nodes, {"0", "0", "0"});
                expect(off.made == 0 && off.spent.empty() && !has(off.log, "[tips") && !has(off.log, "[single-guard"), "all flags 0: no work, no line");
            }
        char tag[200];
        std::snprintf(tag, sizeof tag, "two reads cross, joined of 3 at 0.3x, 1x, 10x, 100x: TIPS %d %d %d %d, with SINGLE %d %d %d %d", alone[0], alone[1], alone[2], alone[3], joint[0], joint[1], joint[2], joint[3]);
        expect(differ == 0 && alone[0] + alone[1] + alone[2] + alone[3] >= 6, tag);
    }
    // Overlapping tips: the fragments across them must not support another join.
    {
        const std::string chrom = chromosome(30), locus = dna(4200, 330);
        std::vector<Pair> p;
        sample(p, chrom, 30, 42);
        sample(p, locus, 30, 43);
        const ts::SequenceStore reads = store(p, "tips-spent");
        G f;
        f.node(chrom);
        std::string a = locus.substr(0, 2080), b = locus.substr(2000);
        a[a.size() - 7] = other(a[a.size() - 7]);
        f.node(a); f.node(b);
        for (bool tips : {true, false}) {
            std::set<uint64_t> spent;
            G first = f, second = f, third = f;
            StderrCapture cap;
            cap.start();
            const Stats s0 = ts::tipov::run(third.g, reads, 2, 1, ts::tipov::kAlpha, ts::tipov::kMinControls, tips, true);
            const Stats s1 = ts::tipov::run(first.g, reads, 2, 1, ts::tipov::kAlpha, ts::tipov::kMinControls, tips, true, &spent);
            const size_t held = spent.size();
            const Stats s2 = ts::tipov::run(second.g, reads, 2, 1, ts::tipov::kAlpha, ts::tipov::kMinControls, tips, true, &spent);
            const std::string log = cap.stop();
            const std::string name = tips ? "TIPS: " : "OV: ";
            expect(s0.joined == 1 && s1.joined == 1 && held >= 2 && first.live(locus), name + "nothing spent: joined as without a list, " + std::to_string(held) + " fragments noted");
            expect(s2.joined == 0 && has(log, "-spent] ") && spent.size() == held, name + "MUST REFUSE where every fragment across already supports a join");
        }
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    decisionTests();
    overlapTests();
    bridgeTests();
    depthTests();
    marksTest();
    distanceTests();
    arrayBridgeTests();
    elementTests();
    copyTests();
    arrayOverlapTests();
    shortKTests();
    togetherTests();
    return finish("test_tips");
}
