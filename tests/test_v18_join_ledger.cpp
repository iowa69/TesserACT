// M10 (v1.8, TESSERACT_LEDGER=1): the join ledger. Every accepted AND every refused join
// decision of the resolver, the scaffolder, the gap filler and the dropout bridge writes one
// `join` row to <outdir>/decisions.tsv: the pairs counted from both sides, the best rival and
// its pairs, the per-source split, the threading molecules, the decision and its reason.
//
// The ledger is report-only: every fixture is run with it off and on and must give the same
// contigs / graph. Fixtures are the ones of the per-rule tests (tests/test_v18_wpr_fixtures.h,
// tests/test_read_thread_evidence.cpp), so the rows can be checked against known counts.
#define main helper_unit_main_not_called
#include "test_read_thread_evidence.cpp"
#undef main
#include "dropout_bridge.h"
#include "gapfill.h"
#include "resolve.h"
#include "test_v18_wpr_fixtures.h"

namespace {

using v3r::expect;
using wpr::LedgerRow;
using Rows = std::vector<LedgerRow>;

void dump(const char* title, const Rows& rows) {
    std::printf("-- %s: %zu join rows\n", title, wpr::joinRows(rows).size());
    for (const LedgerRow& r : wpr::joinRows(rows))
        std::printf("   %-8s %s/%s -> %s/%s pairs %s|%s rival %s:%s thread %s  %s  %s  [%s]\n", r.kind().c_str(),
                    r.fromNode().c_str(), r.fromEnd().c_str(), r.toNode().c_str(), r.toEnd().c_str(),
                    r.pairsFrom().c_str(), r.pairsTo().c_str(), r.bestRival().c_str(), r.rivalPairs().c_str(),
                    r.threadReads().c_str(), r.decision().c_str(), r.reason().c_str(), r.split().c_str());
}
// The first row matching kind, decision, from and to ("" = any), or an empty row.
LedgerRow find(const Rows& rows, const std::string& kind, const std::string& decision, const std::string& from = "",
               const std::string& to = "", const std::string& reasonPart = "") {
    for (const LedgerRow& r : wpr::joinRows(rows, kind, decision)) {
        if (!from.empty() && r.fromNode() != from) continue;
        if (!to.empty() && r.toNode() != to) continue;
        if (!reasonPart.empty() && r.reason().find(reasonPart) == std::string::npos) continue;
        return r;
    }
    return LedgerRow();
}
bool has(const LedgerRow& r) { return !r.f.empty(); }
double num(const std::string& s) { return s == "." || s.empty() ? -1.0 : std::atof(s.c_str()); }
bool allWellFormed(const Rows& rows) {
    for (const LedgerRow& r : rows)
        if (r.f.size() != 27) return false;
    for (const LedgerRow& r : wpr::joinRows(rows))
        if (r.kind().empty() || r.kind() == "." || r.reason().empty() || r.reason() == "." ||
            (r.decision() != "accept" && r.decision() != "refuse")) return false;
    return true;
}

struct Flags {   // sets the listed flags for the lifetime of the object
    std::vector<const char*> names;
    Flags(std::initializer_list<const char*> on) : names(on) { for (const char* n : names) setenv(n, "1", 1); }
    ~Flags() { for (const char* n : names) unsetenv(n); }
};

void tile(std::vector<wpr::Pair>& out, const std::string& seq, size_t step) {
    for (size_t p = 0; p + 300 <= seq.size(); p += step) wpr::fragment(out, seq, p, 300);
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();

    // ---- chain joins on pairs: the collapsed-core fixture ----
    {
        const wpr::CoreFixture fx;
        const auto reads = v3r::store(fx.pairs, "ledger-core");
        const wpr::Run off = wpr::resolve(fx.graph, reads);
        wpr::Run on;
        const Rows rows = wpr::withLedger("core", [&] { on = wpr::resolve(fx.graph, reads); });
        dump("collapsed core, release", rows);
        expect(on.contigs == off.contigs && on.log == off.log, "pairs: contigs and log identical with the ledger on");
        expect(allWellFormed(rows), "pairs: every row has 27 columns; every join row a kind, a decision and a reason");
        // A1 (0) joins the core (2): 20 pairs against A2's 4 seen from the core.
        const LedgerRow a1c = find(rows, "pair", "accept", "0", "2");
        expect(has(a1c) && a1c.fromEnd() == "1" && a1c.toEnd() == "0" && num(a1c.pairsFrom()) >= 20 &&
               num(a1c.pairsFrom()) == num(a1c.pairsTo()) && a1c.reason().find("mutual_best:") == 0,
               "pairs: accept row A1 -> core with the pairs of both sides and reason mutual_best:...");
        // The misjoin of the release: the chain [A1, core] takes B2 (4) on the core's pairs; B1 (3) is the rival.
        const LedgerRow cb2 = find(rows, "pair", "accept", "", "4");
        expect(has(cb2) && cb2.bestRival() == "3" && num(cb2.pairsFrom()) > num(cb2.rivalPairs()) && num(cb2.rivalPairs()) > 0,
               "pairs: accept row core -> B2 names the rival B1 and its pairs");
        expect(cb2.split().find("2:") != std::string::npos && cb2.split().find("0:") != std::string::npos &&
               cb2.split().find(" | ") != std::string::npos,
               "pairs: the split lists each chain member's votes (join/rival), from side | to side");
        // The losers are rows too.
        const LedgerRow a2 = find(rows, "", "refuse", "1"), b1 = find(rows, "", "refuse", "3");
        expect(has(a2) && has(b1), "pairs: the ends that were not joined (A2, B1) have refuse rows");
        std::printf("   A2: %s | B1: %s\n", a2.reason().c_str(), b1.reason().c_str());

        // With M2 the same fixture resolves through the core; the rows say on which pairs.
        Flags m2{"TESSERACT_COLLAPSED_CORE"};
        const wpr::Run off2 = wpr::resolve(fx.graph, reads);
        wpr::Run on2;
        const Rows rows2 = wpr::withLedger("core-m2", [&] { on2 = wpr::resolve(fx.graph, reads); });
        dump("collapsed core, M2", rows2);
        expect(on2.contigs == off2.contigs, "M2: contigs identical with the ledger on");
        const LedgerRow a1b1 = find(rows2, "pair", "accept", "0", "3");
        expect(has(a1b1) && num(a1b1.pairsFrom()) == 6 && num(a1b1.pairsTo()) == 6 && a1b1.bestRival() == "4" &&
               num(a1b1.rivalPairs()) == 0, "M2: accept row A1 -> B1 on the 6 spanning pairs, rival B2 on 0");
    }

    // ---- lone candidates ----
    {
        // U (0) -> A (1) with no crossing pair; see tests/test_v18_lone_evidence.cpp.
        ts::UnitigGraph g;
        g.setK(31);
        const std::string u = wpr::dna(3000, 201), a = wpr::dna(3000, 202);
        std::string t = wpr::dna(15, 203);
        if (t[0] == a[0]) t[0] = a[0] == 'A' ? 'C' : 'A';
        g.nodes.resize(3);
        g.nodes[0].seq = u;
        g.nodes[1].seq = u.substr(u.size() - 30) + a;
        g.nodes[2].seq = u.substr(u.size() - 30) + t;
        for (auto& n : g.nodes) n.coverage = 40.0;
        wpr::edge(g, 0, 1);
        wpr::edge(g, 0, 2);
        std::vector<wpr::Pair> pairs;
        wpr::within(pairs, u);
        wpr::within(pairs, a);
        const auto reads = v3r::store(pairs, "ledger-lone");
        const Rows rel = wpr::withLedger("lone", [&] { wpr::resolve(g, reads); });
        dump("lone candidate, release", rel);
        const LedgerRow acc = find(rel, "lone", "accept", "0", "1");
        expect(has(acc) && num(acc.pairsFrom()) == 0 && num(acc.pairsTo()) == 0 && acc.reason().find("lone+lone") != std::string::npos,
               "lone: the release's zero-pair join is an accept row of kind lone, 0 | 0 pairs");
        Flags m3{"TESSERACT_LONE_EVIDENCE"};
        const Rows m3rows = wpr::withLedger("lone-m3", [&] { wpr::resolve(g, reads); });
        dump("lone candidate, M3", m3rows);
        expect(wpr::joinRows(m3rows, "", "accept").empty(), "lone, M3: no accept row");
        expect(has(find(m3rows, "lone", "refuse", "0", "1", "lone_below_link_bar")) &&
               has(find(m3rows, "lone", "refuse", "1", "0", "lone_below_link_bar")),
               "lone, M3: both sides have a refuse row with reason lone_below_link_bar");
    }

    // ---- exact read threads ----
    {
        unsetenv("TESSERACT_EXACT_READ_THREADS");
        auto threadRun = [](const ts::UnitigGraph& g, const ts::SequenceStore& in, std::vector<ts::ResolvedPath>& paths) {
            v3r::StderrCapture cap;
            cap.start();
            ts::PairedResolver r(g, in, 1, 2, 1.02, 0.0);
            r.buildSupport();
            std::vector<std::string> contigs;
            std::vector<double> cov;
            r.resolve(contigs, cov);
            paths = r.paths();
            cap.stop();
            return contigs;
        };
        Fixture f;
        const auto in3 = reads(std::vector<std::pair<std::string, std::string>>(3, f.pair(301)));
        const auto in2 = reads(std::vector<std::pair<std::string, std::string>>(2, f.pair(301)));
        std::vector<ts::ResolvedPath> p;
        const auto off = threadRun(f.graph, in3, p);
        std::vector<std::string> on;
        const Rows rows = wpr::withLedger("thread", [&] { on = threadRun(f.graph, in3, p); });
        dump("thread join, release", rows);
        expect(on == off, "thread: contigs identical with the ledger on");
        const LedgerRow acc = find(rows, "thread", "accept");
        expect(has(acc) && ((acc.fromNode() == "0" && acc.toNode() == "3") || (acc.fromNode() == "3" && acc.toNode() == "0")) &&
               acc.threadReads() == "3", "thread: accept row left <-> right of kind thread with 3 threading molecules");
        Flags m4{"TESSERACT_THREAD_SUPPORT"};
        const Rows refused = wpr::withLedger("thread-m4", [&] { threadRun(f.graph, in2, p); });
        dump("thread join, M4, 2 molecules", refused);
        expect(wpr::joinRows(refused, "", "accept").empty() &&
               has(find(refused, "thread", "refuse", "0", "3", "thread_below_expected_fraction")) &&
               has(find(refused, "thread", "refuse", "3", "0", "thread_below_expected_fraction")),
               "thread, M4: the refused nomination is a thread row of its own, on both sides, towards the thread's target");
        const LedgerRow r = find(refused, "thread", "refuse", "0", "3", "thread_below_expected_fraction");
        expect(r.threadReads() == "2", "thread, M4: ... with the 2 molecules it was refused on");
        expect(has(find(refused, "pair", "refuse", "0", "", "below_link_bar")),
               "thread, M4: the same end's pair evaluation keeps its own row");
        setenv("TESSERACT_EXACT_READ_THREADS", "0", 1);
    }

    // ---- scaffold joins ----
    {
        ts::UnitigGraph g;
        g.setK(31);
        std::vector<wpr::Pair> pairs;
        std::vector<std::string> seqs;
        for (unsigned seed : {401u, 402u, 403u}) {
            ts::Unitig n;
            n.seq = wpr::dna(3000, seed);
            n.coverage = 40.0;
            wpr::within(pairs, n.seq);
            seqs.push_back(n.seq);
            g.nodes.push_back(std::move(n));
        }
        auto link = [&](size_t from, size_t to, size_t n, unsigned seed) {
            const std::string hap = seqs[from] + wpr::dna(60, seed) + seqs[to];
            for (size_t i = 0; i < n; ++i) wpr::fragment(pairs, hap, seqs[from].size() - 130 - i, 300);
        };
        link(0, 1, 7, 411);
        link(0, 2, 6, 412);
        const auto reads = v3r::store(pairs, "ledger-scaf");
        const wpr::Run off = wpr::resolve(g, reads, 2.0, true);
        wpr::Run on;
        const Rows rows = wpr::withLedger("scaf", [&] { on = wpr::resolve(g, reads, 2.0, true); });
        dump("scaffold 7/6, release", rows);
        expect(on.contigs == off.contigs, "scaffold: contigs identical with the ledger on");
        const LedgerRow acc = find(rows, "scaffold", "accept", "0", "1");
        expect(has(acc) && num(acc.pairsFrom()) == 7 && num(acc.pairsTo()) == 7 && acc.bestRival() == "2" &&
               num(acc.rivalPairs()) == 6 && acc.reason() == "mutual_best",
               "scaffold: accept row P -> Q, 7 | 7 pairs, rival R with 6");
        expect(has(find(rows, "scaffold", "refuse", "2", "0", "not_mutual_best")),
               "scaffold: R's port (best partner P, not mutual) is a refuse row");
        Flags m5{"TESSERACT_SCAF_RUNNERUP"};
        const Rows rows5 = wpr::withLedger("scaf-m5", [&] { wpr::resolve(g, reads, 2.0, true); });
        dump("scaffold 7/6, M5", rows5);
        expect(wpr::joinRows(rows5, "scaffold", "accept").empty() &&
               has(find(rows5, "scaffold", "refuse", "0", "1", "runner_up_within_tie_ratio")) &&
               has(find(rows5, "scaffold", "refuse", "1", "0", "runner_up_within_tie_ratio")),
               "scaffold, M5: both ports of the refused join have a row with reason runner_up_within_tie_ratio");
    }

    // ---- gap filling ----
    {
        for (const char* f : {"TESSERACT_GAPFILL_BACKOFF_UNSPANNED", "TESSERACT_GAPFILL_FLOOR1", "TESSERACT_GAPFILL_MULTIK",
                              "TESSERACT_GAPFILL_OVERLAP"})
            setenv(f, "0", 1);
        const std::string L = wpr::dna(1500, 301), gap = wpr::dna(60, 302), R = wpr::dna(1500, 303);
        std::string alt = gap;
        for (size_t p : {size_t(28), size_t(30), size_t(32)}) alt[p] = alt[p] == 'A' ? 'C' : 'A';
        const std::string scaffold = L + std::string(60, 'N') + R;
        auto closeWith = [&](const ts::SequenceStore& reads, std::vector<std::string>& contigs) {
            contigs = {scaffold, L};   // the second contig has no gap: no row
            v3r::StderrCapture cap;
            cap.start();
            ts::closeGaps(contigs, reads, 2, 31, 300);
            cap.stop();
        };
        std::vector<wpr::Pair> one, two;
        tile(one, L + gap + R, 5);
        tile(two, L + gap + R, 2);
        tile(two, L.substr(1100) + alt + R.substr(0, 400), 5);
        const auto readsOne = v3r::store(one, "ledger-gap1"), readsTwo = v3r::store(two, "ledger-gap2");
        std::vector<std::string> off, on;
        closeWith(readsOne, off);
        const Rows rows = wpr::withLedger("gapfill", [&] { closeWith(readsOne, on); });
        dump("gap fill, one path", rows);
        expect(on == off && on[0] == L + gap + R, "gapfill: contigs identical with the ledger on; the gap is closed");
        const Rows jr = wpr::joinRows(rows, "gapfill");
        expect(jr.size() == 1 && jr[0].decision() == "accept" && jr[0].reason() == "single_path" && jr[0].fromNode() == "0" &&
               num(jr[0].pairsFrom()) >= 20 && jr[0].split().find("gap=1500+60") != std::string::npos &&
               jr[0].split().find("fill=60") != std::string::npos,
               "gapfill: one accept row for the one gap: single_path, weakest k-mer count, gap=start+len, fill length");
        closeWith(readsTwo, off);
        const Rows rows2 = wpr::withLedger("gapfill-amb", [&] { closeWith(readsTwo, on); });
        dump("gap fill, two alleles", rows2);
        const Rows jr2 = wpr::joinRows(rows2, "gapfill");
        expect(on == off && on[0] == scaffold, "gapfill: the ambiguous gap stays open, with and without the ledger");
        expect(jr2.size() == 1 && jr2[0].decision() == "refuse" && jr2[0].reason() == "ambiguous_paths" &&
               num(jr2[0].pairsFrom()) > num(jr2[0].rivalPairs()) && num(jr2[0].rivalPairs()) >= 20 &&
               num(jr2[0].pairsFrom()) < 3 * num(jr2[0].rivalPairs()),
               "gapfill: refuse row ambiguous_paths with the best path's and the runner-up's weakest counts (within 3x)");
    }

    // ---- dropout bridge ----
    {
        std::mt19937 rng(20260925);
        auto randomSeq = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; };
        const std::string G = randomSeq(1200);
        auto graphOf = [&] {
            ts::UnitigGraph g;
            g.setK(61);
            for (const std::string& s : {G.substr(0, 500), G.substr(525, 500)}) {
                ts::Unitig u;
                u.seq = s;
                u.coverage = 30.0;
                g.nodes.push_back(u);
            }
            return g;
        };
        auto bridge = [&](ts::UnitigGraph& g, const std::vector<int>& starts) {
            std::vector<std::pair<std::string, std::string>> p;
            for (int s : starts) p.push_back({G.substr(static_cast<size_t>(s), 200), randomSeq(200)});
            const auto in = reads(p);
            v3r::StderrCapture cap;
            cap.start();
            const auto st = ts::bridgeDropouts(g, in, 2, 2, false);
            cap.stop();
            return st;
        };
        ts::UnitigGraph gOff = graphOf(), gOn = graphOf();
        const auto stOff = bridge(gOff, {380, 390, 400});
        ts::DropoutBridgeStats stOn;
        const Rows rows = wpr::withLedger("dropout", [&] { stOn = bridge(gOn, {380, 390, 400}); });
        dump("dropout bridge, 3 reads", rows);
        bool same = gOff.nodes.size() == gOn.nodes.size();
        for (size_t i = 0; same && i < gOff.nodes.size(); ++i)
            same = gOff.nodes[i].seq == gOn.nodes[i].seq && gOff.nodes[i].deleted == gOn.nodes[i].deleted;
        expect(stOff.bridged == 1 && stOn.bridged == 1 && same, "dropout: the graph is bridged identically with the ledger on");
        const LedgerRow acc = find(rows, "dropout", "accept");
        expect(has(acc) && acc.reason() == "bridged_gap" && num(acc.pairsFrom()) == 3 && acc.threadReads() == "3" &&
               acc.split().find("gap=25") != std::string::npos,
               "dropout: accept row bridged_gap with 3 pairs, 3 fragments and the 25-base gap");
        // Two reads starting at the same base are one fragment: refused as duplicates, and a row.
        ts::UnitigGraph gDup = graphOf();
        const Rows dup = wpr::withLedger("dropout-dup", [&] { bridge(gDup, {390, 390}); });
        dump("dropout bridge, duplicate reads", dup);
        expect(wpr::joinRows(dup, "dropout", "accept").empty() && wpr::joinRows(dup, "dropout", "refuse").size() == 1,
               "dropout: a refused bridge nominated by two pairs is a refuse row");
    }

    // ---- off means off ----
    {
        const std::string dir = wpr::tempDir("off");
        unsetenv("TESSERACT_LEDGER");
        const bool opened = ts::ledger::open(dir);
        const wpr::CoreFixture fx;
        wpr::resolve(fx.graph, v3r::store(fx.pairs, "ledger-off"));
        expect(!opened && !ts::ledger::enabled() && !std::filesystem::exists(dir + "/decisions.tsv"),
               "TESSERACT_LEDGER unset: no file is written by a resolver run");
        ts::ledger::close();
        std::filesystem::remove_all(dir);
    }
    return v3r::finish("test_v18_join_ledger (M10)");
}
