// WP-R part C: R3 (TESSERACT_ROUTE_LINKED), F4b (TESSERACT_LOOP_DOMINANCE, pruned loop-back as a
// rival) and R9 (TESSERACT_REPEAT_END_MARK, ends.tsv columns).
//
// R3 fixture: E - {A, B} - D. Both arms lead from E to D, so the pair score of the endpoint join is
// the same for both routes and the release settles the interior by the weakest interior coverage:
// B (75x) beats A (66x). The reads that carry E-specific and arm-specific k-mers say A (12 against 2).
//
// F4b fixture: E - R - W with R a 61-bp unit linked to itself (a tandem loop shorter than a read).
// Exact read threads count the single-pass route and the one-extra-copy route.
#include "p2_ends.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

constexpr int K = 31;

wpr::Run runWith(const ts::UnitigGraph& g, const ts::SequenceStore& reads, std::initializer_list<std::pair<const char*, const char*>> flags) {
    for (const auto& f : flags) setFlag(f.first, f.second);
    wpr::Run r = wpr::resolve(g, reads);
    for (const auto& f : flags) setFlag(f.first, nullptr);
    return r;
}
long long guard(const wpr::Run& r, const char* key) {
    const auto l = lines(r.log, "[join-guards]");
    return l.size() == 1 ? field(l[0], key) : -1;
}

struct ArmFixture {
    std::string e = dna(2000, 501), a = dna(150, 502), b = dna(150, 503), d = dna(2000, 504);
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    enum : unsigned { E, A, B, D };
    ArmFixture(int toA, int toB) {
        const size_t ov = K - 1;
        graph.setK(K);
        graph.nodes.resize(4);
        graph.nodes[E].seq = e + a.substr(0, ov);   // E's tail overlaps A's head ...
        graph.nodes[A].seq = a;
        graph.nodes[B].seq = b;
        graph.nodes[D].seq = a.substr(a.size() - ov) + d;
        // E must overlap both arms: the two arms share their first and last k-1 bases
        graph.nodes[E].seq = e + a.substr(0, ov);
        graph.nodes[B].seq = a.substr(0, ov) + b.substr(ov, b.size() - 2 * ov) + a.substr(a.size() - ov);
        for (auto& n : graph.nodes) n.coverage = 40;
        graph.nodes[A].coverage = 66;
        graph.nodes[B].coverage = 75;
        wpr::edge(graph, E, A); wpr::edge(graph, E, B); wpr::edge(graph, A, D); wpr::edge(graph, B, D);
        for (const std::string* s : {&e, &d}) wpr::within(pairs, *s, 2);
        const std::string ha = e + a + d;
        const std::string hb = e + b.substr(ov, b.size() - 2 * ov).insert(0, a.substr(0, ov)).append(a.substr(a.size() - ov)) + d;
        auto frag = [&](const std::string& h, size_t at, size_t len, int n) {
            for (int i = 0; i < n; ++i) wpr::fragment(pairs, h, at + static_cast<size_t>(i % 5), len);
        };
        frag(ha, e.size() - 200, 300, toA);   // E tail .. A
        frag(hb, e.size() - 200, 300, toB);
        frag(ha, e.size() - 150, 400, toA);   // E tail .. D head
        frag(hb, e.size() - 150, 400, toB);
        frag(ha, e.size() + 50, 300, toA);    // A .. D
        frag(hb, e.size() + 50, 300, toB);
        armA = e.substr(e.size() - 50) + a.substr(0, 60);
        armB = e.substr(e.size() - 50) + a.substr(0, ov) + b.substr(ov, 30);
    }
    std::string armA, armB;
};

struct LoopFixture {
    std::string e = dna(2000, 601), p = dna(30, 602), q = "G", w = dna(2000, 603);
    std::string unit;   // p q p
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    enum : unsigned { E, R, W };
    LoopFixture(int single, int doubled) {
        unit = p + q + p;
        graph.setK(K);
        graph.nodes.resize(3);
        graph.nodes[E].seq = e + p;
        graph.nodes[R].seq = unit;
        graph.nodes[W].seq = p + w;
        for (auto& n : graph.nodes) n.coverage = 40;
        graph.nodes[R].coverage = 80;
        wpr::edge(graph, E, R); wpr::edge(graph, R, W);
        graph.nodes[R].ends[1].push_back({R, 0});
        graph.nodes[R].ends[0].push_back({R, 1});
        for (const std::string* s : {&e, &w}) wpr::within(pairs, *s, 2);
        const std::string h1 = e + unit + w, h2 = e + unit + q + p + w;   // one pass, one extra copy
        for (int i = 0; i < 8; ++i) wpr::fragment(pairs, h1, e.size() - 150 + static_cast<size_t>(i) * 4, 380);
        const size_t cut = e.size() - 50;
        for (int i = 0; i < single; ++i) pairs.push_back({h1.substr(cut, 50 + unit.size() + 50), dna(100, 700 + static_cast<unsigned>(i))});
        for (int i = 0; i < doubled; ++i) pairs.push_back({h2.substr(cut, 50 + unit.size() + 31 + 50), dna(100, 800 + static_cast<unsigned>(i))});
    }
    std::string joined() const { return e.substr(e.size() - 40) + unit + w.substr(0, 40); }
};

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();

    // ---- R3 ROUTE_LINKED -------------------------------------------------------------------
    {
        const ArmFixture fx(12, 2);
        expect(fx.graph.validate().empty(), "R3 fixture: valid graph");
        const auto reads = store(fx.pairs, "routes-r3");
        const wpr::Run off = wpr::resolve(fx.graph, reads);
        const wpr::Run on = runWith(fx.graph, reads, {{"TESSERACT_ROUTE_LINKED", "1"}});
        std::printf("R3: off A=%d B=%d | on A=%d B=%d | %s\n", off.has(fx.armA), off.has(fx.armB), on.has(fx.armA), on.has(fx.armB),
                    lines(on.log, "[join-guards]").empty() ? "" : lines(on.log, "[join-guards]")[0].c_str());
        expect(off.has(fx.armB) && !off.has(fx.armA), "R3 control: the release takes the better covered arm B (75x against 66x)");
        expect(on.has(fx.armA) && !on.has(fx.armB), "R3: the arm linked to the entry (12 templates against 2) is taken");
        expect(guard(on, "byLinkage") >= 1 && guard(on, "unphased") == 0, "R3: decided by linkage, nothing unphased");
        // equal links: undecided. R3(c) (resolver-4): the endpoint join is kept and the interior is
        // reported as unphased; the end is not refused unless the interior crosses a collapsed core.
        const ArmFixture tie(7, 7);
        const auto tieReads = store(tie.pairs, "routes-r3-tie");
        const wpr::Run tieOff = wpr::resolve(tie.graph, tieReads);
        const wpr::Run tieOn = runWith(tie.graph, tieReads, {{"TESSERACT_ROUTE_LINKED", "1"}});
        expect(guard(tieOn, "unphased") >= 1 && tieOn.contigs == tieOff.contigs, "R3: 7 against 7 is unphased; the endpoint join is kept (the release output), the interior is reported unphased");
    }

    // ---- F4b LOOP_DOMINANCE ----------------------------------------------------------------
    {
        setenv("TESSERACT_EXACT_READ_THREADS", "1", 1);
        const LoopFixture a(9, 1);   // a2-like: the single pass dominates
        expect(a.graph.validate().empty(), "F4b fixture: valid graph with a self-link on R");
        const auto readsA = store(a.pairs, "routes-loop-a");
        const wpr::Run offA = wpr::resolve(a.graph, readsA);
        const wpr::Run onA = runWith(a.graph, readsA, {{"TESSERACT_LOOP_DOMINANCE", "1"}});
        const LoopFixture c(14, 19);   // c2-like: the loop is as supported as the exit
        const auto readsC = store(c.pairs, "routes-loop-c");
        const wpr::Run offC = wpr::resolve(c.graph, readsC);
        const wpr::Run onC = runWith(c.graph, readsC, {{"TESSERACT_LOOP_DOMINANCE", "1"}});
        std::printf("F4b: a2-like off=%d on=%d (dominated=%lld) | c2-like off=%d on=%d (refused=%lld)\n", offA.has(a.joined()), onA.has(a.joined()),
                    guard(onA, "loopDominated"), offC.has(c.joined()), onC.has(c.joined()), guard(onC, "loopRefused"));
        expect(!offA.has(a.joined()) && !offC.has(c.joined()), "F4b control: the release's absolute revisit guard refuses the loop pick in both cases (and the conflicting threads decide nothing)");
        expect(onA.has(a.joined()) && guard(onA, "loopDominated") >= 1, "F4b: 10 reads past the unit against 1 round it: the exit dominates, the pick is joined (evidence replaces the guard)");
        expect(!onC.has(c.joined()) && guard(onC, "loopRefused") >= 1, "F4b: 33 reads past the unit against 19 round it: the loop is a rival, the end stays open");
        unsetenv("TESSERACT_EXACT_READ_THREADS");
        setenv("TESSERACT_EXACT_READ_THREADS", "0", 1);
        // without exact threads there is no read evidence at all: the copy number is not guessed
        const wpr::Run noThreads = runWith(a.graph, readsA, {{"TESSERACT_LOOP_DOMINANCE", "1"}});
        expect(!noThreads.has(a.joined()), "F4b: no single-read evidence, no guess");
    }

    // ---- R9 REPEAT_END_MARK ----------------------------------------------------------------
    {
        std::vector<ts::p2::EndRow> rows(2);
        rows[0].record = 0; rows[0].end = 'L'; rows[0].nonuniqueTail = 282; rows[0].endCn = 5.1;
        rows[1].record = 0; rows[1].end = 'R'; rows[1].nonuniqueTail = 0; rows[1].endCn = 1.0;
        const std::vector<std::string> names = {"NODE_1"}, seqs = {std::string(4198, 'A')};
        const std::string plain = ts::p2::endsTsv(rows, names, seqs);
        setenv("TESSERACT_REPEAT_END_MARK", "1", 1);
        const std::string marked = ts::p2::endsTsv(rows, names, seqs);
        unsetenv("TESSERACT_REPEAT_END_MARK");
        auto cols = [](const std::string& s, size_t line) {
            size_t p = 0;
            for (size_t i = 0; i < line; ++i) p = s.find('\n', p) + 1;
            std::vector<std::string> out;
            std::string cell;
            for (size_t i = p; i < s.size() && s[i] != '\n'; ++i) {
                if (s[i] == '\t') { out.push_back(cell); cell.clear(); } else cell += s[i];
            }
            out.push_back(cell);
            return out;
        };
        expect(cols(plain, 0).size() + 3 == cols(marked, 0).size(), "R9: three columns more with the flag, none without");
        expect(plain == marked.substr(0, 0) + plain && marked.find("repeat_overhang_bp") != std::string::npos && plain.find("repeat_end") == std::string::npos,
               "R9: the header names the columns only with the flag");
        const auto l = cols(marked, 1), r = cols(marked, 2);
        expect(l[l.size() - 3] == "1" && l[l.size() - 2] == "282" && l.back() == "5.100", "R9: the end 282 bp into a 5x repeat is marked with its overhang and depth ratio");
        expect(r[r.size() - 3] == "0" && r[r.size() - 2] == "0" && r.back() == "1.000", "R9: an end in unique sequence is not");
    }
    return finish("test_v18_routes (R3 F4b R9)");
}
