// LR (TESSERACT_LOOP_RIVAL, src/rival_cert.h) at resolver level: the real PairedResolver on a small
// graph and simulated pairs, with every other setting at its shipped default.
// (test_rival_cert.cpp covers the arithmetic of the rule; this file covers its wiring.)
//
// A genome is written as a layout of unique segments around one repeat R, for example "ArUrE":
// A R U R E. Its graph is written down directly (k = 31): one node per segment, with R's first and
// last k-1 bases on it, and one node R. R = 150 bp is longer than a 100 bp read, so no read threads
// it, the tandem certificate has nothing to say, and only pairs can decide.
//
// The locus LR exists for is A R U R E. R leads from U to E and back to U; the loop is a candidate
// scored with the pairs between A and U shifted by one period, which a wide fragment distribution
// leaves plausible: a near tie, and the release leaves the end open.
//   1. flag 0 refuses, 1 joins the true sequence, 2 (audit) logs the verdict and writes flag 0's contigs;
//      a second copy of U in tandem is refused although the graph is the same.
//   2. must refuse: a second copy with few wrap fragments, a second true partner of U with thin
//      support, a deep tandem array, no insert model, too few control windows.
//   3. 1, 4 and 6 threads give the same contigs and the same decision lines.
// In every run every contig has to be a piece of the genome: no false adjacency.
#include "test_v3_resolve_util.h"
#include "test_env.h"

#include <algorithm>
#include <functional>
#include <map>
#include <set>

using namespace v3r;

namespace {

constexpr int kK = 31;
constexpr size_t kRepeat = 150, kRead = 100;

struct Piece { char name; size_t at, end; };          // a segment on a molecule, R not included
struct Molecule { std::string seq; std::vector<Piece> pieces; };

struct Case {
    std::vector<std::string> layout;                  // one string per molecule, "ArUrE"
    size_t body = 250;                                // |U|
    size_t flank = 6000;                              // every other segment
    double depthU = 0;                                // node depth of U; 0 = its true copy number x 40
    double step = 2.5;                                // bases between fragment starts
    const char* flag = "1";
    int threads = 2;
    // Keep this fragment? (molecule, start, end, uniform in [0, 1))
    std::function<bool(const Molecule&, size_t, size_t, double)> keep;
};

struct Run {
    std::vector<std::string> seqs;
    std::string log;
    std::vector<Molecule> genome;
};

// First and last bases differ between segments, so that R branches right at its ends.
std::string segment(char name, size_t len) {
    static const std::map<char, int> slot = {{'A', 0}, {'U', 1}, {'E', 2}, {'C', 0}, {'D', 3}};
    std::string s = dna(len, 1000u + static_cast<unsigned>(name));
    s.front() = "ACGT"[slot.at(name)];
    s.back() = "GTCA"[name == 'C' ? 3 : slot.at(name)];
    return s;
}

Run runCase(const Case& c) {
    const size_t ov = kK - 1;
    const std::string R = dna(kRepeat, 77);
    Run out;
    ts::UnitigGraph g;
    g.setK(kK);
    g.nodes.resize(1);
    g.nodes[0].seq = R;
    std::map<char, uint32_t> node;
    std::map<char, int> copies;
    int repeats = 0;
    std::set<std::pair<char, int>> linked;
    for (const std::string& l : c.layout) {
        Molecule m;
        for (size_t i = 0; i < l.size(); ++i) {
            if (l[i] == 'r') { m.seq += R; ++repeats; continue; }
            const std::string s = segment(l[i], l[i] == 'U' ? c.body : c.flank);
            const bool before = i > 0, after = i + 1 < l.size();
            m.pieces.push_back({l[i], m.seq.size(), m.seq.size() + s.size()});
            m.seq += s;
            ++copies[l[i]];
            if (!node.count(l[i])) {
                node[l[i]] = static_cast<uint32_t>(g.nodes.size());
                g.nodes.emplace_back();
                g.nodes.back().seq = (before ? R.substr(R.size() - ov) : "") + s + (after ? R.substr(0, ov) : "");
            }
            const uint32_t u = node[l[i]];
            if (before && linked.insert({l[i], 0}).second) {
                g.nodes[0].ends[1].push_back({u, 0});
                g.nodes[u].ends[0].push_back({0, 1});
            }
            if (after && linked.insert({l[i], 1}).second) {
                g.nodes[u].ends[1].push_back({0, 0});
                g.nodes[0].ends[0].push_back({u, 1});
            }
        }
        out.genome.push_back(std::move(m));
    }
    g.nodes[0].coverage = 40.0 * repeats;
    for (const auto& kv : node) g.nodes[kv.second].coverage = 40.0 * copies[kv.first];
    if (c.depthU > 0) g.nodes[node.at('U')].coverage = c.depthU;

    // Fragments: triangular on 150..750, mean 450, sd 122. Each is read from either strand.
    std::mt19937 rng(11);
    auto uniform = [&]() { return static_cast<double>(rng()) / 4294967296.0; };
    std::vector<Pair> pairs;
    for (const Molecule& m : out.genome)
        for (double p = 0; p < static_cast<double>(m.seq.size()); p += c.step) {
            const size_t at = static_cast<size_t>(p), frag = 150 + rng() % 301 + rng() % 301;
            const double coin = uniform();
            const bool swap = (rng() & 1u) != 0;
            if (at + frag > m.seq.size()) continue;
            if (c.keep && !c.keep(m, at, at + frag, coin)) continue;
            Pair pr{m.seq.substr(at, kRead), rc(m.seq.substr(at + frag - kRead, kRead))};
            if (swap) std::swap(pr.first, pr.second);
            pairs.push_back(std::move(pr));
        }

    testenv::clearTesseractEnv();                     // the shipped defaults ...
    setFlag("TESSERACT_LOOP_RIVAL", c.flag);          // ... and the rule
    const ts::SequenceStore reads = store(pairs, "loop-rival");
    StderrCapture cap;
    cap.start();
    ts::PairedResolver r(g, reads, c.threads, 2, 3.0, 0.10);
    r.setScaffolding(true);
    r.buildSupport();
    std::vector<double> covs;
    r.resolve(out.seqs, covs);
    out.log = cap.stop();
    unsetenv("TESSERACT_LOOP_RIVAL");
    if (std::getenv("V3R_DUMP_LOG")) std::printf("%s", out.log.c_str());
    return out;
}

// The pieces of a contig between runs of N, in order, on one strand of one molecule, without overlap.
bool onGenome(const std::string& contig, const std::vector<Molecule>& genome) {
    for (const std::string& s : {contig, rc(contig)})
        for (const Molecule& m : genome) {
            size_t at = 0, p = 0;
            bool ok = true;
            while (ok && p < s.size()) {
                const size_t b = s.find_first_not_of('N', p);
                if (b == std::string::npos) break;
                const size_t e = std::min(s.find('N', b), s.size());
                const size_t hit = m.seq.find(s.substr(b, e - b), at);
                ok = hit != std::string::npos;
                if (ok) at = hit + (e - b);
                p = e;
            }
            if (ok) return true;
        }
    return false;
}
bool allTrue(const Run& r) {
    return !r.seqs.empty() && std::all_of(r.seqs.begin(), r.seqs.end(), [&](const std::string& s) { return onGenome(s, r.genome); });
}
bool holds(const Run& r, const std::string& what) {
    for (const std::string& s : r.seqs)
        if (s.find(what) != std::string::npos || rc(s).find(what) != std::string::npos) return true;
    return false;
}
bool has(const std::string& line, const std::string& what) { return line.find(what) != std::string::npos; }
bool every(const std::vector<std::string>& v, const std::string& what) {
    return !v.empty() && std::all_of(v.begin(), v.end(), [&](const std::string& l) { return has(l, what); });
}
std::vector<std::string> verdicts(const Run& r) { return lines(r.log, "[loop-rival] "); }
long long result(const Run& r, const char* key) {
    const auto l = lines(r.log, "[loop-rival-result]");
    return l.size() == 1 ? field(l[0], key) : -1;
}
Run show(const char* name, const Case& c) {
    const Run r = runCase(c);
    std::printf("[%s] flag=%s threads=%d contigs:", name, c.flag, c.threads);
    for (const std::string& s : r.seqs) std::printf(" %zu%s", s.size(), onGenome(s, r.genome) ? "" : "(FALSE)");
    std::printf("\n");
    for (const std::string& l : verdicts(r)) std::printf("    %s\n", l.c_str());
    return r;
}
Case with(Case c, const char* flag, int threads = 2) { c.flag = flag; c.threads = threads; return c; }


// Does the fragment [s, e) start in segment `a` (or the R before it) and end past the start of the next one, `b`?
bool crosses(const Molecule& m, char a, char b, size_t s, size_t e) {
    for (size_t i = 0; i + 1 < m.pieces.size(); ++i) {
        const Piece &x = m.pieces[i], &y = m.pieces[i + 1];
        if (x.name == a && y.name == b && s + kRepeat >= x.at && s < x.end && e > y.at) return true;
    }
    return false;
}

const Case& oneCopy() {
    static const Case c = [] { Case x; x.layout = {"ArUrE"}; return x; }();
    return c;
}
// The same graph with U `n` times in tandem. The node depth of U is set by hand to 1.25 copies: at
// its true depth U is a repeat to the resolver, no end of it is ever tried, and LR is not asked.
// Here the depth has failed to show the copies (a coverage dip), and the pairs alone have to.
Case tandemCopies(int n) {
    Case c;
    std::string l = "A";
    for (int i = 0; i < n; ++i) l += "rU";
    c.layout = {l + "rE"};
    c.depthU = 50;
    return c;
}
// U between A and E, and between C and D elsewhere, the second place read thinly around U.
Case secondPartner() {
    Case c;
    c.layout = {"ArUrE", "CrUrD"};
    c.depthU = 55;
    c.keep = [](const Molecule& m, size_t s, size_t e, double u) {
        if (crosses(m, 'C', 'U', s, e)) return u < 0.15;
        if (crosses(m, 'U', 'D', s, e)) return u < 0.45;
        return true;
    };
    return c;
}

void flagTests() {
    std::printf("flag 0, 1, 2\n");
    const Run off = show("one copy", with(oneCopy(), "0"));
    const std::string locus = off.genome[0].seq;
    const auto tie = lines(off.log, "[resolveflags]");
    expect(off.seqs.size() == 2 && !holds(off, locus) && allTrue(off), "flag 0: the end of U stays open, two true contigs");
    expect(!tie.empty() && field(tie[0], "tie") > 0, "flag 0: refused by the tie ratio");
    expect(off.log.find("[loop-rival") == std::string::npos && off.log.find("[rival-cal]") == std::string::npos, "flag 0: the rule prints nothing");

    const Run on = show("one copy", with(oneCopy(), "1"));
    expect(on.seqs.size() == 1 && (on.seqs[0] == locus || rc(on.seqs[0]) == locus), "flag 1: one contig, the true sequence base for base");
    expect(verdicts(on).size() == 1 && every(verdicts(on), "verdict=refuted") && field(verdicts(on)[0], "wrap") == 0 &&
           result(on, "removed") > 0 && result(on, "joins") == 1, "flag 1: no wrap fragment, the loop rival is refuted, one join is LR's");

    const Run audit = show("one copy", with(oneCopy(), "2"));
    expect(audit.seqs == off.seqs, "flag 2 (audit): contigs identical to flag 0");
    expect(verdicts(audit).size() == 1 && every(verdicts(audit), "verdict=refuted") && every(verdicts(audit), "mode=audit") &&
           result(audit, "removed") == 0 && result(audit, "joins") == 0, "flag 2: the verdict is logged and nothing is decided");
}

// LR was asked, kept the rival for `reason`, and the contigs are flag 0's.
void mustRefuse(const char* name, const Case& c, const char* reason) {
    const std::string n = name;
    const Run off = show(name, with(c, "0")), on = show(name, with(c, "1"));
    expect(!verdicts(on).empty() && every(verdicts(on), "verdict=kept") && every(verdicts(on), std::string("reason=") + reason),
           n + ": asked, and the loop rival is kept (" + reason + ")");
    expect(on.seqs == off.seqs && result(on, "joins") == 0, n + ": no join, contigs as with flag 0");
    expect(allTrue(on), n + ": no false adjacency");
}

void refusalTests() {
    std::printf("must refuse\n");
    mustRefuse("two copies in tandem", tandemCopies(2), "posterior_not_decisive");
    {
        Case c = tandemCopies(2);
        c.keep = [](const Molecule& m, size_t s, size_t e, double u) { return !crosses(m, 'U', 'U', s, e) || u < 0.25; };
        mustRefuse("two copies, the junction between them read at a quarter", c, "posterior_not_decisive");
        const Run r = runCase(with(c, "1"));
        expect(!verdicts(r).empty() && field(verdicts(r)[0], "wrap") > 0 && field(verdicts(r)[0], "wrap") < 12, "    (it has a few wrap fragments only)");
    }
    mustRefuse("six copies in tandem", tandemCopies(6), "posterior_not_decisive");
    {
        Case c = tandemCopies(6);
        c.depthU = 0;
        const Run off = show("six copies at their true depth", with(c, "0")), on = show("six copies at their true depth", with(c, "1"));
        expect(verdicts(on).empty() && on.seqs == off.seqs && allTrue(on), "six copies at their true depth: U is a repeat, LR is not asked, contigs as with flag 0");
    }
    {
        // LR is right that no second U follows, and wrong to read that as "then E": D still ties.
        const Run off = show("second partner", with(secondPartner(), "0")), on = show("second partner", with(secondPartner(), "1"));
        const auto tie = lines(on.log, "[resolveflags]");
        expect(every(verdicts(on), "verdict=refuted") && result(on, "removed") > 0, "second partner: the loop rival is refuted and leaves the tie");
        expect(result(on, "joins") == 0 && !tie.empty() && field(tie[0], "tie") > 0 && on.seqs == off.seqs,
               "second partner: the thin true partner still ties with the pick, no join, contigs as with flag 0");
        expect(allTrue(on), "second partner: no false adjacency");
    }
    {
        // Too few same-unitig pairs to fit an insert model (< 1000).
        Case c = oneCopy();
        c.step = 20;
        mustRefuse("no insert model", c, "few_controls");
        const auto cal = lines(runCase(with(c, "1")).log, "[rival-cal]");
        expect(cal.size() == 1 && field(cal[0], "ready") == 0, "no insert model: the calibration reports ready=0");
        // An insert model, but single-copy sequence for fewer than 64 control windows.
        Case s = oneCopy();
        s.flank = 700;
        s.step = 0.5;
        mustRefuse("too few control windows", s, "few_controls");
        const Run r = runCase(with(s, "1"));
        expect(!verdicts(r).empty() && field(verdicts(r)[0], "controls") > 0 && field(verdicts(r)[0], "controls") < 64 &&
               field(verdicts(r)[0], "wrap") == 0, "too few control windows: no wrap fragment, and still kept");
    }
}

void threadTests() {
    std::printf("1, 4 and 6 threads\n");
    const std::vector<std::pair<std::string, Case>> cases = {
        {"one copy", oneCopy()}, {"two copies in tandem", tandemCopies(2)}, {"second partner", secondPartner()}};
    for (const auto& kv : cases)
        for (const char* flag : {"1", "2"}) {
            const Run one = runCase(with(kv.second, flag, 1));
            for (int t : {4, 6}) {
                const Run many = runCase(with(kv.second, flag, t));
                expect(many.seqs == one.seqs && !verdicts(one).empty() && verdicts(many) == verdicts(one) &&
                       lines(many.log, "[rival-cal]") == lines(one.log, "[rival-cal]") &&
                       lines(many.log, "[loop-rival-result]") == lines(one.log, "[loop-rival-result]"),
                       kv.first + ", flag " + flag + ": " + std::to_string(t) + " threads = 1 thread (contigs, calibration, verdicts)");
            }
        }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    flagTests();
    refusalTests();
    threadTests();
    return finish("test_loop_rival_resolve");
}
