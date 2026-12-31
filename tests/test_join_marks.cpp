// Joins of dead ends, what one fragment may support, the marks a join leaves, and the reads they are judged by:
// arrays and rivals at the gap posterior, one fragment for one join across the stages, marks found again after
// later stages changed a record, qualities read again from the files, and the error rates of the library.
#include <cctype>
#include <cmath>
#include <random>
#include <set>

#include "counter.h"
#include "dropout_bridge.h"
#include "dropout_single.h"
#include "gap_posterior.h"
#include "graph.h"
#include "seqio.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"
#include "util.h"
#include "weak_kmer.h"

using namespace v3r;
namespace gp = ts::gappost;
namespace {
int asked = 0, failed = 0;
void check(bool ok, const std::string& what) {
    ++asked;
    if (!ok) { ++failed; std::fprintf(stderr, "FAIL: %s\n", what.c_str()); }
}
bool has(const std::string& s, const std::string& w) { return s.find(w) != std::string::npos; }
bool inGraph(const ts::UnitigGraph& g, const std::string& w) {
    for (const auto& u : g.nodes) if (!u.deleted && (has(u.seq, w) || has(rc(u.seq), w))) return true;
    return false;
}
void node(ts::UnitigGraph& g, const std::string& s, double c) { ts::Unitig u; u.seq = s; u.coverage = static_cast<float>(c); g.nodes.push_back(u); }
void stages(const char* value) {
    for (const char* e : {"TESSERACT_DROPOUT_SINGLE", "TESSERACT_SINGLE_GUARD", "TESSERACT_TIPS"}) value ? setenv(e, value, 1) : unsetenv(e);
}
std::mt19937 rng(9);
// Pairs of 150 bases, fragments of 310 to 460. No read starts or ends over [lo, hi); `around`: pairs across it stay.
void cover(std::vector<Pair>& out, const std::string& s, double depth, size_t lo, size_t hi, bool around) {
    for (size_t i = 0, m = static_cast<size_t>(depth * static_cast<double>(s.size()) / 300); i < m; ++i) {
        const size_t len = 310 + rng() % 150, at = rng() % (s.size() - len);
        if (hi > lo && (around ? (at < hi && at + 150 > lo) || (at + len - 150 < hi && at + len > lo) : at < hi && at + len > lo)) continue;
        Pair p{s.substr(at, 150), rc(s.substr(at + len - 150, 150))};
        if (rng() & 1) std::swap(p.first, p.second);
        out.push_back(p);
    }
}
std::vector<std::string> pairRows(const std::string& log) { return lines(log, "[gap-posterior-pair]"); }

const int K = 77;
std::string farAway;
std::vector<Pair> rest;                    // the rest of the genome: the rates of false links are measured there
ts::UnitigGraph world() {
    ts::UnitigGraph g;
    g.setK(K);
    for (size_t z = 0; z + 3000 <= farAway.size(); z += 3000) node(g, farAway.substr(z, 2900), 25);
    return g;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    farAway = dna(180000, 5);
    cover(rest, farAway, 25, 0, 0, false);

    {   // ---- the summed insert excess, remembered at whole x
        gp::InsertModel m, plain;
        std::vector<uint64_t> h(900, 0);
        for (size_t s = 200; s < 700; ++s) h[s] = 5 + s % 7;
        m = gp::fitInserts(h);
        bool same = true;
        for (int round = 0; round < 2; ++round)
            for (double x : {-300.0, -1.0, 0.0, 1.0, 64.0, 64.5, 250.0, 699.0, 900.0, 5000.0}) {
                double want = 0;
                for (size_t s = 0; s < m.pdf.size(); ++s) want += m.pdf[s] * std::max(0.0, static_cast<double>(s) - x);
                same = same && m.meanExcess(x) == want;
            }
        check(same, "remembered or not, the mean excess is the sum");
    }
    {   // ---- arrays
        check(gp::arrayShifts("GTGTGTGTG", 0.25) == (std::vector<size_t>{2, 4}), "GTGTGTGTG repeats itself at 2 and 4");
        check(gp::arrayShifts("GATTACAGG", 0.25).empty(), "a word of no period has no shift");
        check(gp::arrayShifts("GTGT", 0.25).empty(), "two equal bases are no array");
        check(gp::arrayShifts("AAAAAA", 1.0).empty(), "without a composition nothing is said");
        std::vector<uint64_t> h(901, 0);
        for (int i = 0; i < 100000; ++i) ++h[250 + rng() % 150 + rng() % 150];
        const gp::InsertModel ins = gp::fitInserts(h);
        auto weigh = [&](const std::string& word, bool crossing, int states) {
            gp::PairInput in;
            in.links = {{false, 409}, {false, 402}};
            if (crossing) in.links.push_back({true, states});
            in.lambdaPerBase = 0.05; in.nullMean = 1e-3; in.structural = 1e-9; in.prior = 1.0 / 130; in.k = K;
            in.tail = dna(67, 71) + word; in.head = word + dna(67, 72);
            in.floorNull.assign(76, 1e-5);
            const gp::PairWeight w = gp::weighPair(in, ins);
            return std::make_pair(gp::matchingLowerBound(w.best, 0, 0, w.total - w.best), w.overlap);
        };
        const double bar = gp::kJoinOdds / (gp::kJoinOdds + 1);
        check(weigh("GATTACAGG", false, 0).first >= bar, "two pairs and nine bases of no period join");
        check(weigh("GTGTGTGTG", false, 0).first < 0.5, "two pairs do not say how many units an array has");
        const auto crossed = weigh("GTGTGTGTG", true, -9), shorter = weigh("GTGTGTGTG", true, -7);
        check(crossed.first >= bar && crossed.second == 9, "a read that crosses does");
        check(shorter.second == 7, "and its distance is the one that is written");
    }
    {   // ---- the written path repeats itself across the junction: left to the stages that test the copy number
        const std::string unit = dna(20, 501), x = dna(6000, 502), y = dna(6000, 503), locus = x + unit + unit + unit + y;
        std::vector<Pair> v = rest;
        cover(v, locus, 25, 6016, 6036, false);
        for (size_t at : {5930, 5945, 5960}) v.push_back({locus.substr(at, 150), rc(locus.substr(at + 200, 150))});
        ts::UnitigGraph g = world();
        node(g, locus.substr(0, 6030), 25);
        node(g, locus.substr(6027), 25);
        StderrCapture cap;
        cap.start();
        const auto st = ts::closeGapsByPosterior(g, store(v, "array"), 2, 1);
        cap.stop();
        check(st.joined == 0 && st.arrays == 1, "a tandem across the junction stays open here: joined " + std::to_string(st.joined) + ", arrays " + std::to_string(st.arrays));
    }
    {   // ---- twelve pairs lead to the true partner over a gap; one chimeric fragment leads to an end that shares 7 bases
        int right = 0, wrong = 0, led = 0;
        for (unsigned s = 0; s < 3; ++s) {
            const std::string L1 = dna(12000, 1800 + s);
            std::string L2 = dna(12000, 1900 + s);
            L2.replace(6000, 7, L1.substr(5993, 7));
            std::vector<Pair> v = rest;
            for (int i = 0; i < 60; ++i) {       // the library's own chimeras
                const std::string second = farAway.substr(rng() % 170000, 220), f = farAway.substr(rng() % 170000, 200) + second;
                v.push_back({f.substr(120, 150), rc(f.substr(270, 150))});
            }
            std::vector<Pair> w = v;
            cover(v, L1, 25, 5990, 6060, true);
            cover(v, L2, 25, 5940, 6010, true);
            const std::string f = L1.substr(5900, 100) + L2.substr(6007, 300);
            v.push_back({f.substr(0, 150), rc(f.substr(250, 150))});
            ts::UnitigGraph g = world(), h = world();
            node(g, L1.substr(0, 6000), 25); node(g, L1.substr(6050), 25); node(g, L2.substr(0, 5950), 25); node(g, L2.substr(6000), 25);
            // The same fragment where nothing leads elsewhere: the two ends are neighbours.
            const std::string M = L1.substr(0, 6000) + L2.substr(6007);
            cover(w, M, 25, 5950, 6050, false);
            w.push_back(v.back());
            node(h, M.substr(0, 6000), 25); node(h, M.substr(5993), 25);
            StderrCapture cap;
            cap.start();
            const auto a = ts::closeGapsByPosterior(g, store(v, "away"), 2, 1);
            const auto b = ts::closeGapsByPosterior(h, store(w, "near"), 2, 1);
            cap.stop();
            wrong += static_cast<int>(a.joined);
            led += static_cast<int>(a.away);
            right += static_cast<int>(b.joined);
        }
        check(wrong == 0 && led >= 2, "one fragment does not outvote twelve pairs: " + std::to_string(wrong) + " joined, " + std::to_string(led) + " refused for them");
        check(right == 3, "the same fragment joins where nothing speaks against it: " + std::to_string(right));
    }
    {   // ---- one fragment, two places: the second one has to find its own evidence
        const std::string locus = dna(12000, 714);
        const size_t c1 = 6000, m2 = 6215, c2 = m2 + 12, ov = 14;
        std::vector<Pair> v = rest;
        cover(v, locus, 25, 5930, 6300, false);
        const std::string f = locus.substr(c1 - 80, 420);
        v.push_back({f.substr(0, 150), rc(f.substr(270, 150))});
        const ts::SequenceStore reads = store(v, "once");
        ts::UnitigGraph g = world();
        node(g, locus.substr(0, c1), 25); node(g, locus.substr(c1 - ov, m2 - c1 + ov), 25); node(g, locus.substr(c2), 25);
        ts::UnitigGraph h = g;
        StderrCapture cap;
        cap.start();
        std::set<uint64_t> spent, none;
        std::vector<ts::dsingle::Junction> js;
        const auto st = ts::closeGapsByPosterior(g, reads, 2, 1, &spent, &js);
        stages("1");
        ts::bridgeDropouts(g, reads, 2, 2, false, &spent);
        ts::bridgeDropouts(h, reads, 2, 2, false, &none);
        stages(nullptr);
        cap.stop();
        const std::string one = locus.substr(c1 - 60, 100), two = locus.substr(m2 - 40, 92);
        check(st.joined == 1 && spent.count(v.size() - 1) == 1, "the posterior joins and hands over the fragment it used");
        check(inGraph(g, one) && !inGraph(g, two), "the bridge does not use the same fragment again");
        check(js.size() == 1 && js[0].overlap == ov && js[0].outLeft.size() == 300 && js[0].outRight.size() >= 200 && std::string(js[0].row) == "posterior_join",
              "one record for the marks of the join");
        check(!js.empty() && std::set<uint8_t>(js[0].weakLeft.begin(), js[0].weakLeft.end()) == std::set<uint8_t>{0} && std::set<uint8_t>(js[0].weakRight.begin(), js[0].weakRight.end()) == std::set<uint8_t>{0},
              "no base is in doubt where the read agrees");
        check(!js.empty() && js[0].tipLeft >= 40 && js[0].tipLeft <= 70 + 30, "the last 70 bases of the left end are read once: its tip is known as unsupported, " + std::to_string(js.empty() ? 0 : js[0].tipLeft));
    }
    {   // ---- a molecule whose two mates cross, and its copy sequenced from the other strand
        const std::string A = dna(6000, 811), w = A.substr(5989), B = w + dna(6000, 911), f = A.substr(5900) + B.substr(11, 110);
        std::string counted[2];
        for (int copy = 0; copy < 2; ++copy) {
            std::vector<Pair> v = rest;
            cover(v, A, 25, 0, 0, false);
            cover(v, B, 25, 0, 0, false);
            v.push_back({f.substr(0, 150), rc(f.substr(60, 150))});
            if (copy) v.push_back({v.back().second, v.back().first});
            ts::UnitigGraph g = world();
            node(g, A, 25); node(g, B, 25);
            StderrCapture cap;
            cap.start();
            ts::closeGapsByPosterior(g, store(v, "swap"), 2, 2);
            for (const std::string& l : pairRows(cap.stop())) if (has(l, "crossing=") && !has(l, "crossing=0")) counted[copy] = l.substr(l.find("links="), 18);
        }
        check(counted[0] == "links=1 crossing=1" && counted[1] == counted[0], "a copied molecule is one link: " + counted[0] + " / " + counted[1]);
    }
    {   // ---- the crossing read spells another base than both tips
        for (int flip = 0; flip < 2; ++flip) {
            const std::string x = dna(6000, 821), y = dna(6000, 822);
            std::string A = x, B = x.substr(5988) + y, f = x.substr(5880) + y.substr(0, 300);
            char& c = f[115];                       // 5 bases inside a's tip, within the 12 both ends hold
            c = c == 'A' ? 'C' : 'A';
            std::vector<Pair> v = rest;
            cover(v, A, 25, 5900, 6000, false);        // the place is thin: nothing else comes near the tips
            cover(v, B, 25, 0, 100, false);
            Pair p{f.substr(0, 150), rc(f.substr(250, 150))};
            v.push_back(flip ? Pair{p.second, p.first} : p);
            v.push_back({x.substr(5800, 150), rc(y.substr(60, 150))});
            ts::UnitigGraph g = world();
            node(g, flip ? rc(A) : A, 25); node(g, B, 25);
            std::vector<ts::dsingle::Junction> js;
            StderrCapture cap;
            cap.start();
            const auto st = ts::closeGapsByPosterior(g, store(v, "doubt"), 2, 1, nullptr, &js);
            const auto rows = pairRows(cap.stop());
            if (st.joined != 1) for (const std::string& l : rows) std::fprintf(stderr, "    %s\n", l.c_str());
            size_t marks = 0;
            for (const auto& j : js) for (uint8_t m : j.weakLeft) marks += m;
            for (const auto& j : js) for (uint8_t m : j.weakRight) marks += m;
            check(st.joined == 1 && js.size() == 1 && marks == 1, "one base in doubt: joined " + std::to_string(st.joined) + ", marks " + std::to_string(marks));
            if (js.empty()) continue;
            js[0].tipLeft = js[0].tipRight = 0;     // the thin tips are marked too: tests/test_dropout_single.cpp
            const std::string rec = A + y;
            std::vector<std::string> written{rec}, edits;
            const auto ms = ts::dsingle::markWeak({rec}, {"c"}, js, written, edits);
            bool only = std::islower(static_cast<unsigned char>(written[0][5995])) != 0;
            for (size_t i = 0; i < rec.size(); ++i) only = only && (i == 5995 || !std::islower(static_cast<unsigned char>(written[0][i])));
            check(ms.located == 1 && only && !edits.empty() && has(edits[0], "posterior_join"), "that base, and no other, is written in lower case");
        }
    }
    {   // ---- marks after later stages changed the record
        const std::string x = dna(500, 1), gap = dna(20, 2), y = dna(500, 3), c = x + gap + y;
        ts::dsingle::Junction j;
        j.left = x.substr(440); j.gap = gap; j.right = y.substr(0, 60);
        j.weak.assign(20, 0);
        for (int i : {5, 6, 13}) j.weak[static_cast<size_t>(i)] = 1;
        j.weakLeft.assign(60, 0); j.weakRight.assign(60, 0); j.weakLeft[58] = 1;
        auto run = [&](std::vector<std::string> recs, std::vector<std::set<size_t>> want, const std::string& what) {
            std::vector<std::string> names, written = recs, edits;
            for (size_t i = 0; i < recs.size(); ++i) names.push_back("r" + std::to_string(i));
            StderrCapture cap;
            cap.start();
            const auto m = ts::dsingle::markWeak(recs, names, {j}, written, edits);
            cap.stop();
            bool ok = true;
            for (size_t r = 0; r < recs.size(); ++r)
                for (size_t i = 0; i < recs[r].size(); ++i)
                    ok = ok && (std::islower(static_cast<unsigned char>(written[r][i])) != 0) == (want[r].count(i) != 0);
            check(ok, what);
            return m;
        };
        const std::set<size_t> own{498, 505, 506, 513};
        auto change = [](std::string s, size_t p) { s[p] = s[p] == 'A' ? 'C' : 'A'; return s; };
        auto shifted = [&](int by) { std::set<size_t> o; for (size_t p : own) o.insert(static_cast<size_t>(static_cast<int>(p) + by)); return o; };
        check(run({c}, {own}, "as built").tolerated == 0, "an exact place needs no tolerance");
        check(run({change(c, 460)}, {own}, "a base of the left flank changed").tolerated == 1, "a changed flank is found");
        run({change(c, 525)}, {own}, "a base of the right flank changed");
        run({change(c, 513)}, {own}, "a base between the flanks changed");
        std::set<size_t> mirrored;
        for (size_t p : own) mirrored.insert(c.size() - 1 - p);
        run({rc(change(c, 460))}, {mirrored}, "a changed flank on the other strand");
        run({c.substr(450)}, {shifted(-450)}, "a record cut inside the left flank");
        run({c.substr(0, 550)}, {own}, "a record cut inside the right flank");
        const std::string z = dna(400, 4), w = dna(400, 5);
        check(run({z + c + w, w + c + z}, {shifted(400), shifted(400)}, "a junction in two records is marked in both").ambiguous == 1, "and counted");
        check(run({z + w}, {{}}, "no such place").notLocated == 1, "a junction that is in no record is reported");
        std::string other = c;
        for (size_t p = 445; p < 580; p += 9) other = change(other, p);
        check(run({other}, {{}}, "a relative at 11 % is another place").notLocated == 1, "and is not taken for it");
    }
    {   // ---- qualities read again from the files, after the reads were corrected and masked
        setenv("TESSERACT_TIPS", "1", 1);
        const auto dir = std::filesystem::temp_directory_path() / ("tesseract-marks-" + std::to_string(getpid()));
        std::filesystem::create_directories(dir);
        ts::Library lib;
        lib.r1 = (dir / "1.fq").string();
        lib.r2 = (dir / "2.fq").string();
        auto write = [&](size_t drop) {
            std::mt19937 r(3);
            for (const std::string& path : {lib.r1, lib.r2}) {
                std::ofstream f(path);
                for (int i = 0; i < 500; ++i) {
                    const auto seed = r();
                    std::string s = dna(40 + r() % 111, seed), q(s.size(), '!');
                    for (char& b : q) b = static_cast<char>(33 + r() % 42);
                    if (i % 7 == 0) s[r() % s.size()] = 'N';
                    if (i == 9) { s.resize(s.size() - drop); q.resize(q.size() - drop); }
                    f << "@" << i << "\n" << s << "\n+\n" << q << "\n";
                }
            }
        };
        write(0);
        ts::SequenceStore a, b;
        std::string error;
        StderrCapture cap;
        cap.start();
        bool ok = a.load({lib}, 3, error) && b.load({lib}, 3, error);
        a.hideOriginals();
        b.dropOriginals();
        const bool gone = !b.hasSequencedQualities() && b.sequencedQualityAt(3, 3) == -1;
        for (size_t r = 0; r < b.size(); r += 3) { b.setBase(r, 5, 2); b.maskRange(r, 10, 20); }
        ok = ok && b.reloadOriginals({lib}, 3);
        bool same = ok && a.size() == b.size() && b.originalsHidden() && b.originalQualityAt(3, 3) == -1;
        for (size_t r = 0; same && r < a.size(); ++r)
            for (uint32_t p = 0; p < a.length(r); ++p)
                same = same && a.sequencedBaseAt(r, p) == b.sequencedBaseAt(r, p) && a.sequencedQualityAt(r, p) == b.sequencedQualityAt(r, p);
        const bool kept = same && b.baseAt(3, 5) == 2 && b.baseAt(3, 12) == -1;
        const size_t before = a.originalQualityBytes(), after = b.originalQualityBytes();
        write(4);
        const bool refused = !b.reloadOriginals({lib}, 3) && !b.hasSequencedQualities();
        cap.stop();
        std::filesystem::remove_all(dir);
        unsetenv("TESSERACT_TIPS");
        check(gone && same, "bases and qualities as sequenced are back, and hidden from the other stages");
        check(kept, "the corrected and masked reads are not touched");
        check(after == before && after <= a.totalBases() * 9 / 8 + 24, "both packed: " + std::to_string(after) + " bytes for " + std::to_string(a.totalBases()) + " bases");
        check(refused, "files that hold other reads now are refused");
    }
    {   // ---- error rates: an N is no error; and the index that measures them has to fit the memory budget
        setenv("TESSERACT_WEAK_KMER", "1", 1);
        const auto dir = std::filesystem::temp_directory_path() / ("tesseract-rates-" + std::to_string(getpid()));
        std::filesystem::create_directories(dir);
        const std::string genome = dna(20000, 77);
        ts::Library lib;
        lib.r1 = (dir / "1.fq").string();
        size_t ns = 0;
        {
            std::ofstream f(lib.r1);
            for (int i = 0; i < 5000; ++i) {
                std::string s = genome.substr(rng() % (genome.size() - 150), 150), q(150, 'I');
                if (i % 8 == 0) { s[75] = 'N'; q[75] = '#'; ++ns; }
                f << "@" << i << "\n" << s << "\n+\n" << q << "\n";
            }
        }
        ts::SequenceStore reads;
        std::string error;
        StderrCapture cap;
        cap.start();
        const bool ok = reads.load({lib}, 2, error);
        ts::KmerCounter counter(31, 2);
        counter.count(reads, {}, 0);
        const auto rates = ts::weakk::measureErrorRates(counter, reads, 31, 5, 2, 1e-3);
        ts::KmerTable plain, tight;
        ts::KmerCounter a(31, 2), b(31, 2);
        a.count(reads, {}, 0);
        a.extractSolid(3, plain);
        b.count(reads, {}, 0);
        b.setWeakKmers(&reads, 1, {});
        b.setMemoryLimit(ts::util::currentMemoryBytes() / 2);
        b.extractSolid(3, tight);
        const std::string log = cap.stop();
        std::filesystem::remove_all(dir);
        unsetenv("TESSERACT_WEAK_KMER");
        check(ok && ns > 600 && rates.confident < 1e-4, "error-free reads: next to no error among confident bases");
        check(has(log, "(0/0)") && rates.other == 1.0, "the Ns are no wrong calls, and a class without data vouches for nothing");
        check(has(log, "[weak_kmer] skipped") && plain.size() == tight.size() && plain.size() > 19000, "an index over the budget: the rung goes on without it");
    }
    std::printf("join marks: %d checks, %d failures\n", asked, failed);
    return failed ? 1 : 0;
}
