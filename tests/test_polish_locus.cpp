// TESSERACT_POLISH_LOCUS: src/polish_locus.{h,cpp} and SequenceStore::asSequenced.
#include "steady_draws.h"
#include "counters.h"
#include "polish_locus.h"
#include "polish.h"
#include "test_env.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <thread>
#include <unistd.h>

using namespace ts;
namespace {

size_t checks = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { std::fprintf(stderr, "FAIL: %s\n", what.c_str()); std::exit(1); }
}

double pois(double m, int n) { return m <= 0 ? n == 0 : std::exp(n * std::log(m) - m - std::lgamma(n + 1.0)); }
double choose(int n, int k) { return std::exp(std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0)); }

// The model written out latent by latent, no logarithms, no shared code.
double bruteForce(const uint32_t x[2], const uint32_t y[2], const locus::DepthPrior& prior, double share,
                  const locus::Rates& r, bool hidden) {
    double norm = 0;
    for (int n = 1; n <= 1048576; ++n) norm += 1.0 / n;
    const int nx = int(x[0] + x[1]), ny = int(y[0] + y[1]);
    double total = 0;
    for (const auto& w : prior.points) {
        auto own = [&](int n) {
            double p = (1 - r.foreign) * pois(w.first * share, n);
            for (int j = 1; j <= n; ++j) p += r.foreign / (j * norm) * pois(w.first * share, n - j);
            return p;
        };
        double misread = (1 - r.foreign) * own(nx + ny);
        for (int s = 0; s < 2; ++s) {
            const int n = int(x[s] + y[s]), k = int(y[s]);
            const double independent = choose(n, k) * std::pow(r.error, k) * std::pow(1 - r.error, n - k);
            misread *= (1 - r.systematic) * independent + (k ? r.systematic / (n + 1.0) : 0.0);
        }
        total += w.second * (misread + (ny ? r.foreign / (ny * norm) * own(nx) : 0.0));
        if (hidden && ny && prior.crossing >= 0) {
            // own depth d ~ Poisson(d * crossingShare) = crossing, prior 1/d or flat, by quadrature; the larger
            double p = 0, z = 1;
            for (int flat = 0; flat < 2; ++flat) {
                double zz = 0, pp = 0;
                const double e = flat ? std::max(prior.crossingShare, share) : prior.crossingShare;
                for (double d = 0.0005; d < 80; d += 0.001) {
                    const double post = flat ? pois(d * e, int(prior.crossing)) : prior.crossing > 0 ? pois(d * e, int(prior.crossing)) / d : 0;
                    zz += post;
                    pp += post * pois(d * share, nx);
                }
                p = std::max(p, zz > 0 ? pp / zz : nx == 0 ? 1.0 : 0.0);
            }
            total += w.second * r.foreign * own(nx + ny) * p / z;
        }
    }
    return total;
}

locus::DepthPrior depthAround(double depth, size_t contigWindows = 60, size_t libraryWindows = 50000,
                              double libraryDepth = 40) {
    std::mt19937 g(7);
    std::vector<double> c, l;
    for (size_t i = 0; i < contigWindows; ++i) c.push_back(depth * std::exp(draws::normal_distribution<double>(0, 0.3)(g)));
    for (size_t i = 0; i < libraryWindows; ++i) l.push_back(libraryDepth * std::exp(draws::normal_distribution<double>(0, 0.3)(g)));
    return locus::makeDepthPrior(c, l);
}

locus::Counts counts(uint32_t c0, uint32_t c1, uint32_t a0, uint32_t a1) {
    locus::Counts n;
    n.cur[0] = c0; n.cur[1] = c1; n.alt[0] = a0; n.alt[1] = a1;
    return n;
}

const locus::Rates kRates{0.001, 1e-5, 1e-5, 1.0 / 5e6};

void testDecision() {
    for (int crossing : {-1, 0, 4}) {
    locus::DepthPrior small = locus::makeDepthPrior({3, 5, 8}, {4, 6, 6, 20});
    small.crossing = crossing;
    small.crossingShare = 0.9;
    double mass = 0;
    for (const auto& p : small.points) mass += p.second;
    check(std::fabs(mass - 1) < 1e-12, "depth prior sums to one");
    for (uint32_t a = 0; a < 5; ++a) for (uint32_t b = 0; b < 4; ++b) for (uint32_t c = 0; c < 5; ++c) for (uint32_t d = 0; d < 4; ++d) {
        const locus::Rates r{0.01, 0.02, 0.03, 0.001};
        const locus::Counts n = counts(a, b, c, d);
        const locus::Decision x = locus::decide(n, small, 0.8, r);
        const double lc = bruteForce(n.cur, n.alt, small, 0.8, r, true), la = bruteForce(n.alt, n.cur, small, 0.8, r, false);
        check(std::fabs(x.logCurrent - std::log(lc)) < 1e-6 && std::fabs(x.logAlternate - std::log(la)) < 1e-6,
              "likelihoods equal the latent enumeration");
        const double post = la * r.wrong / (la * r.wrong + lc * (1 - r.wrong));
        check(std::fabs(x.errorProbability - post) < 1e-6, "posterior equals the latent enumeration");
    }
    }
    // The contig's windows look deep, but few fragments cross the place where the deep copy leaves.
    for (double deep : {30.0, 100.0, 400.0}) for (int own : {0, 1, 3}) {
        locus::DepthPrior p = depthAround(deep);
        const uint32_t n = uint32_t(deep / 2);
        check(locus::decide(counts(0, 0, n, n), p, 1, kRates).change, "no reads leave the contig: changed");
        p.crossing = own;
        check(!locus::decide(counts(0, 0, n, n), p, 1, kRates).change, "a hidden shallow copy: open");
        p.crossing = deep;
        check(locus::decide(counts(0, 0, n, n), p, 1, kRates).change, "reads leave, but as many cross as cover the column: changed");
    }
    for (int insert : {150, 230, 400}) for (size_t gap : {0u, 20u, 100u, 300u}) {
        size_t across = 0, over = 0;   // fragment at 0, gap or column at every place inside
        for (int x = 0; x < insert; ++x) { across += x >= 100 && x + int(gap) <= insert - 100; over += x < 100 || x >= insert - 100; }
        check(std::fabs(locus::gapShare({insert}, 100, gap) - double(across) / double(over)) < 1e-9, "gapShare equals enumeration");
    }
    { locus::DepthPrior p = depthAround(100); p.crossing = 0; p.crossingShare = 0;
      check(!locus::decide(counts(0, 0, 50, 50), p, 1, kRates).change, "nothing can be seen to cross: open"); }
    const std::string text = "ACGTACGGTTCAGGATCCATTGACCTGATCGGATTACAGCTA";
    auto codes = [](const std::string& t) { std::vector<int8_t> v; for (char ch : t) v.push_back(int8_t(baseCode(ch))); return v; };
    std::string bent = text.substr(0, 25) + text.substr(26);   // one base missing: the tail is out of phase
    const auto span = locus::votingSpan(codes(bent), text, 0);
    check(span.first == 0 && span.second >= 25 && span.second <= 28, "voting span ends at a deletion");
    std::string one = text;
    one[20] = one[20] == 'A' ? 'C' : 'A';
    check(locus::votingSpan(codes(one), text, 0) == std::make_pair(size_t{0}, text.size()), "a single difference does not end the voting span");
    check(locus::votingSpan(codes(text), "GG" + text, 2).second == text.size() && locus::votingSpan(codes(text), text.substr(5), -5).second == text.size(), "voting span: offsets, and bases beyond the contig do not end it");
    // Unanimous alternate at the contig's own depth.
    check(!locus::decide(counts(0, 0, 1, 0), depthAround(0.3), 1, kRates).change, "0.3x: open");
    check(!locus::decide(counts(0, 0, 1, 1), depthAround(1), 1, kRates).change, "1x: open");
    check(locus::decide(counts(0, 0, 10, 10), depthAround(20), 1, kRates).change, "20x: changed");
    check(locus::decide(counts(0, 0, 50, 50), depthAround(100), 1, kRates).change, "100x: changed");
    check(locus::decide(counts(0, 0, 500, 500), depthAround(1000), 1, kRates).change, "1000x: changed");
    // A rare molecule sharing sequence with a deep one: every read shows the deep copy's base.
    for (double own : {0.3, 1.0})
        for (uint32_t deep : {5u, 50u, 500u}) {
            check(!locus::decide(counts(0, 0, deep, deep), depthAround(own), 1, kRates).change, "rare copy under a deep one, unseen: open");
            check(!locus::decide(counts(1, 0, deep, deep), depthAround(own), 1, kRates).change, "rare copy under a deep one, seen once: open");
        }
    check(!locus::decide(counts(5, 5, 500, 500), depthAround(10), 1, kRates).change, "10x copy under a 1000x one: open");
    check(!locus::decide(counts(20, 20, 30, 31), depthAround(40), 1, kRates).change, "two copies: open");
    check(!locus::decide(counts(0, 0, 0, 30), depthAround(30), 1, kRates).change, "one read strand only: open");
    check(!locus::decide(counts(0, 0, 3, 3), depthAround(40), 0.05, kRates).change, "contig end where few fragments fit: open");
    check(!locus::decide(counts(0, 0, 20, 20), locus::DepthPrior(), 1, kRates).change, "no calibration: open");
    check(!locus::decide(counts(0, 0, 10, 10), locus::makeDepthPrior({20}, {20, 20, 20}), 1, kRates).change, "four windows do not exclude depth zero: open");
    check(locus::decide(counts(30, 30, 0, 0), depthAround(60), 1, kRates).errorProbability < 1e-9, "supported base: small error probability");
}

// Columns drawn from the model: among changes, the written base was wrong at least 100 times in 101.
void testCalibration() {
    std::mt19937_64 g(11);
    draws::uniform_real_distribution<double> u(0, 1);
    size_t changed = 0, wrongChange = 0, errors = 0;
    for (double depth : {0.3, 1.0, 10.0, 100.0}) {
        const locus::Rates r{0.002, 0.05, 0.03, 0.02};   // high rates, so that rare events are seen
        const locus::DepthPrior prior = depthAround(depth, 60, 2000, depth);
        std::vector<double> w;
        for (const auto& p : prior.points) w.push_back(p.second);
        draws::discrete_distribution<size_t> pick(w.begin(), w.end());
        for (int i = 0; i < 40000; ++i) {
            const bool wrong = u(g) < r.wrong;
            const double d = prior.points[pick(g)].first;
            uint32_t n[2][2] = {{0, 0}, {0, 0}};   // [0 = true base, 1 = the other][strand]
            auto foreign = [&](uint32_t* to) {
                if (u(g) >= r.foreign) return false;
                const int c = int(std::exp(u(g) * std::log(1048576.0)));
                for (int k = 0; k < std::min(c, 3000); ++k) ++to[g() & 1];
                return true;
            };
            const int own = d > 0 ? draws::poisson_distribution<int>(d)(g) : 0;
            for (int k = 0; k < own; ++k) ++n[0][g() & 1];
            foreign(n[0]);
            if (!foreign(n[1]))
                for (int s = 0; s < 2; ++s) {
                    const double flip = u(g) < r.systematic ? u(g) : r.error;
                    const uint32_t t = n[0][s];
                    for (uint32_t k = 0; k < t; ++k) if (u(g) < flip) { --n[0][s]; ++n[1][s]; }
                }
            const int c = wrong ? 1 : 0;   // the written base is the other one when it is wrong
            const locus::Counts q = counts(n[c][0], n[c][1], n[1 - c][0], n[1 - c][1]);
            errors += wrong;
            if (q.altAll() <= q.curAll()) continue;
            if (locus::decide(q, prior, 1, r).change) { ++changed; wrongChange += !wrong; }
        }
    }
    std::printf("calibration: %zu wrong bases, %zu changed, %zu of them wrongly\n", errors, changed, wrongChange);
    check(changed > errors / 4, "calibration: errors are found");
    check(wrongChange <= 2 + changed / 50, "calibration: wrong changes stay at the stated rate");
}

void testPieces() {
    check(std::fabs(locus::poissonUpper(0) - 2.9957) < 0.06, "zero events: upper bound near 3");
    check(std::fabs(locus::poissonUpper(10) - 16.962) < 0.05, "ten events: upper bound near 17");
    for (int insert : {80, 150, 300, 500}) for (size_t len : {200u, 450u, 2000u}) for (size_t p = 0; p < len; p += 13) {
        size_t fit = 0, all = 0;   // every start of the fragment, on and off the contig
        for (long s = long(p) - insert + 1; s <= long(p); ++s) {
            const long x = long(p) - s;
            if (x >= 100 && x < insert - 100) continue;
            ++all;
            fit += s >= 0 && s + insert <= long(len);
        }
        check(std::fabs(locus::coverShare({insert}, 100, p, len - 1 - p) - double(fit) / double(all)) < 1e-12, "coverShare equals enumeration");
    }
}

std::string randomSeq(std::mt19937& g, size_t n) {
    std::string s;
    while (s.size() < n) s += "ACGT"[g() & 3];
    return s;
}
std::string rc(const std::string& s) {
    std::string o(s.rbegin(), s.rend());
    for (char& c : o) c = c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : 'C';
    return o;
}
struct Fastq {
    std::string dir, r1, r2;
    std::ofstream a, b;
    size_t n = 0;
    Fastq() {
        testenv::Scratch t("tesseract-locus");
        dir = mkdtemp(t);
        r1 = dir + "/1.fq"; r2 = dir + "/2.fq";
        a.open(r1); b.open(r2);
    }
    ~Fastq() { std::remove(r1.c_str()); std::remove(r2.c_str()); rmdir(dir.c_str()); }
    // Returns how many fragments hold `at` with 20 bases of one read on both sides.
    size_t fragments(std::mt19937& g, const std::string& molecule, double depth, size_t shortest = 250, size_t at = 0) {
        size_t holds = 0;
        const size_t count = size_t(depth * double(molecule.size()) / 200.0 + 0.5);
        for (size_t i = 0; i < count; ++i) {
            const size_t insert = shortest + g() % 100;
            const size_t s = g() % (molecule.size() - insert);
            auto in = [&](size_t a) { return a + 20 <= at && at + 20 <= a + 100; };
            holds += in(s) || in(s + insert - 100);
            std::string f = molecule.substr(s, insert);
            if (g() & 1) f = rc(f);
            const std::string q(100, 'I');
            a << "@r" << n << "/1\n" << f.substr(0, 100) << "\n+\n" << q << "\n";
            b << "@r" << n++ << "/2\n" << rc(f).substr(0, 100) << "\n+\n" << q << "\n";
        }
        return holds;
    }
};
// What the corrector does to a shallow copy: every read base at `site` of `truth` becomes `to`.
size_t overcorrect(SequenceStore& reads, const std::string& truth, size_t site, char to) {
    const std::string word = truth.substr(site - 12, 25), back = rc(word);
    size_t n = 0;
    for (size_t r = 0; r < reads.size(); ++r) {
        const std::string s = reads.decode(r);
        size_t p = s.find(word);
        if (p != std::string::npos) { reads.setBase(r, uint32_t(p + 12), baseCode(to)); ++n; }
        p = s.find(back);
        if (p != std::string::npos) { reads.setBase(r, uint32_t(p + 12), 3 - baseCode(to)); ++n; }
    }
    return n;
}
char other(char c) { return c == 'A' ? 'C' : 'A'; }

void testEngine(double depth, bool expected) {
    const std::string at = std::to_string(depth) + "x: ";
    std::mt19937 g(3);
    const std::string deep = randomSeq(g, 60000), truth = randomSeq(g, 12000);
    Fastq fq;
    fq.fragments(g, deep, 40);
    fq.fragments(g, truth, depth);
    fq.a.close(); fq.b.close();
    std::string wrong = truth;
    wrong[6000] = other(truth[6000]);
    for (int remember = 0; remember < 2; ++remember) {
        SequenceStore reads;
        std::string err;
        Library lib;
        lib.r1 = fq.r1; lib.r2 = fq.r2;
        check(reads.load({lib}, 2, err), "load " + err);
        const std::string first = reads.decode(0);
        if (remember) reads.rememberInput();
        const size_t touched = overcorrect(reads, truth, 6000, wrong[6000]);
        reads.maskRange(0, 10, 30);
        for (int c = 1; c < 4; ++c) reads.setBase(0, 50, (baseCode(first[50]) + c) & 3);   // changed more than once
        reads.setBase(0, 50, baseCode(first[50]));
        reads.sortReplaced();
        if (remember) {
            std::vector<int8_t> back;
            reads.asSequenced(0, back);
            for (size_t i = 0; i < first.size(); ++i) check(back[i] == baseCode(first[i]), "asSequenced undoes correction and masks");
        }
        std::vector<std::string> contigs = {deep, wrong};
        polishContigs(contigs, reads, 2, 31, 15, 0.9);
        check(contigs[1] == wrong, at + "the majority of corrected reads keeps the wrong base");
        check(locus::run(contigs, reads, 2, 0).changed == 0 && contigs[1] == wrong, at + "mode 0 does nothing");
        const locus::Stats audit = locus::run(contigs, reads, 2, 2);
        check(contigs[1] == wrong, at + "audit leaves the contigs alone");
        const locus::Stats act = locus::run(contigs, reads, 2, 1);
        check(act.changed == audit.changed, at + "audit reports what act does");
        const bool fixed = remember && expected;
        check(contigs[0] == deep, at + "the other contig is untouched");
        check(contigs[1] == (fixed ? truth : wrong), at + (fixed ? "restored from the reads as sequenced" : "left as written"));
        std::printf("engine %s remember=%d touched=%zu changed=%zu\n", at.c_str(), remember, touched, act.changed);
    }
}

// The failure measured on real assemblies: a 400 bp repeat, both copies assembled, the second one
// written with the first one's base. The copies then share every k-mer around the site.
void testTwinCopies(double depth, bool expected) {
    const std::string at = std::to_string(depth) + "x twin copies: ";
    std::mt19937 g(17);
    std::string first = randomSeq(g, 400), second = first;
    second[200] = other(first[200]);
    const std::string a = randomSeq(g, 12000), b = randomSeq(g, 6000), c = randomSeq(g, 6000);
    const std::string truth = b + second + c, wrong = b + first + c, twin = a + first + randomSeq(g, 12000);
    Fastq fq;
    fq.fragments(g, twin, 40);
    fq.fragments(g, truth, depth);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    reads.rememberInput();
    reads.sortReplaced();
    std::vector<std::string> contigs = {twin, wrong};
    polishContigs(contigs, reads, 2, 31, 15, 0.9);
    check(contigs[1] == wrong, at + "the majority polisher has no votes there");
    locus::run(contigs, reads, 2, 1);
    check(contigs[0] == twin, at + "the right copy keeps its base");
    check(contigs[1] == (expected ? truth : wrong), at + (expected ? "the wrong copy gets its own base" : "left as written"));
    contigs = {twin, truth};
    locus::run(contigs, reads, 2, 1);
    check(contigs[0] == twin && contigs[1] == truth, at + "two right copies stay different");
}

// A copy at `rare`x carries the written base; a copy at `deep`x of the same 3 kb carries another.
// The contig is the rare molecule: its base must survive whatever the depth ratio.
void testRareCopy(double rare, double deep) {
    std::mt19937 g(5);
    const std::string shared = randomSeq(g, 3000), chromosome = randomSeq(g, 40000);
    std::string mine = shared, theirs = shared;
    theirs[1500] = other(shared[1500]);
    const std::string right = randomSeq(g, 4000), plasmid = randomSeq(g, 4000) + mine + right;
    Fastq fq;
    fq.fragments(g, chromosome, 40);
    const std::string right2 = randomSeq(g, 4000), left2 = randomSeq(g, 4000);
    fq.fragments(g, left2 + theirs + right2, deep);
    fq.fragments(g, plasmid, rare);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    reads.rememberInput();
    reads.sortReplaced();
    std::vector<std::string> contigs = {chromosome, plasmid};
    const locus::Stats st = locus::run(contigs, reads, 2, 1);
    if (rare >= 10) check(st.mixed >= 1, "a column with two real bases is counted as mixed");
    check(contigs[1] == plasmid && contigs[0] == chromosome,
          "copy-specific base kept: " + std::to_string(rare) + "x against " + std::to_string(deep) + "x");
}

// Most of the contig is shared with a deep molecule, only its flanks are its own.
void testHiddenCopy(double own, double deep, size_t flank) {
    std::mt19937 g(31);
    const std::string shared = randomSeq(g, 30000), chromosome = randomSeq(g, 60000);
    std::string mine = shared;
    for (size_t p = 5000; p < 30000; p += 5000) mine[p] = other(shared[p]);
    const std::string behind = randomSeq(g, flank), contig = randomSeq(g, flank) + mine + behind;
    const std::string left = randomSeq(g, 4000), right = randomSeq(g, 4000);
    Fastq fq;
    fq.fragments(g, chromosome, 40);
    fq.fragments(g, left + shared + right, deep);
    const std::string own2 = randomSeq(g, 2000), own1 = randomSeq(g, 2000);
    fq.fragments(g, own1 + contig + own2, own);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    std::vector<std::string> contigs = {chromosome, contig, left, right};
    const locus::Stats st = locus::run(contigs, reads, 2, 1);
    check(st.exits >= 1, "the border of the shared stretch is seen");
    check(contigs[1] == contig, "bases of a " + std::to_string(own) + "x copy sharing 30 kb with a " + std::to_string(deep) + "x one, flank " + std::to_string(flank));
}

// The borders one at a time: the shared stretch reaches the other end of the contig. Then two borders:
// where a third molecule leaves, the deep one still crosses, and that place says nothing about the own depth.
void testBorders(int kind) {
    std::mt19937 g(77 + kind);
    const std::string shared = randomSeq(g, 24000), chromosome = randomSeq(g, 60000);
    std::string mine = shared;
    for (size_t p = 4000; p < 24000; p += 4000) mine[p] = other(shared[p]);
    const std::string flank = randomSeq(g, 300), beyond = randomSeq(g, 3000);
    const std::string contig = kind == 1 ? mine + flank : flank + mine;
    Fastq fq;
    fq.fragments(g, chromosome, 40);
    fq.fragments(g, beyond + shared + beyond, 100);
    const std::string right = randomSeq(g, kind == 1 ? 2000 : 500), left = randomSeq(g, kind == 1 ? 500 : 2000);
    fq.fragments(g, left + contig + right, 1);
    if (kind == 2) fq.fragments(g, shared.substr(0, 14000) + randomSeq(g, 3000), 30);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    std::vector<std::string> contigs = {chromosome, contig};
    const locus::Stats st = locus::run(contigs, reads, 2, 1);
    check(st.exits >= (kind == 2 ? 2u : 1u), "borders are seen");
    check(contigs[1] == contig, "hidden copy with border kind " + std::to_string(kind));
}

// The border of the shared stretch is a run of N: no read crosses it, but the own copy's pairs do. The same
// with one molecule only, where the written base is wrong and must be corrected in spite of the gap.
void testGap(size_t left, double own, double deep) {
    std::mt19937 g(53);
    const std::string shared = randomSeq(g, 20000), flank = randomSeq(g, left), chromosome = randomSeq(g, 60000);
    std::string mine = shared;
    for (size_t p = 4000; p < 20000; p += 4000) mine[p] = other(shared[p]);
    const std::string truth = flank + (deep > 0 ? mine : shared);
    std::string contig = flank + mine;
    for (size_t i = left - 20; i < left; ++i) contig[i] = 'N';
    Fastq fq;
    fq.fragments(g, chromosome, 40);
    fq.fragments(g, truth, own);
    if (deep > 0) fq.fragments(g, randomSeq(g, 6000) + shared, deep);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    std::vector<std::string> contigs = {chromosome, contig};
    locus::run(contigs, reads, 2, 1);
    std::string fixed = flank + shared;
    for (size_t i = left - 20; i < left; ++i) fixed[i] = 'N';
    if (deep > 0) check(contigs[1] == contig, "a hidden copy behind a gap keeps its bases");
    else check(contigs[1] == fixed, "a gap does not hide the evidence for a wrong base");
}

void testCrossingCount() {   // overlapping mates: a fragment that crosses counts once
    std::mt19937 g(41);
    const std::string own = randomSeq(g, 20000), foreign = own.substr(0, 10000) + randomSeq(g, 6000);
    Fastq fq;
    const size_t holds = fq.fragments(g, own, 100, 110, 10000);
    fq.fragments(g, foreign, 30);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    std::vector<std::string> contigs = {own};
    const locus::Stats st = locus::run(contigs, reads, 2, 1);
    std::printf("crossing: %.0f counted, %zu hold the place with 20 bases on both sides\n", st.leastCrossed, holds);
    check(st.leastCrossed >= double(holds) && st.leastCrossed <= 1.4 * double(holds), "fragments across a border are counted once");
}

// Bases beside an insertion or deletion of the contig are not overwritten by reads laid without gaps.
void testIndels(double depth) {
    std::mt19937 g(int(depth) + 1);
    std::string truth, written;
    for (int i = 0; i < 40; ++i) {
        const std::string piece = randomSeq(g, 1500);
        truth += piece;
        written += i % 2 ? piece + randomSeq(g, 1 + g() % 5) : piece.substr(0, piece.size() - 1 - g() % 5);
    }
    Fastq fq;
    fq.fragments(g, truth, depth);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    std::vector<std::string> contigs = {written};
    locus::run(contigs, reads, 2, 1);
    check(contigs[0] == written, "indels of the contig: no base changed at " + std::to_string(depth) + "x");
}

// Reads set aside by the thinning of deep reads vote like the others.
void testThinned() {
    std::mt19937 g(23);
    const std::string truth = randomSeq(g, 12000);
    Fastq fq;
    fq.fragments(g, truth, 30);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1; lib.r2 = fq.r2;
    check(reads.load({lib}, 2, err), "load " + err);
    std::vector<std::string> contigs = {truth};
    const size_t all = locus::run(contigs, reads, 2, 2).pairsPlaced;
    reads.rememberInput();
    for (size_t r = 0; r < reads.size(); ++r) if (r % 4 < 2) reads.maskRange(r, 0, reads.length(r));
    reads.sortReplaced();
    check(locus::run(contigs, reads, 2, 2).pairsPlaced == all, "thinned reads vote");
    check(reads.rememberedBytes() == 0 || reads.rememberedBytes() < reads.size() * 100, "remembered input stays small");
    reads.forgetInput();
    check(reads.rememberedBytes() == 0, "remembered input is released");
}

void testNoPairs() {
    std::mt19937 g(9);
    const std::string truth = randomSeq(g, 5000);
    Fastq fq;
    fq.fragments(g, truth, 60);
    fq.a.close(); fq.b.close();
    SequenceStore reads;
    std::string err;
    Library lib;
    lib.r1 = fq.r1;
    check(reads.load({lib}, 1, err), "load " + err);
    std::string wrong = truth;
    wrong[2500] = other(truth[2500]);
    std::vector<std::string> contigs = {wrong};
    const locus::Stats s = locus::run(contigs, reads, 1, 1);
    check(contigs[0] == wrong && std::string(s.idle) == "no-pairs", "single-end library: nothing changed");
}

}  // namespace

void testCounters() {   // what goes beyond one byte and beyond two is not lost
    ts::Counters far(3000);
    for (int i = 0; i < 300; ++i) far.add(2999);
    for (int i = 0; i < 255; ++i) far.add(2998);
    for (int i = 0; i < 256; ++i) far.add(1023);
    check(far[2999] == 300 && far[2998] == 255 && far[2997] == 0 && far[1023] == 256 && far[1024] == 0 && far[0] == 0, "counters go beyond 255");
    ts::Counters n(4);
    std::vector<std::thread> pool;
    for (int t = 0; t < 4; ++t) pool.emplace_back([&] {
        for (int i = 0; i < 50000; ++i) { n.add(1); if (i < 16384) n.add(2); if (i == 7) n.add(3); }
    });
    for (std::thread& t : pool) t.join();
    check(n[0] == 0 && n[1] == 200000 && n[2] == 65536 && n[3] == 4, "counters go beyond 65,535");
}

int main() {
    testCounters();
    testenv::clearTesseractEnv();
    testPieces();
    testDecision();
    testCalibration();
    testEngine(0.3, false);
    testEngine(1, false);
    testEngine(30, true);
    testEngine(100, true);
    for (double rare : {0.3, 1.0, 10.0}) for (double deep : {10.0, 100.0, 400.0}) testRareCopy(rare, deep);
    testTwinCopies(0.3, false);
    testTwinCopies(1, false);
    testTwinCopies(30, true);
    testTwinCopies(100, true);
    testTwinCopies(400, true);
    for (double own : {0.3, 1.0, 3.0, 10.0}) for (double deep : {30.0, 100.0, 400.0}) for (size_t flank : {60, 200, 1500}) testHiddenCopy(own, deep, flank);
    for (double depth : {10.0, 40.0, 100.0}) testIndels(depth);
    for (int kind : {0, 1, 2}) testBorders(kind);
    for (double own : {1.0, 3.0}) for (double deep : {30.0, 100.0, 400.0}) for (size_t left : {200u, 600u, 6000u}) testGap(left, own, deep);
    testGap(6000, 40, 0);
    testCrossingCount();
    testThinned();
    testNoPairs();
    std::printf("polish locus: %zu checks passed\n", checks);
}
