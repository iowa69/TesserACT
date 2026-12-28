// v1.8 WP-E part A: the evaluation module, src/evaluate.{h,cpp} (TESSERACT_EVALUATE,
// TESSERACT_EVAL_MAPPER, TESSERACT_EVAL_DEPTH), and the SAM stream of src/mappolish.{h,cpp}.
//
// The fixture is a hand-built graph with real k-1 overlaps (validate()d) over two collapsed
// two-copy repeats X1 and X2, and read pairs cut from the true molecules and placed on the
// contigs by a small exact aligner written here, so that no mapper is needed:
//
//   molecules   A1 X1 C1 | B1 X1 D1 | A2 X2 C2 | B2 X2 D2 | E
//   contigs     clean_fwd = A1 X1 C1        a true crossing of X1
//               clean_rev = rc(B1 X1 D1)    the other true crossing, walked backwards
//               chimera   = A2 X2 D2        the planted misjoin: in with A2, out with D2
//               nopath    = E               a record without a walk in the graph
//
//   1. Layer G: the inventory (coordinates, degrees, core flag, depth flow), both orientations.
//   2. Layer R from a SAM: the clean crossings are VERIFIED, the planted chimera is REFUTED and
//      named (contig, coordinates, segments); read-supported N50; the planted disputed site;
//      SUSPECT. Without the chimera: PASS. Without a graph: the chimera is found as a breakpoint.
//   3. No mapper, a mapper that does not exist, a mapper that fails or dies: no verdict, one
//      WARN line, never a pass, never a crash.
//   4. The mapper as a child process (a stand-in script): reads are fed as interleaved pairs,
//      sampled across the whole file and never from its head.
//   5. TESSERACT_EVALUATE off: nothing. TESSERACT_EVAL_DEPTH: registered, validated, obeyed.
//   6. Layer J: accepted join rows of the in-memory ledger label the junctions they made.
//   7. Layer K: the k-mer self-check of the run turns a PASS into REVIEW when it is poor.
//   8. `tesseract-asm evaluate` (cliMain) on the files as written, GFA read back.
//   9. The GC-against-depth curve on windows of the contigs.
//  10. The SAM helpers of mappolish.h.
//  11. Layer L, the linkage-break scan: a planted chimera across two copy-distinguishing sites is
//      REFUTED (odd parity), a clean pair of copies and a thin one are not.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <random>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <vector>
#include <zlib.h>

#include "envflags.h"
#include "evaluate.h"
#include "gfa.h"
#include "graph.h"
#include "ledger.h"
#include "mappolish.h"
#include "report.h"
#include "seqio.h"
#include "test_env.h"

using namespace ts;
namespace fs = std::filesystem;

namespace {

int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}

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

bool has(const std::string& hay, const std::string& needle) { return hay.find(needle) != std::string::npos; }

std::vector<std::string> linesOf(const std::string& text) {
    std::vector<std::string> out;
    std::istringstream in(text);
    std::string l;
    while (std::getline(in, l)) out.push_back(l);
    return out;
}

std::vector<std::string> fields(const std::string& l) {
    std::vector<std::string> f;
    size_t a = 0;
    for (;;) {
        const size_t b = l.find('\t', a);
        f.push_back(l.substr(a, b == std::string::npos ? std::string::npos : b - a));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    return f;
}

// File descriptor 1 or 2 into a file, until release().
struct Capture {
    int fd, saved;
    fs::path file;
    Capture(int fd_, const fs::path& f) : fd(fd_), file(f) {
        std::fflush(fd == 1 ? stdout : stderr);
        saved = ::dup(fd);
        const int t = ::open(f.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        ::dup2(t, fd);
        ::close(t);
    }
    std::string release() {
        std::fflush(fd == 1 ? stdout : stderr);
        ::dup2(saved, fd);
        ::close(saved);
        return slurp(file);
    }
};

std::string rc(const std::string& s) {
    std::string o(s.rbegin(), s.rend());
    for (char& c : o) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    return o;
}

std::mt19937 rng(20260118);
std::string randomSeq(size_t n, double gc = 0.5) {
    std::string s(n, 'A');
    for (char& c : s) {
        const double u = (rng() >> 8) / 16777216.0;
        const bool strong = u < gc;
        c = (rng() & 1) ? (strong ? 'G' : 'A') : (strong ? 'C' : 'T');
    }
    return s;
}
char otherBase(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

// ---- the fixture --------------------------------------------------------------------------------

constexpr int K = 31;
constexpr size_t OV = K - 1;
constexpr size_t kRead = 100;
constexpr size_t kCore = 200;
constexpr size_t kSnp = 300;   // the planted disputed site, in clean_fwd

struct Repeat {
    std::string a, b, x, c, d;   // a x c and b x d are the true molecules
    Repeat(size_t aLen, size_t bLen, size_t cLen, size_t dLen)
        : a(randomSeq(aLen)), b(randomSeq(bLen)), x(randomSeq(kCore)), c(randomSeq(cLen)), d(randomSeq(dLen)) {
        // The two entries differ in the base before the repeat, the two exits in the base after it.
        if (a.back() == b.back()) b.back() = otherBase(b.back());
        if (c.front() == d.front()) d.front() = otherBase(d.front());
    }
};

struct Fixture {
    Repeat r1{700, 700, 700, 700};
    Repeat r2{2000, 700, 700, 2000};
    std::string e = randomSeq(700);
    std::string a1Contig;   // A1 as the contig carries it: one base differs from the molecule

    UnitigGraph g;
    std::vector<GfaPath> paths;
    std::vector<std::string> names, seqs;
    std::vector<std::string> molecules;

    Fixture() {
        a1Contig = r1.a;
        a1Contig[kSnp] = otherBase(a1Contig[kSnp]);
        g.setK(K);
        // 0 uA1  1 uB1  2 uX1  3 uC1  4 uD1 | 5 uA2  6 uB2  7 uX2  8 uC2  9 uD2 | 10 uE
        addRepeat(a1Contig, r1);
        addRepeat(r2.a, r2);
        node(e, 50);
        names = {"clean_fwd", "clean_rev", "chimera", "nopath"};
        seqs = {a1Contig + r1.x + r1.c, rc(r1.b + r1.x + r1.d), r2.a + r2.x + r2.d, e};
        paths.push_back(path("clean_fwd", {{0, 0}, {2, 0}, {3, 0}}));
        paths.push_back(path("clean_rev", {{4, 1}, {2, 1}, {1, 1}}));
        paths.push_back(path("chimera", {{5, 0}, {7, 0}, {9, 0}}));
        molecules = {r1.a + r1.x + r1.c, r1.b + r1.x + r1.d, r2.a + r2.x + r2.c, r2.b + r2.x + r2.d, e};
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
    void addRepeat(const std::string& a, const Repeat& r) {
        const uint32_t ua = node(a + r.x.substr(0, OV), 50), ub = node(r.b + r.x.substr(0, OV), 50);
        const uint32_t ux = node(r.x, 100);
        const uint32_t uc = node(r.x.substr(kCore - OV) + r.c, 50), ud = node(r.x.substr(kCore - OV) + r.d, 50);
        link(ua, 1, ux, 0);
        link(ub, 1, ux, 0);
        link(ux, 1, uc, 0);
        link(ux, 1, ud, 0);
    }
    static GfaPath path(const std::string& name, const std::vector<std::pair<uint32_t, int>>& steps) {
        GfaPath p;
        p.name = name;
        for (const auto& s : steps) p.oriented.push_back((static_cast<uint64_t>(s.first) << 1) | static_cast<uint64_t>(s.second));
        p.gaps.assign(steps.size(), 0);
        return p;
    }
};

// ---- read pairs and their placement ---------------------------------------------------------------

struct Pair { std::string r1, r2; };   // both as they lie on the molecule's forward strand

std::vector<Pair> cutPairs(const std::vector<std::string>& molecules, const std::vector<size_t>& which, size_t step = 1) {
    static const size_t kFrag[3] = {280, 300, 320};
    std::vector<Pair> out;
    for (size_t m : which) {
        const std::string& mol = molecules[m];
        for (size_t s = 0, n = 0; ; s += step, ++n) {
            const size_t f = kFrag[n % 3];
            if (s + f > mol.size()) break;
            out.push_back({mol.substr(s, kRead), mol.substr(s + f - kRead, kRead)});
        }
    }
    return out;
}

struct Placement {
    bool mapped = false, reverse = false;
    size_t contig = 0, pos = 0, qStart = 0, qEnd = 0;   // read[qStart, qEnd) on contig[pos, ...)
    std::string seq;                                    // the read on the contig's strand
};

// The longest stretch of the read that lies on a contig, a lone mismatch allowed when eight
// matching bases follow it; the rest of the read is soft-clipped. Enough of a mapper for reads
// cut from random sequence.
class ToyMapper {
public:
    explicit ToyMapper(const std::vector<std::string>& contigs) : contigs_(contigs) {
        for (size_t c = 0; c < contigs.size(); ++c) {
            for (size_t p = 0; p + kSeed <= contigs[c].size(); ++p) index_[contigs[c].substr(p, kSeed)].push_back({c, p});
        }
    }
    Placement place(const std::string& read) const {
        Placement best = oneStrand(read);
        Placement other = oneStrand(rc(read));
        other.reverse = true;
        if (other.mapped && (!best.mapped || other.qEnd - other.qStart > best.qEnd - best.qStart)) return other;
        return best;
    }

private:
    static constexpr size_t kSeed = 16;
    Placement oneStrand(const std::string& read) const {
        Placement best;
        best.seq = read;
        for (size_t i = 0; i + kSeed <= read.size(); ++i) {
            if (best.mapped && i >= best.qStart && i < best.qEnd) continue;   // inside the stretch already found
            const auto hit = index_.find(read.substr(i, kSeed));
            if (hit == index_.end()) continue;
            for (const auto& cp : hit->second) {
                const std::string& ref = contigs_[cp.first];
                long q0 = static_cast<long>(i), r0 = static_cast<long>(cp.second);
                while (q0 > 0 && r0 > 0) {
                    if (read[q0 - 1] == ref[r0 - 1]) { --q0; --r0; continue; }
                    if (q0 >= 9 && r0 >= 9 && read.compare(q0 - 9, 8, ref, r0 - 9, 8) == 0) { --q0; --r0; continue; }
                    break;
                }
                size_t q1 = i + kSeed, r1 = cp.second + kSeed;
                while (q1 < read.size() && r1 < ref.size()) {
                    if (read[q1] == ref[r1]) { ++q1; ++r1; continue; }
                    if (q1 + 9 <= read.size() && r1 + 9 <= ref.size() && read.compare(q1 + 1, 8, ref, r1 + 1, 8) == 0) { ++q1; ++r1; continue; }
                    break;
                }
                if (!best.mapped || q1 - static_cast<size_t>(q0) > best.qEnd - best.qStart) {
                    best.mapped = true;
                    best.contig = cp.first;
                    best.pos = static_cast<size_t>(r0);
                    best.qStart = static_cast<size_t>(q0);
                    best.qEnd = q1;
                }
            }
        }
        return best;
    }
    struct Hit { size_t first, second; };
    const std::vector<std::string>& contigs_;
    std::unordered_map<std::string, std::vector<Hit>> index_;
};

std::string samRecord(const std::string& qname, int flag, const std::vector<std::string>& names, const Placement& p,
                      const Placement& mate, long tlen) {
    std::string cigar = "*";
    if (p.mapped) {
        cigar.clear();
        if (p.qStart > 0) cigar += std::to_string(p.qStart) + "S";
        cigar += std::to_string(p.qEnd - p.qStart) + "M";
        if (p.qEnd < p.seq.size()) cigar += std::to_string(p.seq.size() - p.qEnd) + "S";
    }
    const std::string rnext = !mate.mapped ? "*" : (p.mapped && mate.contig == p.contig ? "=" : names[mate.contig]);
    return qname + "\t" + std::to_string(flag) + "\t" + (p.mapped ? names[p.contig] : "*") + "\t" +
           std::to_string(p.mapped ? p.pos + 1 : 0) + "\t" + (p.mapped ? "60" : "0") + "\t" + cigar + "\t" + rnext + "\t" +
           std::to_string(mate.mapped ? mate.pos + 1 : 0) + "\t" + std::to_string(tlen) + "\t" + p.seq + "\t" +
           std::string(p.seq.size(), 'I') + "\n";
}

// The pairs as a mapper would report them: mates on consecutive lines, one name.
std::string samOf(const std::vector<Pair>& pairs, const std::vector<std::string>& names, const std::vector<std::string>& contigs) {
    const ToyMapper mapper(contigs);
    std::string sam = "@HD\tVN:1.6\tSO:unsorted\n";
    for (size_t c = 0; c < contigs.size(); ++c) sam += "@SQ\tSN:" + names[c] + "\tLN:" + std::to_string(contigs[c].size()) + "\n";
    size_t id = 0;
    for (const Pair& pr : pairs) {
        // The first mate reads the molecule forwards, the second backwards.
        Placement p1 = mapper.place(pr.r1), p2 = mapper.place(pr.r2);
        p2.reverse = !p2.reverse;
        int f1 = 0x1 | 0x40, f2 = 0x1 | 0x80;
        if (!p1.mapped) { f1 |= 0x4; f2 |= 0x8; }
        if (!p2.mapped) { f2 |= 0x4; f1 |= 0x8; }
        if (p1.mapped && p1.reverse) { f1 |= 0x10; f2 |= 0x20; }
        if (p2.mapped && p2.reverse) { f2 |= 0x10; f1 |= 0x20; }
        long t1 = 0, t2 = 0;
        if (p1.mapped && p2.mapped && p1.contig == p2.contig && p1.reverse != p2.reverse) {
            const Placement& fwd = p1.reverse ? p2 : p1;
            const Placement& rev = p1.reverse ? p1 : p2;
            const long span = static_cast<long>(rev.pos + (rev.qEnd - rev.qStart)) - static_cast<long>(fwd.pos);
            if (fwd.pos <= rev.pos && span > 0 && span <= 1000) {
                f1 |= 0x2;
                f2 |= 0x2;
                t1 = p1.reverse ? -span : span;
                t2 = -t1;
            }
        }
        const std::string q = "f" + std::to_string(++id);
        sam += samRecord(q, f1, names, p1, p2, t1);
        sam += samRecord(q, f2, names, p2, p1, t2);
    }
    return sam;
}

void writeFastq(const fs::path& r1, const fs::path& r2gz, const std::vector<Pair>& pairs) {
    std::ofstream a(r1, std::ios::binary);
    gzFile b = gzopen(r2gz.c_str(), "wb");
    for (size_t i = 0; i < pairs.size(); ++i) {
        a << "@p" << i << "/1\n" << pairs[i].r1 << "\n+\n" << std::string(kRead, 'I') << "\n";
        const std::string rec = "@p" + std::to_string(i) + "/2\n" + rc(pairs[i].r2) + "\n+\n" + std::string(kRead, 'I') + "\n";
        gzwrite(b, rec.data(), static_cast<unsigned>(rec.size()));
    }
    gzclose(b);
}

evaluate::Input inputOf(const Fixture& fx, const fs::path& out) {
    evaluate::Input in;
    in.outDir = out.string();
    in.names = &fx.names;
    in.seqs = &fx.seqs;
    in.paths = &fx.paths;
    in.graph = &fx.g;
    in.k = K;
    in.threads = 1;
    return in;
}

const evaluate::Junction* row(const evaluate::Detail& d, size_t contig, const std::string& kind, int nth = 0) {
    for (const evaluate::Junction& j : d.junctions) {
        if (j.contig == contig && j.kind == kind && nth-- == 0) return &j;
    }
    return nullptr;
}

std::string value(const evaluate::Detail& d, const std::string& key) {
    for (const auto& kv : d.summary) if (kv.first == key) return kv.second;
    return "<absent>";
}

// ---- 1. layer G ------------------------------------------------------------------------------------

void inventory(const Fixture& fx, const fs::path& dir) {
    check(fx.g.validate().empty(), "fixture: the hand-built graph satisfies the bidirected invariant: " + fx.g.validate());
    const evaluate::Input in = inputOf(fx, dir);
    std::vector<char> withPath;
    const std::vector<evaluate::Junction> rows = evaluate::junctionInventory(in, &withPath);
    check(withPath == std::vector<char>({1, 1, 1, 0}), "G: three records have a walk, the fourth has none");
    check(rows.size() == 9, "G: two links and one core per walked record (" + std::to_string(rows.size()) + " rows)");
    if (rows.size() != 9) return;

    // clean_fwd = uA1+ uX1+ uC1+: A1 is 700 bases, the core 200.
    const evaluate::Junction &l1 = rows[0], &core = rows[1], &l2 = rows[2];
    check(l1.kind == "link" && l1.start == 700 && l1.end == 730 && !l1.core && l1.index == 1, "G: first link is the k-1 overlap [700, 730)");
    check(core.kind == "core" && core.start == 700 && core.end == 900 && core.core && core.index == 2, "G: the core is the unitig's extent [700, 900)");
    check(l2.kind == "link" && l2.start == 870 && l2.end == 900 && l2.index == 3, "G: second link is the overlap [870, 900)");
    check(core.inDeg == 2 && core.outDeg == 2 && core.coreLen == 200, "G: the core has two entries and two exits");
    check(l1.outDeg == 1 && l1.inDeg == 2 && l2.outDeg == 2 && l2.inDeg == 1, "G: link degrees are the exits of the first unitig and the entries of the second");
    check(core.segments == "0+,2+,3+" && core.segmentIds == std::vector<std::string>({"0", "2", "3"}), "G: segments name the walk through the core: " + core.segments);
    check(l1.segments == "0+,2+" && l2.segments == "2+,3+", "G: segments of the links");
    check(core.depthPrev == 50 && core.depthCore == 100 && core.depthNext == 50, "G: unitig depths are carried");
    check(core.flow == "shared" && std::fabs(core.flowIn - 1.0) < 1e-9 && std::fabs(core.flowOut - 1.0) < 1e-9,
          "G: two entries of half the core's depth each: the core is shared (" + core.flow + ")");
    check(core.cut == 800, "G: a core is cut at its middle");
    check(fx.seqs[0][core.start - 1] != rc(fx.seqs[1])[core.start - 1],
          "fixture: the base before the core tells the two entries apart");

    // clean_rev = uD1- uX1- uB1-: the same core entered through its other end.
    const evaluate::Junction& rcore = rows[4];
    check(rcore.contig == 1 && rcore.kind == "core" && rcore.start == 700 && rcore.end == 900 && rcore.segments == "4-,2-,1-",
          "G: a walk against the unitigs' strand gives the same window: " + rcore.segments);
    check(rcore.inDeg == 2 && rcore.outDeg == 2 && rcore.flow == "shared", "G: degrees and flow read from the entered end");
    check(rows[6].contig == 2 && rows[7].kind == "core" && rows[7].start == 2000 && rows[7].end == 2200 && rows[7].segments == "5+,7+,9+",
          "G: the chimera's core is [2000, 2200)");

    // A walk that does not spell its record is no walk; a record trimmed at an end keeps it.
    Fixture bad = fx;
    bad.seqs[2][100] = otherBase(bad.seqs[2][100]);
    std::vector<char> wp;
    const auto fewer = evaluate::junctionInventory(inputOf(bad, dir), &wp);
    check(fewer.size() == 6 && wp == std::vector<char>({1, 1, 0, 0}), "G: a walk that does not spell its record is dropped");
    Fixture trimmed = fx;
    trimmed.seqs[0] = trimmed.seqs[0].substr(5);
    const auto shifted = evaluate::junctionInventory(inputOf(trimmed, dir), &wp);
    check(shifted.size() == 9 && shifted[1].start == 695 && shifted[1].end == 895, "G: a record trimmed at its start keeps its walk, shifted");

    // No graph: no rows, no failure.
    evaluate::Input none = in;
    none.graph = nullptr;
    none.paths = nullptr;
    check(evaluate::junctionInventory(none, &wp).empty() && wp == std::vector<char>({0, 0, 0, 0}), "G: without a graph there is no inventory");
}

// ---- 2. layer R from a SAM ----------------------------------------------------------------------------

void readAudit(const Fixture& fx, const fs::path& dir, const fs::path& sam) {
    const fs::path out = dir / "sam";
    fs::create_directories(out);
    evaluate::Input in = inputOf(fx, out);
    evaluate::Options opt;
    opt.samPath = sam.string();
    opt.verbose = false;
    evaluate::Detail d;
    const std::vector<std::string> before = fx.seqs;
    const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);

    check(r.ran && r.readAudit && r.readAuditNote.empty(), "R: the read audit ran: " + r.readAuditNote);
    check(r.junctions == 9 && r.links == 6 && r.cores == 3 && r.sharedCores == 3 && r.recordsWithPath == 3, "R: nine junctions, three shared cores");

    const evaluate::Junction *clean = row(d, 0, "core"), *cleanRev = row(d, 1, "core"), *chim = row(d, 2, "core");
    check(clean && cleanRev && chim, "R: the three core rows exist");
    if (!clean || !cleanRev || !chim) return;
    auto show = [](const evaluate::Junction& j) {
        return j.verdict + " " + j.note + " S=" + std::to_string(j.span) + " PP=" + std::to_string(j.pairSpan) + " PA=" + std::to_string(j.pa) +
               " AP=" + std::to_string(j.ap) + " clips=" + std::to_string(j.clipLeft) + "/" + std::to_string(j.clipRight) +
               " ctrlS=" + std::to_string(j.controlSpan) + " ctrlP=" + std::to_string(j.controlPair);
    };
    check(clean->verdict == "VERIFIED" && clean->pairSpan >= 20 && clean->pa == 0 && clean->ap == 0, "R: the clean join is VERIFIED by pair span: " + show(*clean));
    check(clean->span == 0 && clean->note == "pair_span", "R: no single read crosses a 200-base core with 100-base reads");
    check(clean->controlPair > 10 && clean->pairSpan >= 0.5 * clean->controlPair && clean->pairSpan <= 2.0 * clean->controlPair,
          "R: the expected pair span is of the size of the observed one: " + show(*clean));
    check(cleanRev->verdict == "VERIFIED" && cleanRev->pairSpan >= 20 && cleanRev->pa == 0 && cleanRev->ap == 0,
          "R: the clean join walked backwards is VERIFIED: " + show(*cleanRev));
    check(chim->verdict == "REFUTED", "R: the planted chimera is REFUTED: " + show(*chim));
    check(chim->pairSpan == 0 && chim->span == 0 && chim->pa >= 20 && chim->ap >= 20 && has(chim->note, "veto"),
          "R: no fragment crosses it, many enter with it and leave another way, and the reverse: " + show(*chim));
    check(chim->clipLeft >= 20 && chim->clipRight >= 20 && chim->clipFraction == 1.0, "R: clips on both edges of the chimera's core");
    for (size_t c = 0; c < 3; ++c) {
        for (int n = 0; n < 2; ++n) {
            const evaluate::Junction* l = row(d, c, "link", n);
            check(l && l->verdict == "VERIFIED" && l->span >= 20, "R: link " + std::to_string(n) + " of " + fx.names[c] + " is VERIFIED" + (l ? ": " + show(*l) : ""));
        }
    }
    check(r.verified == 8 && r.refuted == 1 && r.unverified == 0, "R: eight verified, one refuted");
    check(r.breakpoints == 0, "R: clips at a junction the graph explains are not reported a second time");
    check(r.verdict == "SUSPECT", "R: one REFUTED junction makes the integrity verdict SUSPECT: " + r.verdict);

    // The finding names contig, coordinates and segments; the core is marked for the figure.
    bool named = false;
    for (const std::string& f : r.findings) named = named || (has(f, "REFUTED core chimera:2001-2200") && has(f, "segments 5+,7+,9+"));
    check(named, "R: the finding names the contig, the coordinates and the GFA segments");
    check(std::find(r.highlightSegments.begin(), r.highlightSegments.end(), "7") != r.highlightSegments.end(), "R: the chimera's core is in highlightSegments");

    // N50: the chimera (4200) is the N50 contig; cut at its core it leaves two halves of 2100.
    check(r.n50 == 4200 && r.readSupportedN50 == 2100 && r.readSupportedN50Strict == 2100, "R: read-supported N50 cuts the refuted junction (" +
          std::to_string(r.n50) + " -> " + std::to_string(r.readSupportedN50) + ")");

    // The planted disputed site and nothing else.
    check(d.disputed.size() == 1 && r.disputedSites == 1 && r.disputedSnp == 1 && r.disputedClear == 1, "R: one read-disputed site (" + std::to_string(d.disputed.size()) + ")");
    if (d.disputed.size() == 1) {
        const evaluate::DisputedSite& s = d.disputed[0];
        check(s.contig == 0 && s.pos == kSnp && s.type == "SNP" && s.ref == fx.seqs[0][kSnp] && s.alt == std::string(1, fx.molecules[0][kSnp]) &&
                  s.depth >= 10 && s.altCount == s.depth && s.clear && !s.nearEnd,
              "R: it is the planted base, with the reads' base as the alternative");
    }
    check(r.mappedPct > 60 && r.mappedPct < 100 && r.properPairPct > 50, "R: mapped and proper-pair percentages are reported (" +
          std::to_string(r.mappedPct) + ", " + std::to_string(r.properPairPct) + ")");
    check(fx.seqs == before, "R: report-only, the contigs are not changed");

    // Files.
    check(r.filesWritten == std::vector<std::string>({"evaluation.tsv", "evaluation.contigs.tsv", "evaluation.junctions.tsv", "evaluation.disputed.tsv"}),
          "files: the four evaluation files are written");
    const std::vector<std::string> jl = linesOf(slurp(out / "evaluation.junctions.tsv"));
    check(jl.size() == 10 && fields(jl[0]).size() == 37, "files: evaluation.junctions.tsv has a header and nine rows of 37 columns");
    bool sameWidth = true, refutedRow = false;
    for (const std::string& l : jl) {
        const std::vector<std::string> f = fields(l);
        sameWidth = sameWidth && f.size() == 37;
        refutedRow = refutedRow || (f.size() == 37 && f[0] == "chimera" && f[2] == "core" && f[3] == "2000" && f[4] == "2200" && f[35] == "REFUTED");
    }
    check(sameWidth && refutedRow, "files: every row has the header's columns, and the chimera's row says REFUTED");
    const std::vector<std::string> dl = linesOf(slurp(out / "evaluation.disputed.tsv"));
    check(dl.size() == 2 && has(dl[1], "clean_fwd\t" + std::to_string(kSnp + 1) + "\tSNP\t1\t"), "files: the disputed site, 1-based");
    const std::vector<std::string> cl = linesOf(slurp(out / "evaluation.contigs.tsv"));
    check(cl.size() == 5 && fields(cl[0]).size() == 24 && fields(cl[3]).size() == 24 && fields(cl[3]).back() == "SUSPECT" && fields(cl[1]).back() == "PASS",
          "files: one row per record; the chimera is SUSPECT, the clean contig PASS");
    const std::string summary = slurp(out / "evaluation.tsv");
    check(has(summary, "verdict\tSUSPECT\n") && has(summary, "refuted\t1\n") && has(summary, "read_supported_n50\t2100\n") && has(summary, "disputed_sites\t1\n"),
          "files: evaluation.tsv carries the run-level numbers");

    // Reports.
    check(r.json.rfind("{\"enabled\": true, \"implemented\": true, \"verdict\": \"SUSPECT\"", 0) == 0 && r.json.back() == '}',
          "json: enabled, implemented and the verdict lead the object");
    check(has(r.json, "\"refuted\": 1") && has(r.json, "\"read_supported_n50\": 2100") && has(r.json, "\"layers\": [\"G\", \"R\"]") &&
              has(r.json, "\"highlight_segments\": ["), "json: counts, layers and highlighted segments");
    check(has(r.html, "Integrity verdict: SUSPECT") && has(r.html, "REFUTED core chimera:2001-2200"), "html: the verdict and the finding");
    // Part B: structured findings, verdict badge, the junction table with its filters.
    check(has(r.json, "\"top_findings\": [{\"verdict\": \"REFUTED\", \"kind\": \"core\", \"contig\": \"chimera\", \"start\": 2001, \"end\": 2200") &&
              has(r.json, "\"segment_ids\": [") && has(r.json, "\"points\": ["),
          "json: top_findings carry contig, coordinates and segment ids; gc_depth has points");
    check(has(r.html, "class=\"ev-badge SUSPECT\"") && has(r.html, "id=\"ev-table\"") && has(r.html, "id=\"ev-filters\"") &&
              has(r.html, "data-v=\"REFUTED\"") && has(r.html, "class=\"ev-v-REFUTED\"") && has(r.html, "data-f=\"UNVERIFIED\""),
          "html: verdict badge, filterable junction table");
    check(r.html.find("data-v=\"REFUTED\"") < r.html.find("data-v=\"VERIFIED\""), "html: problems are listed before verified rows");
    check(!has(r.html, "http://") && !has(r.html, "https://") && !has(r.html, "src=\""), "html: self-contained, no external reference");

    // The same alignments with rubbish among them: counted, skipped, same result.
    const fs::path dirty = dir / "dirty.sam";
    {
        std::string s = slurp(sam);
        const std::string seq(kRead, 'A'), qual(kRead, 'I');
        s += "short\t0\tclean_fwd\t10\n";                                                    // not eleven fields
        s += "q1\t0\tnosuch\t10\t60\t100M\t*\t0\t0\t" + seq + "\t" + qual + "\n";            // unknown reference
        s += "q2\t0\tclean_fwd\t10\t60\t50M\t*\t0\t0\t" + seq + "\t" + qual + "\n";          // CIGAR shorter than the read
        s += "q3\t0\tclean_fwd\t1590\t60\t100M\t*\t0\t0\t" + seq + "\t" + qual + "\n";       // runs off the contig
        s += "q4\t0\tclean_fwd\t10\t60\t100Q\t*\t0\t0\t" + seq + "\t" + qual + "\n";         // no such operator
        s += "q5\t256\tchimera\t1950\t0\t100M\t*\t0\t0\t" + seq + "\t" + qual + "\n";        // a secondary alignment
        spit(dirty, s);
    }
    evaluate::Options o2 = opt;
    o2.samPath = dirty.string();
    o2.writeFiles = false;
    evaluate::Detail d2;
    const evaluate::Result r2 = evaluate::evaluateAssembly(in, o2, &d2);
    check(r2.verdict == "SUSPECT" && r2.refuted == 1 && r2.verified == 8 && r2.disputedSites == 1, "sam: malformed records change nothing");
    check(value(d2, "sam_malformed") == "4" && value(d2, "sam_unknown_reference") == "1", "sam: they are counted (" + value(d2, "sam_malformed") + ", " +
          value(d2, "sam_unknown_reference") + ")");
    check(r2.filesWritten.empty(), "writeFiles = false writes nothing");

    // Masked letters (N): the walks are still found, a base that tells the copies apart (900) included, and every verdict stays.
    std::vector<std::string> masked = fx.seqs;
    masked[0][400] = masked[0][900] = masked[1][400] = masked[2][1200] = 'N';
    evaluate::Input min = in;
    min.seqs = &masked;
    evaluate::Options om = opt;
    om.writeFiles = false;
    evaluate::Detail dm;
    const evaluate::Result rm = evaluate::evaluateAssembly(min, om, &dm);
    check(rm.recordsWithPath == 3 && rm.junctions == 9 && rm.verified == 8 && rm.refuted == 1 && rm.verdict == "SUSPECT" && rm.readSupportedN50 == r.readSupportedN50,
          "masked letters change no verdict: with_path=" + std::to_string(rm.recordsWithPath) + " junctions=" + std::to_string(rm.junctions) + " verified=" +
              std::to_string(rm.verified) + " refuted=" + std::to_string(rm.refuted) + " " + rm.verdict);
    masked[0] = masked[0].substr(5);
    std::vector<char> wm;
    check(evaluate::junctionInventory(min, &wm).size() == 9 && wm[0] == 1, "G: a trimmed record with a masked letter keeps its walk");

    // Without the graph the same misjoin is found from the reads alone, as a breakpoint.
    evaluate::Input bare = in;
    bare.graph = nullptr;
    bare.paths = nullptr;
    evaluate::Options o3 = opt;
    o3.writeFiles = false;
    evaluate::Detail d3;
    const evaluate::Result r3 = evaluate::evaluateAssembly(bare, o3, &d3);
    const evaluate::Junction* cc = row(d3, 2, "clipcore");
    check(r3.junctions == 0 && r3.breakpoints == 1 && cc && cc->verdict == "REFUTED" && cc->start == 2000 && cc->end == 2200,
          "no graph: the stretch between the two clip clusters that nothing crosses is a REFUTED breakpoint");
    check(row(d3, 0, "clip") == nullptr && row(d3, 0, "clipcore") == nullptr && row(d3, 1, "clip") == nullptr,
          "no graph: the clean contigs have no clip cluster");
    check(r3.verdict == "SUSPECT" && r3.readSupportedN50 == 2100, "no graph: SUSPECT, and the N50 is cut at the breakpoint");
}

void cleanOnly(const Fixture& fx, const fs::path& dir) {
    // The same assembly without the chimera, and its reads.
    Fixture c = fx;
    c.names = {"clean_fwd", "clean_rev", "nopath"};
    c.seqs = {fx.seqs[0], fx.seqs[1], fx.seqs[3]};
    c.paths = {fx.paths[0], fx.paths[1]};
    const fs::path sam = dir / "clean.sam";
    spit(sam, samOf(cutPairs(fx.molecules, {0, 1, 4}), c.names, c.seqs));
    evaluate::Input in = inputOf(c, dir);
    evaluate::Options opt;
    opt.samPath = sam.string();
    opt.verbose = false;
    opt.writeFiles = false;
    evaluate::Detail d;
    const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);
    check(r.verdict == "PASS" && r.refuted == 0 && r.verified == 6 && r.breakpoints == 0 && r.verdictReasons.empty(),
          "clean: every junction VERIFIED, verdict PASS (" + r.verdict + (r.verdictReasons.empty() ? "" : ": " + r.verdictReasons[0]) + ")");
    check(r.readSupportedN50 == r.n50 && r.n50 == 1600, "clean: the read-supported N50 is the N50");
    check(r.mappedPct == 100.0, "clean: every read maps");
    check(has(r.json, "\"verdict\": \"PASS\"") && has(r.html, "Integrity verdict: PASS"), "clean: PASS in both reports");

    // Layer K: the run's own k-mer self-check is part of the verdict.
    AssemblyReport rep;
    rep.p2.selfQa = true;
    rep.p2.completeness = 0.999;
    rep.p2.qvRead0 = 45;
    in.report = &rep;
    const evaluate::Result good = evaluate::evaluateAssembly(in, opt, &d);
    check(good.verdict == "PASS" && value(d, "kmer_self_check") == "1" && value(d, "kmer_completeness") == "0.99900" && has(good.json, "\"layers\": [\"G\", \"K\", \"R\"]"),
          "K: a good self-check is carried and leaves PASS");
    rep.p2.completeness = 0.90;
    const evaluate::Result poor = evaluate::evaluateAssembly(in, opt, &d);
    check(poor.verdict == "REVIEW" && poor.verdictReasons.size() == 1 && has(poor.verdictReasons[0], "completeness"), "K: low k-mer completeness makes it REVIEW");
    rep.p2.completeness = 0.999;
    rep.p2.alarm = true;
    const evaluate::Result alarm = evaluate::evaluateAssembly(in, opt, &d);
    check(alarm.verdict == "REVIEW" && has(alarm.verdictReasons[0], "lost-replicon"), "K: the lost-replicon alarm makes it REVIEW");
}

// ---- 3. no mapper, and mappers that fail ----------------------------------------------------------------

void noMapper(const Fixture& fx, const fs::path& dir, const std::vector<Library>& libs) {
    const fs::path out = dir / "nomapper";
    fs::create_directories(out);
    evaluate::Input in = inputOf(fx, out);
    in.libraries = &libs;
    evaluate::Options opt;
    Capture err(2, dir / "nomapper.err");
    evaluate::Detail d;
    const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);
    const std::string log = err.release();
    check(r.ran && !r.readAudit && r.verdict.empty(), "no mapper: the module runs, the read audit does not, and there is no verdict");
    check(has(r.readAuditNote, "read-level audit not run") && has(r.readAuditNote, "no mapper"), "no mapper: the note says why: " + r.readAuditNote);
    check(has(log, "warning: [evaluate] read-level audit not run: no mapper"), "no mapper: one WARN line on stderr:\n    " + log);
    check(r.json.rfind("{\"enabled\": true, \"implemented\": true, \"verdict\": \"\"", 0) == 0 && !has(r.json, "PASS"), "no mapper: an empty verdict, never a pass");
    check(has(r.html, "No integrity verdict") && has(r.html, "not a pass"), "no mapper: the HTML says no verdict is given");
    check(r.junctions == 9 && r.cores == 3 && r.verified == 0 && r.refuted == 0 && r.unverified == 9, "no mapper: the graph layer still reports, nothing is verified");
    const evaluate::Junction* chim = row(d, 2, "core");
    check(chim && chim->verdict == "UNVERIFIED" && chim->note == "no_read_audit", "no mapper: junction rows are UNVERIFIED, no_read_audit");
    check(r.readSupportedN50 == 0 && r.disputedSites == 0, "no mapper: no read-supported figure is invented");
    check(r.filesWritten.size() == 4 && has(slurp(out / "evaluation.tsv"), "read_audit\t0\n") && linesOf(slurp(out / "evaluation.disputed.tsv")).size() == 1,
          "no mapper: the files are written, the disputed list empty");

    struct Case { std::string mapper, expect, what; };
    const fs::path bin = dir / "bin";
    fs::create_directories(bin / "exit3");
    fs::create_directories(bin / "garbage");
    fs::create_directories(bin / "silent");
    spit(bin / "exit3" / "minimap2", "#!/bin/sh\necho 'cannot index the reference' >&2\nexit 3\n", true);   // dies without reading
    spit(bin / "garbage" / "minimap2", "#!/bin/sh\ncat > /dev/null\necho 'this is not SAM'\n", true);
    spit(bin / "silent" / "bwa", "#!/bin/sh\n[ \"$1\" = index ] && exit 0\ncat > /dev/null\n", true);
    const Case cases[] = {
        {"/nonexistent/dir/minimap2", "was not found", "a mapper that does not exist"},
        {"/bin/cat", "neither minimap2 nor bwa", "a program that is not a mapper"},
        {(bin / "exit3" / "minimap2").string(), "exited with status 3", "a mapper that dies at once"},
        {(bin / "garbage" / "minimap2").string(), "no alignment", "a mapper that writes no SAM"},
        {(bin / "silent" / "bwa").string(), "no alignment", "a mapper that writes nothing"},
    };
    opt.verbose = false;
    opt.writeFiles = false;
    for (const Case& c : cases) {
        opt.mapper = c.mapper;
        const evaluate::Result f = evaluate::evaluateAssembly(in, opt, &d);
        check(f.ran && !f.readAudit && f.verdict.empty() && has(f.readAuditNote, c.expect), c.what + ": no verdict, \"" + c.expect + "\": " + f.readAuditNote);
        check(f.refuted == 0 && f.verified == 0 && f.disputedSites == 0 && f.mapper == c.mapper, c.what + ": nothing a failed run counted is reported");
    }
    check(has(evaluate::evaluateAssembly(in, opt, &d).readAuditNote, "no alignment"), "(the run above is repeatable)");
    opt.mapper = (bin / "exit3" / "minimap2").string();
    check(has(evaluate::evaluateAssembly(in, opt, &d).readAuditNote, "cannot index the reference"), "a failing mapper's last message is quoted");
    bool leftover = false;
    for (const auto& e : fs::directory_iterator(out)) leftover = leftover || has(e.path().filename().string(), "evaluation.tmp");
    check(!leftover, "the temporary reference directory is removed, also after a failure");

    // No reads at all.
    std::vector<Library> none;
    in.libraries = &none;
    opt.mapper = (bin / "garbage" / "minimap2").string();
    check(has(evaluate::evaluateAssembly(in, opt, &d).readAuditNote, "no read files"), "a mapper but no reads: said so");
}

// ---- 4. the mapper as a child process ------------------------------------------------------------------

std::vector<std::string> fedSequences(const fs::path& stdinCopy, bool& interleaved) {
    const std::vector<std::string> l = linesOf(slurp(stdinCopy));
    std::vector<std::string> seqs;
    interleaved = l.size() % 8 == 0;
    for (size_t i = 0; i + 3 < l.size(); i += 4) {
        seqs.push_back(l[i + 1]);
        if (l[i].empty() || l[i][0] != '@' || l[i + 2] != "+" || l[i + 3].size() != l[i + 1].size()) interleaved = false;
        if (i % 8 == 4 && l[i] != l[i - 4]) interleaved = false;   // mates carry one name
    }
    return seqs;
}

void childMapper(const Fixture& fx, const fs::path& dir, const fs::path& sam, const std::vector<Pair>& pairs, const std::vector<Library>& libs) {
    const fs::path out = dir / "child", bin = dir / "bin" / "fake";
    fs::create_directories(out);
    fs::create_directories(bin);
    // A stand-in mapper: keeps what it was fed, answers with the prepared alignments.
    const fs::path fed = dir / "fed.fq", args = dir / "fed.args";
    spit(bin / "minimap2", "#!/bin/sh\necho \"$@\" > '" + args.string() + "'\ncat > '" + fed.string() + "'\ncat '" + sam.string() + "'\n", true);

    evaluate::Input in = inputOf(fx, out);
    in.libraries = &libs;
    in.threads = 3;
    evaluate::Options opt;
    opt.mapper = (bin / "minimap2").string();
    opt.targetDepth = 0;   // every read
    opt.verbose = false;
    evaluate::Detail d;
    const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);
    check(r.readAudit && r.verdict == "SUSPECT" && r.refuted == 1 && r.verified == 8, "child: the same verdicts through a mapper process: " + r.readAuditNote);
    check(r.sampledFraction == 1.0, "child, depth 0: every pair is fed");
    bool inter = false;
    std::vector<std::string> seqs = fedSequences(fed, inter);
    check(inter && seqs.size() == 2 * pairs.size(), "child: the reads arrive as interleaved FASTQ, mates adjacent and named alike (" +
          std::to_string(seqs.size()) + " of " + std::to_string(2 * pairs.size()) + ")");
    check(seqs.size() >= 2 && seqs[0] == pairs[0].r1 && seqs[1] == rc(pairs[0].r2), "child: mate 1 then mate 2, as in the files (one plain, one gzipped)");
    const std::string a = slurp(args);
    check(has(a, "-ax sr") && has(a, "-t 3") && has(a, "evaluation.tmp.") && has(a, "contigs.fasta -"), "child: minimap2 is asked for short-read SAM from stdin: " + a);
    bool leftover = false;
    for (const auto& e : fs::directory_iterator(out)) leftover = leftover || has(e.path().filename().string(), "evaluation.tmp");
    check(!leftover, "child: the temporary reference is removed");

    // Sampling: to a quarter of the library's depth is every fourth pair, across the whole file.
    double bases = 0, total = 0;
    for (const Pair& p : pairs) bases += static_cast<double>(p.r1.size() + p.r2.size());
    for (const std::string& s : fx.seqs) total += static_cast<double>(s.size());
    opt.targetDepth = bases / total / 4.0;
    opt.writeFiles = false;
    const evaluate::Result q = evaluate::evaluateAssembly(in, opt, &d);
    seqs = fedSequences(fed, inter);
    check(std::fabs(q.sampledFraction - 0.25) < 1e-6 && inter, "child: a quarter of the depth asks for a quarter of the pairs");
    check(std::llabs(static_cast<long long>(seqs.size() / 2) - static_cast<long long>(pairs.size() / 4)) <= 1, "child: a quarter of the pairs is fed (" +
          std::to_string(seqs.size() / 2) + " of " + std::to_string(pairs.size()) + ")");
    size_t first = 4;   // which of the first four pairs the sample starts at
    for (size_t j = 0; j < 4 && seqs.size() >= 2; ++j) {
        if (first == 4 && seqs[0] == pairs[j].r1 && seqs[1] == rc(pairs[j].r2)) first = j;
    }
    bool everyFourth = first < 4;
    for (size_t i = 0; everyFourth && 2 * i + 1 < seqs.size(); ++i) {
        const size_t src = first + 4 * i;
        everyFourth = src < pairs.size() && seqs[2 * i] == pairs[src].r1 && seqs[2 * i + 1] == rc(pairs[src].r2);
    }
    check(everyFourth, "child: every fourth pair, in file order");
    check(everyFourth && first + 4 * (seqs.size() / 2 - 1) + 4 >= pairs.size(), "child: the sample runs to the end of the file, it is not its head");

    // run(): the environment decides.
    testenv::clearTesseractEnv();
    const fs::path off = dir / "off";
    fs::create_directories(off);
    evaluate::Input offIn = in;
    offIn.outDir = off.string();
    for (const char* v : {static_cast<const char*>(nullptr), "0"}) {
        if (v) setenv("TESSERACT_EVALUATE", v, 1);
        setenv("TESSERACT_EVAL_MAPPER", opt.mapper.c_str(), 1);
        setenv("TESSERACT_EVAL_DEPTH", "0", 1);
        fs::remove(fed);
        const evaluate::Result o = evaluate::run(offIn);
        check(!o.ran && o.json.empty() && o.html.empty() && o.verdict.empty() && o.filesWritten.empty(), "off: an empty result");
        check(fs::is_empty(off) && !fs::exists(fed), "off: nothing is written and no mapper is started");
    }
    testenv::clearTesseractEnv();
    setenv("TESSERACT_EVALUATE", "1", 1);
    setenv("TESSERACT_EVAL_MAPPER", opt.mapper.c_str(), 1);
    Capture quiet(2, dir / "run.err");
    const evaluate::Result byDefault = evaluate::run(offIn);
    setenv("TESSERACT_EVAL_DEPTH", "0", 1);
    const evaluate::Result all = evaluate::run(offIn);
    const size_t fedAll = fedSequences(fed, inter).size();
    setenv("TESSERACT_EVAL_DEPTH", "50", 1);
    const evaluate::Result fifty = evaluate::run(offIn);
    const size_t fedFifty = fedSequences(fed, inter).size();
    const std::string runLog = quiet.release();
    const double fullDepth = bases / total;
    check(fullDepth > 150, "fixture: the library is deeper than the default sampling depth (" + std::to_string(fullDepth) + "x)");
    check(byDefault.ran && byDefault.readAudit && std::fabs(byDefault.sampledFraction - 125.0 / fullDepth) < 0.01,
          "TESSERACT_EVAL_DEPTH unset: sampled to 125x (" + std::to_string(byDefault.sampledFraction) + ")");
    check(all.sampledFraction == 1.0 && fedAll == 2 * pairs.size(), "TESSERACT_EVAL_DEPTH=0: every read");
    check(std::fabs(fifty.sampledFraction - 50.0 / fullDepth) < 0.01 && fedFifty < fedAll / 2 && fedFifty > fedAll / 8,
          "TESSERACT_EVAL_DEPTH=50: sampled to 50x (" + std::to_string(fifty.sampledFraction) + ")");
    check(all.verdict == "SUSPECT" && all.mapper == opt.mapper && fs::exists(off / "evaluation.junctions.tsv"), "run(): the module's result and files");
    check(has(runLog, "[evaluate] enabled=1 implemented=1 verdict=SUSPECT"), "run(): one summary line on stderr");
    testenv::clearTesseractEnv();

    // The flag in the registry.
    const env::Spec* spec = env::find("TESSERACT_EVAL_DEPTH");
    check(spec && spec->kind == env::Kind::Real, "TESSERACT_EVAL_DEPTH is a registered real flag");
    if (spec) {
        env::Parsed p;
        std::string why;
        for (const char* ok : {"0", "125", "62.5", "1000000"}) check(env::parse(*spec, ok, p, why), std::string("TESSERACT_EVAL_DEPTH accepts ") + ok);
        check(env::parse(*spec, "62.5", p, why) && p.r == 62.5, "TESSERACT_EVAL_DEPTH parses to the number");
        for (const char* bad : {"-1", "abc", "1e7", "", "12x"}) check(!env::parse(*spec, bad, p, why), std::string("TESSERACT_EVAL_DEPTH rejects '") + bad + "'");
    }
}

// The real thing, when a mapper is installed.
void realMapper(const Fixture& fx, const fs::path& dir, const std::vector<Library>& libs) {
    for (const char* prog : {"minimap2", "bwa"}) {
        if (std::system((std::string("command -v ") + prog + " >/dev/null 2>&1").c_str()) != 0) {
            std::printf("  SKIP  %s is not on the PATH: the end-to-end read audit with it is not exercised\n", prog);
            continue;
        }
        const fs::path out = dir / (std::string("real_") + prog);
        fs::create_directories(out);
        evaluate::Input in = inputOf(fx, out);
        in.libraries = &libs;
        in.threads = 2;
        evaluate::Options opt;
        opt.mapper = prog;
        opt.targetDepth = 0;
        opt.verbose = false;
        evaluate::Detail d;
        const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);
        const evaluate::Junction *clean = row(d, 0, "core"), *cleanRev = row(d, 1, "core"), *chim = row(d, 2, "core");
        const std::string tag = std::string(prog) + ": ";
        check(r.readAudit, tag + "the read audit ran: " + r.readAuditNote);
        check(clean && clean->verdict == "VERIFIED" && cleanRev && cleanRev->verdict == "VERIFIED", tag + "the clean joins are VERIFIED");
        check(chim && chim->verdict == "REFUTED", tag + "the planted chimera is REFUTED");
        check(r.verdict == "SUSPECT" && r.refuted == 1, tag + "SUSPECT with one refuted junction (" + std::to_string(r.refuted) + ")");
        bool site = false;
        for (const evaluate::DisputedSite& s : d.disputed) site = site || (s.contig == 0 && s.pos == kSnp && s.type == "SNP");
        check(site, tag + "the planted disputed site is found");
    }
}

// ---- 6. layer J --------------------------------------------------------------------------------------

void ledgerLayer(const Fixture& fx, const fs::path& dir) {
    const fs::path out = dir / "ledger";
    fs::create_directories(out);
    testenv::clearTesseractEnv();
    check(ledger::joinRecords().empty(), "J: no ledger, no join rows in memory");
    evaluate::Input in = inputOf(fx, out);
    evaluate::Options opt;
    opt.verbose = false;
    opt.writeFiles = false;
    evaluate::Detail d;
    const evaluate::Result none = evaluate::evaluateAssembly(in, opt, &d);
    check(value(d, "join_ledger_rows") == "." && !row(d, 0, "core")->hasJoin && has(none.json, "\"join_ledger\": {\"available\": false"),
          "J: without the ledger the layer is absent, not failed");

    setenv("TESSERACT_LEDGER", "1", 1);
    check(ledger::open(out.string()), "J: the ledger opens");
    // A1 -> C1 across the repeat (unitigs 0 and 3), accepted on pairs; B1 -> D1 the same join of
    // the contig that is walked backwards; A2 -> D2 refused; a row of another k.
    ledger::join(K, "pair", 0, 1, 3, 0, 14, 12, 4, 1, 3, "0:14/1;3:12/0", "accept", "pairs>=min_link");
    ledger::join(K, "thread", 1, 1, 4, 0, ledger::kNA, ledger::kNA, -1, ledger::kNA, 9, "", "accept", "thread_exact");
    ledger::join(K, "pair", 5, 1, 9, 0, 2, 1, 8, 6, 0, "", "refuse", "rival_within_tie_ratio");
    ledger::join(21, "pair", 5, 1, 9, 0, 30, 30, -1, 0, 0, "", "accept", "another rung");
    check(ledger::joinRecords().size() == 4 && ledger::joinRecords()[0].kind == "pair" && ledger::joinRecords()[0].pairsFrom == 14 &&
              ledger::joinRecords()[0].seq >= 1 && ledger::joinRecordsDropped() == 0, "J: the join rows are kept in memory as they were written");
    const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);
    const evaluate::Junction *core = row(d, 0, "core"), *rcore = row(d, 1, "core"), *chim = row(d, 2, "core");
    check(core->hasJoin && core->joinKind == "pair" && core->joinPairsFrom == 14 && core->joinPairsTo == 12 && core->joinRivalPairs == 1 &&
              core->joinThreadReads == 3 && core->joinSplit == "0:14/1;3:12/0", "J: the accepted join labels the core it crossed");
    check(row(d, 0, "link", 0)->hasJoin && row(d, 0, "link", 1)->hasJoin, "J: ... and the links inside it");
    check(rcore->hasJoin && rcore->joinKind == "thread" && rcore->joinThreadReads == 9 && rcore->joinPairsFrom < 0, "J: a join is found on a walk against its direction");
    check(!chim->hasJoin, "J: a refused join and a join of another k label nothing");
    check(value(d, "join_ledger_rows") == "4" && value(d, "join_ledger_accepted") == "3" && value(d, "join_ledger_matched") == "2" &&
              value(d, "junctions_with_join") == "6", "J: counts in evaluation.tsv (" + value(d, "join_ledger_accepted") + ", " +
              value(d, "join_ledger_matched") + ", " + value(d, "junctions_with_join") + ")");
    check(has(r.json, "\"layers\": [\"G\", \"J\"]") && has(r.json, "\"join_ledger\": {\"available\": true, \"rows\": 4"), "J: the layer is named in the JSON");
    ledger::close();
    check(ledger::joinRecords().empty(), "J: closing the ledger drops the rows");
    check(linesOf(slurp(out / "decisions.tsv")).size() == 5, "J: decisions.tsv is unchanged by being read from memory (header and four rows)");
    testenv::clearTesseractEnv();
}

// ---- 8. the sub-command ------------------------------------------------------------------------------

int cli(std::vector<std::string> args, const fs::path& capture, std::string* outText = nullptr) {
    std::vector<char*> argv;
    for (std::string& a : args) argv.push_back(a.data());
    Capture o(1, capture.string() + ".out"), e(2, capture.string() + ".err");
    const int rc = evaluate::cliMain(static_cast<int>(argv.size()), argv.data());
    const std::string so = o.release();
    e.release();
    if (outText) *outText = so;
    return rc;
}

void subCommand(const Fixture& fx, const fs::path& dir, const fs::path& sam) {
    const fs::path out = dir / "cli", fa = dir / "contigs.fasta", gfa = dir / "assembly_graph.gfa";
    {
        std::string text;
        for (size_t i = 0; i < fx.names.size(); ++i) {
            text += ">" + fx.names[i] + " length=" + std::to_string(fx.seqs[i].size()) + "\n";
            for (size_t p = 0; p < fx.seqs[i].size(); p += 60) text += fx.seqs[i].substr(p, 60) + "\n";
        }
        spit(fa, text);
        size_t segs = 0, links = 0;
        std::string err;
        check(writeGfa(gfa.string(), fx.g, fx.paths, segs, links, err) && segs == 11 && links == 8, "cli: the fixture's GFA is written");
    }
    const std::string before = slurp(fa);
    std::string text;
    const int status = cli({"evaluate", "--contigs", fa.string(), "--gfa", gfa.string(), "--sam", sam.string(), "-o", out.string()}, dir / "cli1", &text);
    check(status == 0, "cli: exit status 0");
    check(has(text, "verdict\tSUSPECT\n") && has(text, "REFUTED core chimera:2001-2200 segments 5+,7+,9+"), "cli: the verdict and the finding on stdout");
    check(has(slurp(out / "evaluation.tsv"), "verdict\tSUSPECT\n") && has(slurp(out / "evaluation.tsv"), "junctions\t9\n") &&
              has(slurp(out / "evaluation.tsv"), "verified\t8\n"), "cli: the graph read back from the GFA gives the same nine junctions");
    check(has(slurp(out / "evaluation.contigs.tsv"), "clean_fwd length=1600\t1600\t"), "cli: contigs keep the header they have in the file");
    check(slurp(fa) == before, "cli: report-only, contigs.fasta is not touched");

    // Contigs alone, as for another assembler's output: the reads still find the misjoin.
    const fs::path out2 = dir / "cli2";
    check(cli({"evaluate", "--contigs", fa.string(), "--sam", sam.string(), "-o", out2.string()}, dir / "cli2", &text) == 0 &&
              has(text, "verdict\tSUSPECT\n") && has(text, "REFUTED clipcore chimera:"), "cli: without a GFA the breakpoint is found from the reads");
    check(has(slurp(out2 / "evaluation.tsv"), "junctions\t0\n") && has(slurp(out2 / "evaluation.tsv"), "breakpoints\t1\n"), "cli: no junction inventory without a graph");

    check(cli({"evaluate", "--contigs", fa.string()}, dir / "cli3") == 2, "cli: no output directory is a usage error");
    check(cli({"evaluate", "--contigs", fa.string(), "-o", out.string(), "--nosuch"}, dir / "cli4") == 2, "cli: an unknown option is a usage error");
    check(cli({"evaluate", "--contigs", (dir / "absent.fa").string(), "-o", out.string()}, dir / "cli5") == 1, "cli: unreadable contigs fail");
    check(cli({"evaluate", "--contigs", fa.string(), "-o", out.string(), "--depth", "-3"}, dir / "cli6") == 2, "cli: a negative depth is refused");
    check(cli({"evaluate", "--help"}, dir / "cli7", &text) == 0 && has(text, "--contigs"), "cli: --help");
}

// ---- 9. the GC-against-depth curve -----------------------------------------------------------------------

void gcCurve(const fs::path& dir) {
    // 30 kb at 40% GC under 20x, then 30 kb at 60% GC under 40x.
    const size_t half = 30000;
    const std::string rich = randomSeq(half, 0.60);
    const std::vector<std::string> names = {"gc"}, seqs = {randomSeq(half, 0.40) + rich};
    std::string sam = "@SQ\tSN:gc\tLN:" + std::to_string(2 * half) + "\n";
    size_t id = 0;
    const std::string qual(kRead, 'I');
    for (size_t p = 0; p + kRead <= 2 * half; p += 5) {
        const int copies = p >= half ? 2 : 1;
        for (int c = 0; c < copies; ++c) {
            sam += "g" + std::to_string(++id) + "\t0\tgc\t" + std::to_string(p + 1) + "\t60\t" + std::to_string(kRead) + "M\t*\t0\t0\t" +
                   seqs[0].substr(p, kRead) + "\t" + qual + "\n";
        }
    }
    const fs::path file = dir / "gc.sam";
    spit(file, sam);
    evaluate::Input in;
    in.outDir = dir.string();
    in.names = &names;
    in.seqs = &seqs;
    evaluate::Options opt;
    opt.samPath = file.string();
    opt.verbose = false;
    opt.writeFiles = false;
    evaluate::Detail d;
    const evaluate::Result r = evaluate::evaluateAssembly(in, opt, &d);
    check(r.readAudit && value(d, "gc_windows") == "150", "GC: 400-base windows of the contig (" + value(d, "gc_windows") + ")");
    check(r.gcBias > 1.7 && r.gcBias < 2.3, "GC: depth at the GC-rich tail is twice that at the median (" + std::to_string(r.gcBias) + ")");
    double at40 = 0, at60 = 0;
    {
        std::istringstream curve(r.gcCurve);
        std::string part;
        while (std::getline(curve, part, ',')) {
            if (part.compare(0, 3, "40:") == 0) at40 = std::atof(part.c_str() + 3);
            if (part.compare(0, 3, "60:") == 0) at60 = std::atof(part.c_str() + 3);
        }
    }
    check(at40 > 0.8 && at40 < 1.2 && at60 > 1.7 && at60 < 2.3 && at60 / at40 > 1.7, "GC: the curve gives the two levels: " + r.gcCurve);
    check(r.verdict == "PASS" && r.disputedSites == 0 && r.breakpoints == 0, "GC: uneven depth alone is no finding (" + r.verdict + ")");
    check(std::fabs(d.contigs[0].meanDepth - 30.0) < 1.0 && d.contigs[0].zeroDepthBases == 0, "GC: per-contig depth (" + std::to_string(d.contigs[0].meanDepth) + ")");
    check(r.mappedPct == 100.0 && r.properPairPct == 0.0, "GC: unpaired reads give no proper-pair percentage");
}

// ---- 10. the SAM helpers of mappolish.h --------------------------------------------------------------------

// ---- layer L: the linkage-break scan -------------------------------------------------------------
//
// One 2000-bp contig whose copy-distinguishing sites S1 (800) and S2 (950) lie 150 bp apart. Read
// pairs have one read over each site, in two kinds of molecule. Chimeric contig: the molecules
// carry (contig, other) and (other, contig) and none carries the contig's pair: a linkage break
// of odd parity, REFUTED. Clean contig: (contig, contig) and (other, other): linked, no row.
void linkageScan(const fs::path& dir) {
    const std::string contig = randomSeq(2000);
    auto variant = [&](bool a1, bool a2) {   // true = the other allele at that site
        std::string v = contig;
        if (a1) v[800] = otherBase(v[800]);
        if (a2) v[950] = otherBase(v[950]);
        return v;
    };
    auto samFor = [&](const std::vector<std::pair<std::pair<bool, bool>, int>>& kinds, int mapq = 60) {
        std::string out = "@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:2000\n";
        const std::string qual(100, 'I');
        int n = 0;
        // Background: two-copy-free cover so that the read lengths and fragment lengths are measured.
        for (const auto& kind : kinds) {
            const std::string v = variant(kind.first.first, kind.first.second);
            for (int i = 0; i < kind.second; ++i, ++n) {
                const std::string name = "p" + std::to_string(n);
                const int p1 = 760 + static_cast<int>(rng() % 30), p2 = 910 + static_cast<int>(rng() % 30);   // 0-based starts
                const int tlen = p2 + 100 - p1;
                out += name + "\t99\tctg\t" + std::to_string(p1 + 1) + "\t" + std::to_string(mapq) + "\t100M\t=\t" + std::to_string(p2 + 1) + "\t" + std::to_string(tlen) + "\t" +
                       v.substr(p1, 100) + "\t" + qual + "\n";
                out += name + "\t147\tctg\t" + std::to_string(p2 + 1) + "\t" + std::to_string(mapq) + "\t100M\t=\t" + std::to_string(p1 + 1) + "\t" + std::to_string(-tlen) + "\t" +
                       v.substr(p2, 100) + "\t" + qual + "\n";
            }
        }
        return out;
    };
    const std::vector<std::string> names = {"ctg"}, seqs = {contig};
    evaluate::Input in;
    in.outDir = dir.string();
    in.names = &names;
    in.seqs = &seqs;
    in.k = K;
    in.threads = 1;
    // maxDepthRatio 0: the reads of these fixtures are concentrated on the two sites, which the
    // multi-copy guard (tested below) would read as excess depth.
    auto run = [&](const std::string& sam, evaluate::Detail& d, bool linkage, double maxDepthRatio = 0, double minMapq = 10, double multicopy = 2.0) {
        const fs::path f = dir / "linkage.sam";
        spit(f, sam);
        evaluate::Options o;
        o.samPath = f.string();
        o.verbose = false;
        o.writeFiles = false;
        o.linkage = linkage;
        o.thr.linkMaxDepthRatio = maxDepthRatio;
        o.thr.linkMinMapq = static_cast<int>(minMapq);
        o.thr.multicopyRatio = multicopy;
        return evaluate::evaluateAssembly(in, o, &d);
    };

    evaluate::Detail dc;
    const evaluate::Result rc1 = run(samFor({{{false, true}, 40}, {{true, false}, 40}}), dc, true);
    const evaluate::Junction* lk = row(dc, 0, "linkage");
    check(rc1.linkageRan && rc1.linkageStretches == 1 && rc1.linkageBreaks == 1 && lk != nullptr,
          "L: no molecule carries the contig's pair of alleles: one linkage break");
    check(lk && lk->verdict == "REFUTED" && lk->pa == 40 && lk->ap == 40 && lk->pairSpan == 0 && lk->start == 800 && lk->end == 951,
          "L: odd parity is REFUTED, with RA = AR = 40 and RR = 0 at 800-950");
    check(rc1.verdict == "SUSPECT" && rc1.breakpoints == 1 && rc1.refuted == 0, "L: the integrity verdict is SUSPECT");
    check(rc1.readSupportedN50 < 2000, "L: the read-supported N50 is cut at the break (" + std::to_string(rc1.readSupportedN50) + ")");

    evaluate::Detail dn;
    const evaluate::Result rc2 = run(samFor({{{false, true}, 40}, {{true, false}, 40}}), dn, false);
    check(!rc2.linkageRan && row(dn, 0, "linkage") == nullptr && rc2.breakpoints == 0, "L: with the scan off there is no linkage row");

    evaluate::Detail dok;
    const evaluate::Result rc3 = run(samFor({{{false, false}, 40}, {{true, true}, 40}}), dok, true);
    check(rc3.linkageRan && rc3.linkageStretches == 1 && rc3.linkageBreaks == 0 && row(dok, 0, "linkage") == nullptr,
          "L: a clean pair of copies (contig/contig, other/other) is linked: no row");

    evaluate::Detail dthin;
    const evaluate::Result rc4 = run(samFor({{{false, true}, 4}, {{true, false}, 4}, {{false, false}, 40}}), dthin, true);
    check(row(dthin, 0, "linkage") == nullptr, "L: too few templates on the switched alleles: not a strict BREAK");

    // Multi-copy guard: depth over the sites far above the contig's mean depth is not a phase call.
    evaluate::Detail dmc;
    run(samFor({{{false, true}, 40}, {{true, false}, 40}}), dmc, true, 1.5);
    check(row(dmc, 0, "linkage") == nullptr, "L: depth at the sites far above the contig mean (multi-copy): no linkage break");
    // Ambiguously placed reads (low MAPQ) are not counted.
    evaluate::Detail dmq;
    const evaluate::Result rq = run(samFor({{{false, true}, 40}, {{true, false}, 40}}, 0), dmq, true, 0);
    check(rq.linkageBreaks == 0 && row(dmq, 0, "linkage") == nullptr, "L: reads of MAPQ 0 do not make a linkage break");
    // Copy-number guard: the contig's depth over the single-copy depth (here equal, ratio 1.0) at or above
    // the ratio makes the REFUTED linkage row MULTICOPY: no breakpoint, no cut, not SUSPECT, a REVIEW reason.
    evaluate::Detail dcn;
    const evaluate::Result rcn = run(samFor({{{false, true}, 40}, {{true, false}, 40}}), dcn, true, 0, 10, 0.5);
    const evaluate::Junction* lcn = row(dcn, 0, "linkage");
    check(lcn && lcn->verdict == "MULTICOPY" && has(lcn->note, "multicopy_variant"), "L: copy-number guard: the row becomes MULTICOPY");
    check(rcn.breakpoints == 0 && rcn.linkageBreaks == 0 && rcn.multicopyRows == 1 && rcn.verdict == "REVIEW" && rcn.readSupportedN50 == 2000,
          "L: copy-number guard: no breakpoint, REVIEW, no cut (" + rcn.verdict + ")");
}

// ---- layer L, parity over weak breaks, and the multi-copy contig guard ------------------------------
// Three sites 800, 950, 1100. Step 1 is a strict break (RA = AR = 40). Step 2 is a weak one
// (RA = AR = 3, under the strict floor of 5, RR = 0): the stretch has two breaks, an even mosaic, not
// an odd chimera. And the same data on a contig at 2x the single-copy depth is MULTICOPY.
void linkageParity(const fs::path& dir) {
    const std::string contig = randomSeq(2000);
    std::string sam = "@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:2000\n";
    const std::string qual(100, 'I');
    int n = 0;
    // One pair: read 1 starts near s1 and carries the other base at `site1` (-1: none), read 2 near s2 and at `site2`.
    auto add = [&](int s1, int site1, int s2, int site2, int count) {
        for (int i = 0; i < count; ++i, ++n) {
            const int p1 = s1 + static_cast<int>(rng() % 30), p2 = s2 + static_cast<int>(rng() % 30);
            std::string c1 = contig, c2 = contig;
            if (site1 >= 0) c1[static_cast<size_t>(site1)] = otherBase(c1[static_cast<size_t>(site1)]);
            if (site2 >= 0) c2[static_cast<size_t>(site2)] = otherBase(c2[static_cast<size_t>(site2)]);
            const std::string name = "q" + std::to_string(n);
            const int tlen = p2 + 100 - p1;
            sam += name + "\t99\tctg\t" + std::to_string(p1 + 1) + "\t60\t100M\t=\t" + std::to_string(p2 + 1) + "\t" + std::to_string(tlen) + "\t" + c1.substr(static_cast<size_t>(p1), 100) + "\t" + qual + "\n";
            sam += name + "\t147\tctg\t" + std::to_string(p2 + 1) + "\t60\t100M\t=\t" + std::to_string(p1 + 1) + "\t" + std::to_string(-tlen) + "\t" + c2.substr(static_cast<size_t>(p2), 100) + "\t" + qual + "\n";
        }
    };
    // step 1: sites 800 and 950, a strict break: (contig, other) x40 and (other, contig) x40
    add(760, -1, 910, 950, 40);
    add(760, 800, 910, -1, 40);
    // step 2: sites 950 and 1100, a weak break: RA = AR = 3 (under the strict floor), RR = 0, AA = 30
    add(910, -1, 1060, 1100, 3);
    add(910, 950, 1060, -1, 3);
    add(910, 950, 1060, 1100, 30);
    const std::vector<std::string> names = {"ctg"}, seqs = {contig};
    evaluate::Input in;
    in.outDir = dir.string();
    in.names = &names;
    in.seqs = &seqs;
    in.k = K;
    in.threads = 1;
    const fs::path f = dir / "parity.sam";
    spit(f, sam);
    auto run = [&](double multicopy, evaluate::Detail& d) {
        evaluate::Options o;
        o.samPath = f.string();
        o.verbose = false;
        o.writeFiles = false;
        o.thr.multicopyRatio = multicopy;
        return evaluate::evaluateAssembly(in, o, &d);
    };
    evaluate::Detail d;
    const evaluate::Result r = run(2.0, d);
    const evaluate::Junction* lk = row(d, 0, "linkage");
    check(r.linkageRan && lk != nullptr, "L: parity fixture: a linkage row exists");
    check(lk && lk->verdict == "ALT" && has(lk->note, "mosaic_even") && has(lk->note, "breaks=2"),
          "L: a strict break and a weak break in one stretch: even parity, ALT and not REFUTED" + (lk ? ": " + lk->verdict + " " + lk->note : std::string()));
    check(r.breakpoints == 0 && r.linkageBreaks == 0 && r.verdict != "SUSPECT", "L: the even mosaic is not SUSPECT (" + r.verdict + ")");
    evaluate::Detail dm;
    const evaluate::Result rm = run(0.5, dm);   // sampled depth equals the contig's: ratio 1.0 >= 0.5
    check(rm.breakpoints == 0 && rm.linkageBreaks == 0 && rm.verdict != "SUSPECT",
          "L: a multi-copy contig has no linkage break and is not SUSPECT (" + rm.verdict + ")");
    // with a REFUTED row there, the same data on a multi-copy contig must show MULTICOPY: drop the weak step
    check(rm.multicopyRows == 0, "L: nothing was REFUTED here, so nothing is demoted to MULTICOPY");
}

void samHelpers() {
    check(mapperOfProgram("minimap2") == Mapper::Minimap2 && mapperOfProgram("/opt/my tools/minimap2") == Mapper::Minimap2 &&
              mapperOfProgram("/usr/bin/bwa") == Mapper::BwaMem && mapperOfProgram("bwa-mem2") == Mapper::BwaMem &&
              mapperOfProgram("bowtie2") == Mapper::Bowtie2 && mapperOfProgram("/bin/cat") == Mapper::None && mapperOfProgram("") == Mapper::None,
          "mapperOfProgram reads the program's base name");
    Mapper m = Mapper::None;
    check(!parseMapper("minimap2", m) && std::string(mapperName(Mapper::Minimap2)) == "minimap2", "--map-polish still does not take minimap2");
    const std::string mm = mapperStreamCommand(Mapper::Minimap2, "/opt/my tools/minimap2", "/tmp/a b/ref.fa", 7, true, "/tmp/a b/log");
    check(has(mm, "'/opt/my tools/minimap2' -ax sr --secondary=no -Y -t 7 '/tmp/a b/ref.fa' - 2>'/tmp/a b/log'"), "minimap2 stream command, paths quoted: " + mm);
    const std::string bw = mapperStreamCommand(Mapper::BwaMem, "bwa", "ref.fa", 0, true, "");
    check(has(bw, "'bwa' index 'ref.fa'") && has(bw, "&& 'bwa' mem -Y -p -t 1 'ref.fa' - 2>>/dev/null"), "bwa stream command, interleaved pairs: " + bw);
    check(!has(mapperStreamCommand(Mapper::BwaMem, "bwa", "ref.fa", 2, false, ""), " -p "), "bwa stream command, single reads");
    check(mapperStreamCommand(Mapper::Bowtie2, "bowtie2", "ref.fa", 1, true, "").empty() && mapperStreamCommand(Mapper::None, "x", "r", 1, true, "").empty(),
          "no stream command for bowtie2 or for no mapper");

    char header[] = "@SQ\tSN:x\tLN:10\n";
    SamRecord rec;
    check(parseSamLine(header, rec) == SamLineKind::Header, "a header line");
    char shortLine[] = "q\t0\tx\t1\t60\t4M\n";
    check(parseSamLine(shortLine, rec) == SamLineKind::Malformed, "a line with fewer than eleven fields");
    char full[] = "q7\t163\tctg\t12\t37\t2S3M\t=\t40\t31\tACGTA\tIIIII\tNM:i:0\n";
    check(parseSamLine(full, rec) == SamLineKind::Record && std::string(rec.qname) == "q7" && rec.flag == 163 && std::string(rec.rname) == "ctg" &&
              rec.pos == 12 && rec.mapq == 37 && std::string(rec.cigar) == "2S3M" && std::string(rec.rnext) == "=" && rec.pnext == 40 &&
              rec.tlen == 31 && std::string(rec.seq) == "ACGTA" && std::string(rec.qual) == "IIIII" && rec.seqLen == 5,
          "a record's eleven fields");
    char bare[] = "q\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII";
    check(parseSamLine(bare, rec) == SamLineKind::Record && rec.seqLen == 2 && std::string(rec.qual) == "II", "a last line without a line break");
    check(samCigarConsistent("2S3M", 5) && samCigarConsistent("3M2D2M1I1M", 7) && samCigarConsistent("5H3=2X", 5), "consistent CIGARs");
    check(!samCigarConsistent("3M", 5) && !samCigarConsistent("M", 1) && !samCigarConsistent("5", 5) && !samCigarConsistent("5Q", 5) &&
              !samCigarConsistent("*", 0) && !samCigarConsistent("99999999999M", 5), "inconsistent or malformed CIGARs");

    // The stream itself: output is read line by line, the exit status is reported.
    MapperStream ok;
    std::string err;
    check(ok.start("printf 'one\\ntwo\\n'", false, err), "MapperStream starts a command");
    std::string got;
    while (char* l = ok.readLine()) got += l;
    check(got == "one\ntwo\n" && ok.finish(err), "MapperStream: lines, then a clean finish");
    MapperStream echo;
    check(echo.start("cat", true, err) && echo.stdinFd() >= 0, "MapperStream with a pipe to the command's input");
    const char msg[] = "fed\n";
    check(::write(echo.stdinFd(), msg, 4) == 4, "MapperStream: the input pipe is writable");
    echo.closeStdin();
    char* back = echo.readLine();
    check(back && std::string(back) == "fed\n" && echo.readLine() == nullptr && echo.finish(err), "MapperStream: what is fed comes back, end of input ends the command");
    MapperStream bad;
    err.clear();
    check(bad.start("exit 5", false, err) && bad.readLine() == nullptr && !bad.finish(err) && has(err, "status 5"), "MapperStream: a failing command: " + err);
    MapperStream missing;
    err.clear();
    check(missing.start("/nonexistent/mapper 2>/dev/null", false, err) && !missing.finish(err) && has(err, "not found"), "MapperStream: a command that does not exist: " + err);
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_evaluate_" + std::to_string(::getpid()));
    fs::remove_all(root);
    fs::create_directories(root);

    const Fixture fx;
    const std::vector<Pair> pairs = cutPairs(fx.molecules, {0, 1, 2, 3, 4});
    const fs::path sam = root / "reads.sam";
    spit(sam, samOf(pairs, fx.names, fx.seqs));
    writeFastq(root / "R1.fq", root / "R2.fq.gz", pairs);
    Library lib;
    lib.r1 = (root / "R1.fq").string();
    lib.r2 = (root / "R2.fq.gz").string();
    const std::vector<Library> libs = {lib};

    inventory(fx, root);
    readAudit(fx, root, sam);
    cleanOnly(fx, root);
    noMapper(fx, root, libs);
    childMapper(fx, root, sam, pairs, libs);
    realMapper(fx, root, libs);
    ledgerLayer(fx, root);
    subCommand(fx, root, sam);
    gcCurve(root);
    linkageScan(root);
    linkageParity(root);
    samHelpers();

    fs::remove_all(root);
    std::printf("test_evaluate: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED", checks, failures,
                failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
