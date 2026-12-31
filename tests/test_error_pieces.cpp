// Read errors among the loose pieces of a graph (src/error_pieces.h).
//
//   1. what is asked about: a piece that lies in its whole length on a record and differs in single letters, on either strand and over the ends of a
//      circle; not one that hangs over an end, or that resembles nothing;
//   2. the odds: few good reads among many are errors, among few they are a second version; one strand alone; letters that stay together;
//   3. on read files: the pieces that misread letters make go, a second version at a twelfth of the depth stays, and so does a rare plasmid;
//   4. the loose pieces of a graph: the same, and what is linked is not touched.
#include "rule_count.h"
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "error_pieces.h"

#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <new>
#include <random>

// Every piece of memory taken with `new` is counted; its size stands in front of it.
static std::atomic<long long> live{0}, most{0};
static void* take(std::size_t n) {
    auto* p = static_cast<char*>(std::malloc(n + 16));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const long long now = live += static_cast<long long>(n);
    for (long long m = most; now > m && !most.compare_exchange_weak(m, now);) {}
    return p + 16;
}
static void give(void* p) noexcept {
    if (!p) return;
    char* q = static_cast<char*>(p) - 16;
    live -= static_cast<long long>(*reinterpret_cast<std::size_t*>(q));
    std::free(q);
}
void* operator new(std::size_t n) { return take(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept { try { return take(n); } catch (const std::bad_alloc&) { return nullptr; } }      // of std::stable_sort
void operator delete(void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { give(p); }

using namespace v3r;
using namespace ts;
using errorpieces::Call;
using errorpieces::Twin;
using errorpieces::Verdict;

namespace {

std::string letters(std::mt19937& g, size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; }
std::string changed(std::string s, size_t at) { s[at] = s[at] == 'A' ? 'C' : 'A'; return s; }

void likeness() {
    std::mt19937 g(3);
    const std::string host = letters(g, 5000), other = letters(g, 900);
    const std::string piece = changed(host.substr(1000, 150), 70);
    std::string longer = host.substr(2000, 150), over = host.substr(4900) + letters(g, 50), twice = changed(changed(host.substr(300, 150), 40), 100);
    longer.insert(75, 1, longer[75] == 'A' ? 'C' : 'A');
    const std::vector<std::string> hosts{other, host}, pieces{piece, rc(piece), longer, over, letters(g, 150), host.substr(3000, 150), rc(twice)};
    const std::vector<Twin> t = errorpieces::twins(hosts, pieces);
    const std::vector<Twin> many = errorpieces::twins(hosts, pieces, 4);
    bool same = many.size() == t.size();
    for (size_t i = 0; same && i < t.size(); ++i) same = many[i].sites == t[i].sites && many[i].open == t[i].open && many[i].stands.size() == t[i].stands.size();
    expect(same, "the same on four threads");
    const auto lies = [&](const Twin& x, bool turned, size_t at) { return x.stands.size() == 1 && x.stands[0].record == 1 && x.stands[0].turned == turned && x.stands[0].at == at; };
    expect(lies(t[0], false, 1000) && t[0].sites == std::vector<size_t>{70}, "a near copy is found where it lies");
    expect(lies(t[1], true, 1000) && t[1].sites == std::vector<size_t>{79}, "and on the other strand");
    expect(t[2].sites.size() > 30, "a letter more, and everything behind it differs");
    expect(t[3].stands.empty() && t[4].stands.empty(), "an end that hangs over and what resembles nothing are not asked about");
    expect(lies(t[5], false, 3000) && t[5].sites.empty() && !t[5].ask(), "a true piece differs nowhere");
    expect(t[6].sites == std::vector<size_t>({49, 109}), "two letters are two places");
    expect(errorpieces::twins({host + rc(host)}, {piece})[0].stands.size() == 2, "every copy of the stretch is known");
    std::vector<std::string> open{host};
    open[0][1070] = 'N';
    expect(errorpieces::twins(open, {piece})[0].open, "a letter that the record leaves open is no contradiction");
}

// `with` molecules that show the piece and `against` that show the record, at `sites` letters, all in one read of quality q.
std::vector<Call> calls(size_t with, size_t against, int sites, int q, int strands = 2, bool together = true) {
    std::vector<Call> v;
    for (size_t m = 0; m < with + against; ++m)
        for (int s = 0; s < sites; ++s) {
            Call c;
            c.molecule = m;
            c.site = s;
            c.piece = m < with && (together || static_cast<int>(m) % sites == s);
            c.host = !c.piece;
            c.quality = q;
            c.strand = m < with ? static_cast<int>(m) % strands : static_cast<int>(m & 1);
            v.push_back(c);
        }
    return v;
}
void odds() {
    const certainty::Calibration c;                       // the priors
    const auto real = [&](std::vector<Call> v, int sites = 1) { return errorpieces::weigh(std::move(v), static_cast<size_t>(sites), 150, c).real; };
    expect(real(calls(2, 60, 1, 37)) < 0 && real(calls(2, 700, 1, 37)) < -2, "two molecules beside sixty, or seven hundred, were misread");
    // One molecule on either side, as in every thin place: nobody knows which of the two was misread.
    const auto error = [&](size_t with, size_t against) { return errorpieces::weigh(calls(with, against, 1, 37), 1, 150, c).error(); };
    expect(std::fabs(real(calls(1, 1, 1, 37))) < 0.1 && !error(1, 1) && !error(2, 1) && !error(1, 2) && !error(2, 60), "a piece stays while it may be the right one");
    expect(error(1, 8) && error(2, 700), "and goes when that is certain, 100 to 1");
    for (const auto& n : {std::array<size_t, 2>{2, 5}, {1, 7}, {3, 3}}) {
        std::vector<Call> there = calls(n[0], n[1], 1, 25), back = there;
        for (Call& o : back) std::swap(o.piece, o.host);
        expect((real(there) < 0) == (n[0] < n[1]) && (n[0] == n[1] || (real(there) < 0) != (real(back) < 0)), "exchange the record and the piece, and the answer turns round");
    }
    expect(real(calls(12, 60, 1, 37)) > 2 && real(calls(40, 700, 1, 37)) > 2, "a twelfth of the depth is a second version");
    expect(real(calls(3, 3, 1, 37)) > 0, "in a thin place three of six are one too");
    expect(real(calls(2, 60, 1, 12)) < real(calls(2, 60, 1, 37)), "poor letters say less");
    expect(real(calls(8, 400, 1, 37, 1)) < real(calls(8, 400, 1, 37, 2)) - 2, "letters of one strand alone say less than those of both");
    expect(real(calls(3, 100, 2, 37), 2) > 2 && real(calls(4, 100, 2, 37, 2, false), 2) < 0, "two letters that the same molecules show belong together, two that never meet are two errors");
    const Verdict none = errorpieces::weigh(calls(0, 50, 1, 37), 1, 150, c);
    expect(!none.asked && !none.error(), "when nobody shows the piece's letter nothing is known, and it stays");
}

struct Files {
    std::filesystem::path dir = std::filesystem::temp_directory_path() / ("error_pieces_" + std::to_string(std::random_device{}()));
    std::vector<certainty::Library> lib;
    int n = 0;
    std::ofstream one, two;
    Files() {
        std::filesystem::create_directories(dir);
        lib = {{(dir / "r_1.fq").string(), (dir / "r_2.fq").string(), false}};
        one.open(lib[0].r1);
        two.open(lib[0].r2);
    }
    ~Files() { std::filesystem::remove_all(dir); }
    void pair(std::string f) {
        std::string r[2] = {f.substr(0, 150), rc(f).substr(0, 150)};
        if (n & 1) std::swap(r[0], r[1]);
        one << "@r" << n << "\n" << r[0] << "\n+\n" << std::string(150, 'F') << "\n";
        two << "@r" << n++ << "\n" << r[1] << "\n+\n" << std::string(150, 'F') << "\n";
    }
    void circle(std::mt19937& g, const std::string& s, double depth) {
        const std::string t = s + s.substr(0, 700);
        for (size_t i = 0; i < static_cast<size_t>(depth * static_cast<double>(s.size()) / 300); ++i) { const size_t length = 320 + g() % 160; pair(t.substr(g() % s.size(), length)); }
    }
};

// Many pieces: what is looked up around them. --meta keeps every word once and as the smaller one of the two strands; the answers are the same.
void many() {
    std::mt19937 g(12);
    Files f;
    const std::string chr = letters(g, 40000);
    f.circle(g, chr, 40);
    std::vector<std::string> pieces;
    for (size_t i = 0; i < 4000; ++i) {
        const size_t at = 200 + g() % 39500;
        const std::string w = changed(chr, at);
        if (i % 40 == 0) f.pair(w.substr(at - 60, 400 - (at > 39600 ? 200 : 0)));
        pieces.push_back(w.substr(at - 60, 121));
    }
    f.one.close();
    f.two.close();
    certainty::Calibration c;
    c.usable = true;
    std::vector<char> wrong[2];
    double took[2] = {0, 0};
    for (const int lean : {0, 1}) {
        ::setenv("TESSERACT_LEAN", lean ? "1" : "0", 1);
        errorpieces::Asked st;
        const long long before = live;
        most = before;
        wrong[lean] = errorpieces::misread({chr}, {0}, pieces, {}, f.lib, c, 150, 3, st);
        took[lean] = static_cast<double>(most - before) / 1048576;
        ::unsetenv("TESSERACT_LEAN");
    }
    expect(wrong[0] == wrong[1] && std::count(wrong[0].begin(), wrong[0].end(), 1) >= 50, "the same pieces are errors, " + std::to_string(std::count(wrong[0].begin(), wrong[0].end(), 1)));
    expect(took[1] < 0.75 * took[0], "in less memory: " + std::to_string(took[1]) + " MB, and " + std::to_string(took[0]) + " for one genome");
}

void files() {
    std::mt19937 g(11);
    Files f;
    std::string chr = letters(g, 40000);
    chr.replace(30000, 900, chr.substr(5000, 900));
    const std::string rare = letters(g, 3000);
    std::string copy = chr.substr(20000, 4000);           // a second version of 4000 letters, at a twelfth of the depth
    for (const size_t at : {1000, 2000, 3000}) copy = changed(copy, at);
    f.circle(g, chr, 144);
    f.circle(g, copy, 12);
    f.circle(g, rare, 3);
    std::vector<std::string> pieces;
    // A letter that one molecule misread; the last piece lies over the ends of the circle. The first lies at the edge of a stretch that the
    // genome has twice: its reads come from the second copy, and what is beside it there is not beside it here.
    for (const size_t at : {30020, 9000, 39950}) {
        const std::string t = chr + chr.substr(0, 1000), w = changed(t, at);
        f.pair(w.substr(at - 60, 400));
        pieces.push_back(at == 30020 ? w.substr(30000, 121) : w.substr(at - 60, 121));
    }
    pieces.push_back(rc(copy.substr(1940, 121)));
    pieces.push_back(rare.substr(500, 190));
    pieces.push_back(chr.substr(700, 190));
    std::string slip = chr.substr(14900, 400);             // a letter more, in two molecules
    slip.insert(100, 1, slip[100] == 'A' ? 'C' : 'A');
    f.pair(slip);
    f.pair(slip.substr(10));
    pieces.push_back(slip.substr(40, 121));
    f.one.close();
    f.two.close();
    certainty::Calibration c;                             // the priors, as if a library had taught them
    c.usable = true;
    errorpieces::Asked st;
    const std::vector<char> wrong = errorpieces::misread({chr}, {1}, pieces, {}, f.lib, c, 150, 3, st);
    expect(wrong == std::vector<char>({1, 1, 1, 0, 0, 0, 0}), "misread letters go; a second version, a rare plasmid, true pieces and one with a letter more stay");
    errorpieces::Asked untaught;
    expect(errorpieces::misread({chr}, {1}, pieces, {}, f.lib, certainty::Calibration(), 150, 3, untaught) == std::vector<char>(7, 0) && !untaught.idle.empty() && st.idle.empty() && untaught.known.empty(),
           "a library that taught nothing judges nothing, and the log says so");
    expect(st.pieces == 7 && st.like == 5 && st.errors == 3, "five of the seven lie on the record");
    const std::vector<char> again = errorpieces::misread({chr}, {1}, pieces, {0, 1, 0, 0, 0, 0, 0}, {}, c, 150, 3, st);
    expect(again == std::vector<char>({1, 0, 1, 0, 0, 0, 0}) && st.pieces == 7, "the second time the answers are known, and what is skipped is not named");
    // TESSERACT_THIN_LETTERS (every --meta run) learns by what a call is worth together with those beside it: more than its own quality. The rows
    // below stay empty then, and what they say about a letter must not be asked.
    certainty::Calibration beside;
    beside.usable = true;
    for (double& e : beside.error) e = 0.5;
    beside.error[74] = c.error[37];                        // all letters here have quality 37, and 37 beside them
    beside.window = 4;
    errorpieces::Asked other;
    expect(errorpieces::misread({chr}, {1}, pieces, {}, f.lib, beside, 150, 3, other) == wrong, "a letter is worth what the calibration says, on its own scale");

    UnitigGraph graph;
    graph.setK(61);
    const auto node = [&](const std::string& s) { Unitig u; u.seq = s; u.coverage = 6; graph.nodes.push_back(u); };
    node(chr);
    for (const std::string& p : pieces) node(p);
    node(pieces[0].substr(0, 100));                        // an error that is still linked to its neighbour
    node(pieces[0].substr(40));
    graph.nodes[8].ends[1].push_back({9, 0});
    graph.nodes[9].ends[0].push_back({8, 1});
    const errorpieces::Asked gone = errorpieces::clearIslands(graph, f.lib, 150, 3);
    expect(fired::count(fired::ErrorIslands) == gone.errors, "the log counts the pieces that go");
    std::vector<bool> live;
    for (const Unitig& u : graph.nodes) live.push_back(!u.deleted);
    expect(live == std::vector<bool>({true, false, false, true, true, true, true, true, true, true}) && gone.errors == 2,
           "islands of misread letters leave the graph; without a link that closes the circle nobody lays a piece over its ends");
    ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
    for (Unitig& u : graph.nodes) u.deleted = false;
    errorpieces::clearIslands(graph, f.lib, 150, 3);
    ::unsetenv("TESSERACT_THIN_LETTERS");
    std::vector<bool> same;
    for (const Unitig& u : graph.nodes) same.push_back(!u.deleted);
    expect(same == live, "the same islands go when the library is learned by what is beside a letter");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    likeness();
    odds();
    many();
    files();
    return finish("test_error_pieces");
}
