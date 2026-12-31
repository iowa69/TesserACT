// Save points (src/save_point.h, save_archive.h, save_fields.h): what was written comes back the same to the last bit, and nothing that is not whole,
// not finished, or not built as this engine builds it is taken. Whole runs: tests/check_save_points.sh.
#include "save_fields.h"
#include "save_point.h"

#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "envflags.h"
#include "rule_count.h"
#include "test_env.h"
#include "util.h"

using namespace ts;

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}
bool has(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }
std::string bytesOf(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}
void putBytes(const std::string& path, const std::string& b) { std::ofstream(path, std::ios::binary) << b; }
std::string refusal(const std::function<void()>& f) {                 // "" when it goes through
    try { f(); } catch (const save::Failed& e) { return std::string("refused: ") + e.what(); }
    return "";
}
template <class T> void put(const std::string& path, T& x) {
    save::FileWriter f(path);
    save::write(f, "x", [&](auto& a) { a.part("x", x); });
    f.finish();
}
template <class T> void take(const std::string& path, T& x) {
    save::FileReader f(path);
    save::read(f, "x", [&](auto& a) { a.part("x", x); });
}
// Written, read into another object, written again: the same file, and as long as was foretold.
template <class T> void round(const std::string& dir, const std::string& what, T& x, T& y) {
    put(dir + "/a", x);
    take(dir + "/a", y);
    put(dir + "/b", y);
    check(bytesOf(dir + "/a") == bytesOf(dir + "/b"), what + " comes back the same");
    const uint64_t frame = 8 + 4 * 8 + 24 + 3 * 8;
    check(save::sizeOf([&](auto& a) { a.part("x", x); }) + frame == bytesOf(dir + "/a").size(), what + " is as long as foretold");
}
std::string dna(std::mt19937& r, size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[r() % 4]; return s; }
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    char pattern[] = "/tmp/tesseract-save-XXXXXX";
    const std::string dir = ::mkdtemp(pattern);
    const std::string path = dir + "/save_point.polished";
    std::mt19937 rnd(5);

    {   // every kind of part, and numbers bit by bit
        std::vector<double> d = {0.1, -0.0, std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::infinity(), std::nan("77"), 1e300}, d2;
        round(dir, "numbers with a point", d, d2);
        check(d2.size() == d.size() && std::memcmp(d.data(), d2.data(), d.size() * sizeof(double)) == 0, "numbers with a point, bit by bit");
        std::vector<std::vector<std::string>> s = {{}, {"", std::string("a\0b", 3)}, {std::string(5000000, 'x')}}, s2 = {{"old"}};
        round(dir, "lists of lists of texts", s, s2);
        check(s == s2, "lists of lists of texts are the same");
        std::set<uint64_t> n = {9, 1, 5}, n2 = {3};
        round(dir, "a set", n, n2);
        check(n == n2, "the set is the same");
        const char *w = "a_name", *none = nullptr, *w2 = nullptr, *none2 = "x";
        round(dir, "a name", w, w2); round(dir, "no name", none, none2);
        check(w2 && std::string(w2) == "a_name" && w2 == save::literal("a_name") && !none2, "names live on, none stays none");
        std::pair<std::string, bool> p{"q", true}, p2;
        round(dir, "a pair", p, p2);
        check(p == p2, "the pair is the same");
        std::vector<char> empty, full = {1, 2};
        round(dir, "an empty list", empty, full);
        check(full.empty(), "an empty list empties what was there");
    }
    {   // the reads, with everything that can be kept beside them
        const std::string f1 = dir + "/r1.fq", f2 = dir + "/r2.fq";
        std::ofstream o1(f1), o2(f2);
        for (int i = 0; i < 500; ++i) {
            const auto read = [&](std::ofstream& o, int mate) {
                std::string s = dna(rnd, 60 + rnd() % 60), q(s.size(), 'I');
                for (size_t j = 0; j < s.size(); ++j) { if (rnd() % 40 == 0) s[j] = 'N'; q[j] = static_cast<char>(33 + 20 + rnd() % 21); }
                o << "@r" << i << "/" << mate << "\n" << s << "\n+\n" << q << "\n";
            };
            read(o1, 1); read(o2, 2);
        }
        o1.close(); o2.close();
        ::setenv("TESSERACT_TIPS", "1", 1); ::setenv("TESSERACT_WEAK_KMER", "1", 1);
        Library lib; lib.r1 = f1; lib.r2 = f2;
        SequenceStore a, b;
        std::string error;
        check(a.load({lib}, 2, error), "the reads are loaded: " + error);
        a.rememberInput();
        for (size_t r = 0; r < a.size(); r += 3) { a.setBase(r, 5, static_cast<int>(rnd() % 4)); a.maskRange(r, 10, 20); }
        a.sortReplaced();
        round(dir, "the reads", a, b);
        bool same = a.size() == b.size() && a.paired() == b.paired() && a.pairedReads() == b.pairedReads() && a.hasConfidence() == b.hasConfidence() && a.hasSequencedQualities() == b.hasSequencedQualities() &&
                    a.totalBases() == b.totalBases() && a.maxReadLength() == b.maxReadLength();
        std::vector<int8_t> x, y;
        for (size_t r = 0; same && r < a.size(); ++r) {
            a.asSequenced(r, x); b.asSequenced(r, y);
            same = a.decode(r) == b.decode(r) && x == y;
            for (uint32_t j = 0; same && j < a.length(r); ++j) same = a.sequencedBaseAt(r, j) == b.sequencedBaseAt(r, j) && a.sequencedQualityAt(r, j) == b.sequencedQualityAt(r, j) && a.rawBaseAt(r, j) == b.rawBaseAt(r, j);
        }
        check(same && a.size() == 1000, "letters, qualities and the reads as sequenced are the same");
        a.setBase(4, 2, 1); b.setBase(4, 2, 1); a.maskRange(8, 0, 9); b.maskRange(8, 0, 9);
        put(dir + "/a", a); put(dir + "/b", b);
        check(bytesOf(dir + "/a") == bytesOf(dir + "/b"), "and both change alike");
        a.hideOriginals(); b.hideOriginals();                     // --meta: the letters as sequenced are in a file while the ladder runs
        check(a.layOriginals(dir) && !refusal([&] { put(dir + "/a", a); }).empty(), "letters that are in a file: refused, and not written without them");
        a.originalsBack();
        put(dir + "/a", a); put(dir + "/b", b);
        check(bytesOf(dir + "/a") == bytesOf(dir + "/b"), "back in memory they are written as if they had never left it");
        check(a.layOriginals(dir), "laid out again");
        take(dir + "/b", a);
        check(!a.originalsLaid() && a.sequencedQualityAt(5, 7) == b.sequencedQualityAt(5, 7), "what is read from a save point does not ask the file of the run before");
        DeepHold h, h2;
        h.hide(a, {0, 1, 7});
        round(dir, "the hidden reads", h, h2);
        SequenceStore c;
        round(dir, "the reads while some are hidden", a, c);
        h.release(a); h2.release(c);
        check(a.decode(7) == c.decode(7) && a.decode(0) == c.decode(0), "hidden reads come back after a save point as before");
        ::unsetenv("TESSERACT_TIPS"); ::unsetenv("TESSERACT_WEAK_KMER");

        KmerTable t(100), t2, by;                                   // words, and a table that only points at them
        t.shape(21); t.reserve(50);
        std::vector<Kmer> words;
        for (size_t r = 0; r < 40; ++r) { Kmer w; bool fine = true; for (uint32_t j = 30; j < 51; ++j) { const int code = a.baseAt(r, j); fine = fine && code >= 0; w = pushBack(w, code < 0 ? 0 : code, 21); } if (fine) { words.push_back(w); t.put(w, static_cast<uint32_t>(r + 1)); } }
        round(dir, "a table of words", t, t2);
        bool all = t.size() == t2.size() && t.size() > 10;
        for (const Kmer& w : words) all = all && t.get(w) == t2.get(w) && t2.get(w) > 0;
        check(all, "every word has its count");
        KmerTable none, none2 = t;
        round(dir, "an empty table", none, none2);
        check(none2.size() == 0, "an empty table empties what was there");
        by.shape(21, a.packedData(), a.totalBases(), {}, 0);
        check(has(refusal([&] { put(dir + "/a", by); }), "points into the reads"), "a table by reference is not written");
    }
    {   // a graph
        UnitigGraph g, g2;
        for (int i = 0; i < 50; ++i) { Unitig u; u.seq = dna(rnd, 30 + rnd() % 400); u.coverage = 1.0 / (i + 3); u.deleted = i % 7 == 0; u.ends[i % 2].push_back({static_cast<uint32_t>(rnd() % 50), static_cast<uint8_t>(i % 2)}); g.nodes.push_back(u); }
        round(dir, "a graph", g, g2);
        bool same = g2.nodes.size() == 50;
        for (size_t i = 0; same && i < 50; ++i) same = g.nodes[i].seq == g2.nodes[i].seq && g.nodes[i].coverage == g2.nodes[i].coverage && g.nodes[i].deleted == g2.nodes[i].deleted && g.nodes[i].ends[0] == g2.nodes[i].ends[0] && g.nodes[i].ends[1] == g2.nodes[i].ends[1];
        check(same, "the graph is the same");
        AssemblyReport r, r2;
        r.resolve.thetaEstimator = "weighted"; r.iterations.resize(3); r.iterations[1].countHistogram = {1, 2, 3}; r.iterations[2].rounds.resize(2); r.correctionSeconds = 0.1; r.p2.verdict = "x"; r.longest.push_back({"n", {5, 1.5, 2.5, 0}});
        round(dir, "a report", r, r2);
        check(std::string(r2.resolve.thetaEstimator) == "weighted" && r2.iterations[1].countHistogram.size() == 3 && r2.longest[0].second.coverage == 1.5, "the report is the same");
    }

    // ---- a file that is not whole ----
    std::vector<std::string> x = {"one", "two"}, y;
    std::vector<uint64_t> n = {1, 2, 3}, m;
    const auto writeSmall = [&](const std::string& to) {
        save::FileWriter f(to);
        save::write(f, "texts", [&](auto& a) { a.part("x", x); });
        save::write(f, "numbers", [&](auto& a) { a.part("n", n); });
        f.finish();
    };
    const auto readSmall = [&](const std::string& of) {
        save::FileReader f(of);
        save::read(f, "texts", [&](auto& a) { a.part("x", y); });
        save::read(f, "numbers", [&](auto& a) { a.part("n", m); });
    };
    writeSmall(path);
    check(refusal([&] { readSmall(path); }).empty() && x == y && n == m, "a small file is read");
    check(!util::fileExists(path + ".part"), "nothing is left beside it");
    {
        const std::string whole = bytesOf(path), other = dir + "/other";
        size_t taken = 0, silent = 0;
        for (size_t i = 0; i < whole.size(); ++i)
            for (const int bit : {0, 3, 7}) {
                std::string b = whole;
                b[i] = static_cast<char>(b[i] ^ 1 << bit);
                putBytes(other, b);
                const std::string e = refusal([&] { readSmall(other); });
                taken += e.empty();
                silent += e.size() < 20;
            }
        check(taken == 0 && silent == 0, std::to_string(taken) + " of " + std::to_string(3 * whole.size()) + " files with one changed bit were taken");
        for (size_t i = 0; i < whole.size(); ++i) { putBytes(other, whole.substr(0, i)); taken += refusal([&] { readSmall(other); }).empty(); }
        check(taken == 0, std::to_string(taken) + " files that end too early were taken");
        putBytes(other, whole + '\0');
        check(has(refusal([&] { readSmall(other); }), "not whole"), "a byte too many is refused");
        std::string b = whole;
        b[16] = static_cast<char>(save::kFormat + 1);
        putBytes(other, b);
        check(has(refusal([&] { readSmall(other); }), "format " + std::to_string(save::kFormat + 1)), "another format number is named");
        b = whole;
        std::reverse(b.begin() + 8, b.begin() + 16);
        putBytes(other, b);
        check(has(refusal([&] { readSmall(other); }), "another kind of machine"), "another order of bytes is named");
        check(has(refusal([&] { save::FileReader f(path); save::read(f, "numbers", [&](auto& a) { a.part("other_name", m); }); }), "built otherwise"), "a part of another name is refused");
        std::vector<int64_t> wrong;
        check(has(refusal([&] { save::FileReader f(path); save::read(f, "numbers", [&](auto& a) { a.part("n", wrong); }); }), "built otherwise"), "a part of another kind is refused");
        check(has(refusal([&] { save::FileReader f(path); save::read(f, "graph", [&](auto& a) { a.part("n", m); }); }), "no section 'graph'"), "a section that is not there is named");
        check(has(refusal([&] { readSmall(dir + "/nothing"); }), "cannot read"), "no file");
        // Long files: a changed byte anywhere, in the first and in later pieces, in either half of a word.
        std::vector<uint64_t> big(3 << 18), big2;
        for (uint64_t& v : big) v = rnd();
        put(other, big);
        const std::string large = bytesOf(other);
        for (int i = 0; i < 40; ++i) {
            const size_t at = i < 3 ? large.size() - 1 - static_cast<size_t>(i) : rnd() % large.size();
            std::string c = large; c[at] = static_cast<char>(c[at] ^ 1 << i % 8);
            putBytes(other, c);
            taken += refusal([&] { take(other, big2); }).empty();
        }
        std::string c = large; std::swap_ranges(c.begin() + 4096, c.begin() + 4104, c.begin() + 8192);
        putBytes(other, c);
        taken += refusal([&] { take(other, big2); }).empty();
        check(taken == 0, "changes in a long file are seen");
        size_t once = 0;                                              // a byte that comes otherwise the second time, when the content is taken over
        for (const size_t where : {size_t{200}, large.size() / 2, large.size() - 1}) {
            putBytes(other, large);
            once += has(refusal([&] {
                save::FileReader f(other);
                std::fstream change(other, std::ios::in | std::ios::out | std::ios::binary);
                change.seekp(static_cast<std::streamoff>(where)); change.put(static_cast<char>(large[where] ^ 4)); change.close();
                save::read(f, "x", [&](auto& a) { a.part("x", big2); });
            }), "second time");
        }
        check(once == 3, "a byte that is read otherwise the second time is seen: " + std::to_string(once) + " of 3");
    }
    {   // a list that claims to be longer than what is there asks for no memory
        struct Short : save::Bytes {
            uint64_t n = uint64_t{1} << 60; bool given = false;
            void get(void* p, size_t k) override { if (given || k != 8) throw save::Failed("end"); std::memcpy(p, &n, 8); given = true; }
            uint64_t left() const override { return 100; }
        };
        Short bytes;
        save::Archive<save::Does::Read> a(&bytes);
        std::vector<std::vector<int>> v;
        check(has(refusal([&] { a.part("v", v); }), "longer than its section"), "a length that cannot be is refused");
    }

    // ---- a run that is killed, a disk that is full ----
    {
        const std::string there = bytesOf(path), late = dir + "/late";
        size_t whole = 0, half = 0, wrong = 0;
        for (int i = 0; i < 60; ++i) {
            std::remove(late.c_str());
            const pid_t child = ::fork();
            if (child == 0) {
                std::vector<uint64_t> big(size_t{1} << 21, 7);
                put(late, big);
                ::_exit(0);
            }
            timespec wait{0, static_cast<long>(rnd() % 40) * 1000000};
            ::nanosleep(&wait, nullptr);
            ::kill(child, SIGKILL);
            int status = 0;
            ::waitpid(child, &status, 0);
            std::vector<uint64_t> back;
            if (util::fileExists(late)) { if (refusal([&] { take(late, back); }).empty() && back.size() == size_t{1} << 21) ++whole; else ++wrong; }
            else if (util::fileExists(late + ".part")) { ++half; wrong += refusal([&] { take(late + ".part", back); }).empty() && back.size() != size_t{1} << 21; }
        }
        check(wrong == 0, std::to_string(wrong) + " times a killed run left something that looks whole (whole " + std::to_string(whole) + ", half " + std::to_string(half) + ")");
        check(half > 0, "some runs were killed while they wrote");
        std::remove((late + ".part").c_str());

        const pid_t child = ::fork();                                                 // a disk with no room, played by a limit on the size of files
        if (child == 0) {
            std::signal(SIGXFSZ, SIG_IGN);
            const rlimit limit{6 << 20, 6 << 20};
            ::setrlimit(RLIMIT_FSIZE, &limit);
            std::vector<uint64_t> big(size_t{1} << 21, 7);
            const std::string e = refusal([&] { put(path, big); });
            ::_exit(has(e, "cannot write") && !util::fileExists(path + ".part") ? 0 : 1);
        }
        int status = 1;
        ::waitpid(child, &status, 0);
        check(WIFEXITED(status) && WEXITSTATUS(status) == 0, "a full disk is said, and nothing half is left");
        check(bytesOf(path) == there, "an older save point stays as it was");
        check(has(refusal([&] { put(dir + "/no/such/folder", x); }), "cannot write"), "a folder that is not there");
        check(save::roomFor(1 << 20, 0, 10ll << 30) && !save::roomFor(5ull << 30, 0, 5ll << 30) && !save::roomFor(1, 0, 1 << 20) && save::roomFor(5ull << 30, 5000000000ull, -1), "room on the disk");
        check(save::roomFor(4ull << 30, 0, 7ll << 30) && !save::roomFor(4ull << 30, 5000000000ull, 7ll << 30) && !save::roomFor(4ull << 30, 5000000000ull, 10ll << 30) && save::roomFor(4ull << 30, 5000000000ull, 11ll << 30),
              "room for the packed reads of the last steps is left");
        check(save::roomToLeave(4ull << 30, 5000000000ull) >= (2ull << 30) + 5000000000ull / 100 * 95, "how much is left");
        check(save::freeOnDisk(dir) > 0 && save::freeOnDisk(dir + "/no/such") == -1, "the free room is asked");
    }

    {   // who may go on
        const std::string f1 = dir + "/r1.fq", copy = dir + "/copy.fq";
        putBytes(copy, bytesOf(f1));
        save::InputFile a{"-1", f1}, b{"-1", copy}, none{"-1", dir + "/nothing"};
        check(save::fingerprint(a) && save::fingerprint(b) && a.content == b.content && a.size == b.size && !save::fingerprint(none), "a file under another name is the same file");
        for (const size_t at : {size_t{0}, bytesOf(f1).size() / 2, bytesOf(f1).size() - 1}) {
            std::string c = bytesOf(f1);
            c[at] ^= 1;
            putBytes(copy, c);
            check(save::fingerprint(b) && a.content != b.content, "one other letter at " + std::to_string(at));
        }
        std::string large(20 << 20, 'A');
        putBytes(copy, large); save::fingerprint(b); const uint64_t was = b.content;
        for (const size_t at : {size_t{0}, large.size() - 1}) { std::string c = large; c[at] = 'C'; putBytes(copy, c); save::fingerprint(b); check(b.content != was, "a large file: its beginning and its end"); }
        putBytes(copy, ""); check(save::fingerprint(b) && b.size == 0, "an empty file");

        save::Head h, now;
        h.files = now.files = {a}; now.files[0].path = "elsewhere";
        h.options = now.options = {{"-k", "21,33"}, {"--min-link", "2"}};
        h.asked = now.asked = {{"TESSERACT_A", true, "1"}, {"TESSERACT_B", false, ""}};
        check(save::misfits(h, now).empty(), "the same run fits");
        const auto only = [&](const std::function<void(save::Head&)>& change, const std::string& word) {
            save::Head other = now;
            change(other);
            const std::vector<std::string> why = save::misfits(h, other);
            check(why.size() == 1 && has(why[0], word), word + ": " + (why.empty() ? "nothing said" : why[0]));
        };
        only([](save::Head& o) { o.metagenome = true; }, "written by tesseract, and this is metatesseract");
        only([](save::Head& o) { o.files[0].content ^= 1; }, "other reads");
        only([](save::Head& o) { o.files[0].size += 1; }, "other reads");
        only([](save::Head& o) { o.files[0].role = "-s"; }, "other reads");
        only([](save::Head& o) { o.files.push_back(o.files[0]); }, "1 input files, and this run has 2");
        only([](save::Head& o) { o.options[1].second = "3"; }, "--min-link acts before");
        only([](save::Head& o) { o.options.pop_back(); }, "compares other options");
        only([](save::Head& o) { o.asked[0].value = "2"; }, "TESSERACT_A was asked before this point; it was=1 and is now=2");
        only([](save::Head& o) { o.asked[1].set = true; }, "TESSERACT_B");
        only([](save::Head& o) { o.asked[0].set = false; }, "is now not set");
        std::vector<save::Point> points; std::string wrong;
        check(save::parsePoints("all", points, wrong) && points.size() == static_cast<size_t>(save::Point::kPoints), "all points");
        for (const save::Point p : points) { save::Point q; check(save::parsePoint(save::pointName(p), q) && q == p && has(save::pointNames(), save::pointName(p)), "the name of a point"); }
        check(!save::parsePoints("polished,nonsense", points, wrong) && wrong == "nonsense" && !save::parsePoints("", points, wrong), "a name that is none");
        const save::Engine me = save::thisEngine();
        check(save::same(me, me) == (me.sources != "unknown") && me.sources != "unknown", "the engine knows its sources: " + me.sources);
        check(!save::same({"1", "unknown", "c"}, {"1", "unknown", "c"}), "two engines that do not know their sources are not called the same");
    }
    {   // which switches were asked
        env::forgetAsked();
        check(env::asked().empty(), "none asked");
        ::setenv("TESSERACT_TIPS", "1", 1);
        env::integer("TESSERACT_TIPS", 0); env::on("TESSERACT_LEDGER", false); env::isSet("TESSERACT_JOIN_DUMP"); env::text("TESSERACT_MODEL_DIR"); env::real("TESSERACT_MIN_KMER_MASS", 1); env::setVariables();
        const std::vector<std::string> asked = env::asked();
        const auto in = [&](const char* s) { return std::find(asked.begin(), asked.end(), s) != asked.end(); };
        check(asked.size() == 5 && in("TESSERACT_TIPS") && in("TESSERACT_LEDGER") && in("TESSERACT_JOIN_DUMP") && in("TESSERACT_MODEL_DIR") && in("TESSERACT_MIN_KMER_MASS"), "every reader notes what it is asked, set or not");
        ::unsetenv("TESSERACT_TIPS");
    }
    {   // what the program keeps outside of any object
        fired::add(fired::MosaicRim, 3); fired::add(fired::kRules == 0 ? fired::MosaicRim : static_cast<fired::Rule>(fired::kRules - 1), 5);
        util::leftOut("a step", "for a test");
        save::Program p = save::programNow(), q;
        round(dir, "the program's own", p, q);
        fired::add(fired::MosaicRim, 100);
        util::setStepsLeftOut({});
        save::setProgram(q);
        check(fired::count(fired::MosaicRim) == 3 && fired::count(static_cast<fired::Rule>(fired::kRules - 1)) == 5, "how often the rules acted");
        check(util::stepsLeftOut().size() == 1 && util::stepsLeftOut()[0].second == "for a test", "the steps left out");
        util::setMemoryPast({1ll << 45, 0});
        check(util::peakMemoryBytes() == 1ll << 45 && util::processPeakBytes() < 1ll << 45, "the peak is that of all parts of the run");
        util::roomBelowPeak(1);
        check(util::memoryPast().first == 1ll << 45, "and the steps go by it");
        util::setMemoryPast({0, 12345678});
        check(util::memoryPast().first == 12345678, "a first question of the earlier part stays the first");
    }
    std::string rm = "rm -rf '" + dir + "'";
    if (std::system(rm.c_str()) != 0) ++failures;
    std::printf("test_save_point: %d checks, %d failures\n", checks, failures);
    return failures != 0;
}
