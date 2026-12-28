// TESSERACT_COPY_BASES: src/copy_bases.{h,cpp}. The letter of another repeat copy is replaced where fragments tied to
// the unique flank refute it, and nowhere else.
#include <unistd.h>
#include <zlib.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "steady_draws.h"
#include "copy_bases.h"
#include "test_env.h"

using namespace ts;
using namespace ts::copybases;
namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL: %s\n", what.c_str()); }
}

char other(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }
std::string randomSequence(std::mt19937& g, size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[g() % 4];
    return s;
}
std::string turned(std::string s) {
    s.assign(s.rbegin(), s.rend());
    for (char& c : s) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return s;
}
struct Source { std::string text; double depth; };
void simulate(std::mt19937& g, const std::vector<Source>& sources, const std::string& f1, const std::string& f2) {
    gzFile a = gzopen(f1.c_str(), "wb1"), b = gzopen(f2.c_str(), "wb1");
    draws::normal_distribution<double> insert(350, 40);
    const int read = 120;
    for (const Source& s : sources) {
        const size_t n = static_cast<size_t>(s.depth * static_cast<double>(s.text.size()) / (2 * read));
        for (size_t i = 0; i < n; ++i) {
            const size_t d = static_cast<size_t>(std::max(150.0, insert(g))), p = g() % (s.text.size() - d);
            std::string m[2] = {s.text.substr(p, read), turned(s.text.substr(p + d - read, read))};
            for (std::string& x : m) for (char& c : x) if (g() % 500 == 0) c = other(c);
            if (g() % 2) std::swap(m[0], m[1]);
            const std::string q(read, 'I');
            gzprintf(a, "@r\n%s\n+\n%s\n", m[0].c_str(), q.c_str());
            gzprintf(b, "@r\n%s\n+\n%s\n", m[1].c_str(), q.c_str());
        }
    }
    gzclose(a);
    gzclose(b);
}

void testLaw() {
    double sum = 0;
    for (int n = 0; n < 500; ++n) sum += ownCount(n, 20, 8);
    expect(std::fabs(sum - 1) < 1e-6, "the depth law adds up to 1");
    Law law;
    law.shape = 15;
    expect(odds(12, 0, 12, law) > 3 && odds(0, 12, 12, law) < -3, "a letter seen as often as this copy is deep, the other never");
    expect(std::fabs(odds(5, 9, 10, law) + odds(9, 5, 10, law)) < 1e-9 && std::fabs(odds(7, 7, 10, law)) < 1e-9, "both letters are treated alike");
    expect(std::fabs(odds(3, 0, 0.3, law)) < 1 && std::fabs(odds(0, 0, 10, law)) < 1e-9, "where no own fragment is expected, none decides");
    expect(std::isfinite(odds(4000, 1, 60, law)) && std::isfinite(odds(0, 60000, 60, law)), "deep places stay finite");
}

struct Outcome { size_t restored = 0, wrong = 0; Stats stats; };
Outcome compare(const std::vector<std::string>& truth, const std::vector<std::string>& before, const std::vector<std::string>& after) {
    Outcome o;
    for (size_t r = 0; r < truth.size(); ++r) for (size_t i = 0; i < truth[r].size(); ++i) if (before[r][i] != after[r][i]) ++(after[r][i] == truth[r][i] ? o.restored : o.wrong);
    return o;
}

void testRun() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/copy_bases_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string f1 = dir + "/1.fq.gz", f2 = dir + "/2.fq.gz";
    std::mt19937 g(11);
    // Two copies of 900 bases that differ every 100, and two of 3000 that differ at 20 and once more in the middle,
    // farther from any other difference than a fragment reaches.
    std::string genome = randomSequence(g, 100000);
    std::string near = randomSequence(g, 900), nearTwin = near, far = randomSequence(g, 3000), farTwin = far;
    for (size_t p = 50; p < 900; p += 100) nearTwin[p] = other(near[p]);
    for (size_t p : {size_t(20), size_t(1500)}) farTwin[p] = other(far[p]);
    genome.replace(10000, 900, near);
    genome.replace(30000, 900, nearTwin);
    genome.replace(50000, 3000, far);
    genome.replace(75000, 3000, farTwin);
    simulate(g, {{genome, 60}}, f1, f2);
    const std::vector<certainty::Library> files(1, {f1, f2, false}), missing(1, {f1, dir + "/none", false}), single(1, {f1, "", false});
    const std::vector<std::string> truth = {genome.substr(0, 40000), genome.substr(40000)};
    std::vector<Change> changes;

    std::vector<std::string> records = truth;
    Stats s = run(records, files, 3, true, changes);
    expect(records == truth && changes.empty() && s.idle.empty(), "a right text stays");
    expect(s.stands >= 18 && s.open >= 2, "near differences are proven, those out of reach stay open: " + std::to_string(s.stands) + " " + std::to_string(s.open));

    std::vector<std::string> planted = truth;
    for (size_t p : {size_t(10350), size_t(10450), size_t(30750)}) planted[0][p] = p < 20000 ? nearTwin[p - 10000] : near[p - 30000];
    planted[0].replace(35000, 40, std::string(40, 'N'));     // a gap between pieces
    planted[1][50020 - 40000] = farTwin[20];
    planted[1][51500 - 40000] = farTwin[1500];               // nothing ties this one to its flank
    records = planted;
    s = run(records, files, 3, true, changes);
    Outcome o = compare(truth, planted, records);
    // The three between other differences are always proven. The one 20 bases inside its copy stands alone: over 200
    // seeds it was restored in one of five and otherwise left as it was, so only that is asked.
    auto sound = [&](const std::vector<std::string>& got, const Outcome& r, size_t listed) {
        for (size_t p : {size_t(10350), size_t(10450), size_t(30750)}) if (got[0][p] != truth[0][p]) return false;
        return r.wrong == 0 && r.restored == listed && r.restored >= 3 && r.restored <= 4;
    };
    expect(sound(records, o, changes.size()), "the letters in reach are restored: " + std::to_string(o.restored) + ", wrong " + std::to_string(o.wrong));
    expect(records[1][51500 - 40000] == farTwin[1500], "the one out of reach stays as it was");
    expect(records[0].substr(35000, 40) == std::string(40, 'N') && records[0].size() == truth[0].size(), "gaps and lengths stay");
    for (const Change& c : changes) expect(planted[c.record][c.position] == c.from && records[c.record][c.position] == c.to, "the list names the change");

    std::vector<std::string> audit = planted, one = planted;
    std::vector<Change> listed;
    run(audit, files, 3, false, listed);
    expect(audit == planted && listed.size() == changes.size(), "audit lists and does not write");
    run(one, files, 1, true, listed);
    expect(one == records, "one thread = three threads");
    for (const size_t room : {size_t(1), size_t(20000)}) {   // a turn for each piece, and for some of them
        std::vector<std::string> parts = planted;
        copybases::holdPlacements(room);
        const Stats turns = run(parts, files, 3, true, listed);
        copybases::holdPlacements(0);
        bool same = parts == records && listed.size() == changes.size() && turns.stands == s.stands && turns.open == s.open && turns.refuted == s.refuted && turns.clashes == s.clashes;
        for (size_t i = 0; same && i < listed.size(); ++i) same = listed[i].position == changes[i].position && listed[i].why.odds == changes[i].why.odds && listed[i].why.home == changes[i].why.home && listed[i].why.away == changes[i].why.away;
        expect(same, "the placements held in parts = held at once");
    }

    // The same reads in every form the loader takes: a blank line between records, FASTA on one line and on lines of
    // different lengths, lower case.
    std::vector<std::string> pair[2];
    for (int m = 0; m < 2; ++m) {
        gzFile in = gzopen((m ? f2 : f1).c_str(), "rb");
        char line[4096];
        for (size_t i = 0; gzgets(in, line, sizeof(line)); ++i) if (i % 4 == 1) pair[m].push_back(std::string(line, 120));
        gzclose(in);
    }
    for (const char* form : {"blank line", "FASTA", "FASTA in lines", "lower case"}) {
        const std::string what = form, g1 = dir + "/form_1", g2 = dir + "/form_2";
        for (int m = 0; m < 2; ++m) {
            std::FILE* out = std::fopen((m ? g2 : g1).c_str(), "w");
            for (size_t i = 0; i < pair[m].size(); ++i) {
                std::string x = pair[m][i];
                if (what == "lower case") for (char& c : x) c = static_cast<char>(c + 32);
                if (what == "FASTA") std::fprintf(out, ">r\n%s\n", x.c_str());
                else if (what == "FASTA in lines") std::fprintf(out, ">r\n%s\n%s\n", x.substr(0, 1 + i % 119).c_str(), x.substr(1 + i % 119).c_str());
                else std::fprintf(out, "@r\n%s\n+\n%s\n%s", x.c_str(), std::string(x.size(), 'I').c_str(), what == "blank line" && i == 9 ? "\n" : "");
            }
            std::fclose(out);
        }
        std::vector<std::string> again = planted;
        const Stats q = run(again, {{g1, g2, false}}, 3, true, listed);
        expect(q.pairs == s.pairs && again == records, "the same reads, " + what + ": " + std::to_string(q.pairs) + " of " + std::to_string(s.pairs) + " pairs");
        // And from memory, as the assembler hands them over; a form that is not held is read from the file.
        std::vector<certainty::Library> kept{{g1, g2, false}};
        certainty::hold(kept);
        again = planted;
        const Stats h = run(again, kept, 3, true, listed);
        expect((kept[0].held != nullptr) == (what == "lower case") && h.pairs == s.pairs && again == records, "the same reads held, " + what + ": " + std::to_string(h.pairs) + " of " + std::to_string(s.pairs) + " pairs");
        std::remove(g1.c_str());
        std::remove(g2.c_str());
    }

    {   // Held reads are capitals; the qualities, letters of the alphabet too, stay as they are.
        const std::string g1 = dir + "/case_1", g2 = dir + "/case_2";
        for (const std::string& x : {g1, g2}) { std::FILE* out = std::fopen(x.c_str(), "w"); std::fputs("@r\nacgtNnACgu\n+\nabcxyzABC!\n", out); std::fclose(out); }
        const auto kept = certainty::HeldPairs::read(g1, g2, 1 << 20);
        size_t good = 0;
        if (kept) kept->each(0, 1, [&](size_t, const char* text, size_t n) { good += std::string(text, 2 * n + 1) == "ACGTNNACGU\nabcxyzABC!"; });
        expect(good == 2, "held letters are capitals, the qualities stay");
        std::remove(g1.c_str());
        std::remove(g2.c_str());
    }

    // The same with other reads.
    for (unsigned seed = 1; seed <= 4; ++seed) {
        std::mt19937 h(seed);
        simulate(h, {{genome, 60}}, f1, f2);
        std::vector<std::string> again = planted, right = truth;
        std::vector<Change> found, none;
        run(again, files, 3, true, found);
        run(right, files, 3, true, none);
        const Outcome r = compare(truth, planted, again);
        expect(sound(again, r, found.size()) && right == truth && none.empty(), "other reads, seed " + std::to_string(seed) + ": restored " + std::to_string(r.restored) + ", wrong " + std::to_string(r.wrong));
    }

    // Two strains on one flank: both letters are tied to it, so neither is wrong.
    std::string strain = genome;
    for (size_t p : {size_t(5000), size_t(5150), size_t(10250), size_t(62000)}) strain[p] = other(strain[p]);
    for (const double share : {0.2, 0.5, 0.8}) {
        simulate(g, {{genome, 60 * share}, {strain, 60 * (1 - share)}}, f1, f2);
        records = truth;
        run(records, files, 3, true, changes);
        expect(records == truth, "a mixture is left alone, share " + std::to_string(share));
    }
    // The own copy has no reads where the copies differ; all that is heard there belongs to the other one.
    {
        std::string gone = genome;
        simulate(g, {{gone.substr(0, 10200), 60}, {gone.substr(10700), 60}}, f1, f2);
        records = truth;
        run(records, files, 3, true, changes);
        expect(records == truth, "missing reads are not a refutation");
    }
    simulate(g, {{genome, 3}}, f1, f2);
    records = planted;
    expect(!run(records, files, 2, true, changes).idle.empty() && records == planted && changes.empty(), "a thin library: nothing judged");
    expect(!run(records, missing, 2, true, changes).idle.empty() && records == planted, "unreadable input: nothing judged");
    expect(!run(records, single, 2, true, changes).idle.empty() && records == planted, "single reads: nothing judged");
    std::remove(f1.c_str());
    std::remove(f2.c_str());
    std::remove(dir.c_str());
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    expect(mode() == 0, "off by default");
    setenv("TESSERACT_COPY_BASES", "1", 1);
    expect(mode() == 1, "1 = act");
    unsetenv("TESSERACT_COPY_BASES");
    testLaw();
    testRun();
    std::printf("copy_bases: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
