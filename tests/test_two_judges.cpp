// Two judges, one answer. leanJudge() (base_certainty.cpp, for --meta) and plain::judgeRecords() (judge_plain.h, for one genome) have to say the same of every
// letter: a rule that is changed in one of them has to be changed in the other, and this test notices when it was not. Random small samples go through every door of the
// judge (run, writeBetter, learn, lookAgain), each once with TESSERACT_LEAN = 0 and once with 1, with other threads and other room for the calls, and every field of
// what comes out is compared: rows, numbers of the report, calibration, trust, the chance of every letter.
// Of nine faults planted in the old judge 400 samples noticed eight. Not noticed: the limit above which the reads of a place count as foreign, 1 % higher
// (depthLimit): it is a whole number of reads, and few samples have a place just there. Whoever changes it has to look at both judges himself.
//     test_two_judges [first case] [how many]          TWO_JUDGES_TELL=1: all fields as text, to find the first that differs
#include "base_certainty.h"
#include "test_env.h"
#include "util.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <unistd.h>

using namespace ts;
using namespace ts::certainty;

namespace {
uint64_t H = 0;
bool dumping = false;
std::string dir;
template <class T> void put(T x) { unsigned char b[sizeof(T)]; std::memcpy(b, &x, sizeof(T)); for (unsigned char c : b) { H ^= c; H *= 1099511628211ULL; } }
void put(const std::string& s) { for (char c : s) put(c); put<uint64_t>(s.size()); }
void sitesOut(const char* what, const std::vector<Site>& v) {
    put<uint64_t>(v.size());
    for (const Site& s : v) {
        put<uint64_t>(s.record); put<uint64_t>(s.position); put(s.written); put(s.best); put<int>(static_cast<int>(s.action)); put<double>(s.wrong);
        put<uint32_t>(s.fragments); put<uint32_t>(s.forWritten); put<uint32_t>(s.forBest); put<uint32_t>(s.agree); put<bool>(s.firm); put<bool>(s.replaced); put<bool>(s.contradicted);
        for (uint8_t o : s.others) put(o);
        put<bool>(s.kept); put<bool>(s.closed); put<bool>(s.settled); put<bool>(s.bothReal); put<bool>(s.placeholder);
        put<bool>(s.offReads); put<bool>(s.oneMolecule); for (float c : s.chance) put(c); put<bool>(s.single); put<bool>(s.again); put(s.weak); put(s.otherGenome); put(s.gene); put(s.byReads); put(s.readOdds); put(s.geneOdds);
        if (dumping) std::printf("  %s %zu:%zu %c %c act=%d wrong=%.17g n=%u w=%u b=%u agree=%u firm=%d repl=%d contra=%d others=%d,%d,%d,%d set=%d both=%d place=%d single=%d again=%d weak=%d chance=%.9g,%.9g,%.9g,%.9g\n", what, size_t(s.record), size_t(s.position), s.written, s.best, int(s.action), double(s.wrong),
            s.fragments, s.forWritten, s.forBest, s.agree, int(s.firm), int(s.replaced), int(s.contradicted), s.others[0], s.others[1], s.others[2], s.others[3], int(s.settled), int(s.bothReal), int(s.placeholder), int(s.single), int(s.again), int(s.weak), s.chance[0], s.chance[1], s.chance[2], s.chance[3]);
    }
}
void calOut(const Calibration& c) {
    put(c.molecule); put(c.strandSite); put(c.second); put(c.weakSite); put(c.divergence); put<int>(c.window); put<bool>(c.usable);
    for (double e : c.error) put(e);
    for (double e : c.level) put(e);
}
// some: only what does not count the listed sites
void statsOut(const Stats& s, bool some = false) {
    for (size_t x : {s.pairs, s.placed, s.rescued, s.ambiguous, s.columns, s.judged, s.unseen, s.noLetter, s.foreign, s.contestedColumns, s.loneColumns}) put<uint64_t>(x);
    if (!some) { for (size_t x : {s.masked, s.doubtful, s.mixed, s.settled, s.bothReal, s.replaced}) put<uint64_t>(x); put(s.expectedWrong); }
    for (double x : {s.lone, s.learned, s.contestedWrong, s.loneWrong}) put(x);
    put<int>(s.insertLow); put<int>(s.insertHigh);
    calOut(s.calibration);
    for (double e : s.differing) put(e);
    for (double e : s.origin.share) put(e);
    for (const auto& b : s.trust.by) for (const auto& x : b) { put(x.known); put(x.here); put(x.elsewhere); put(x.columns); }
    for (double e : s.trust.favour) put(e);
    for (uint64_t e : s.trust.chosen) put(e);
    put(s.idle);
    if (dumping) std::printf("  stats lone=%.17g wrong=%.17g left=%.17g judged=%zu masked=%zu doubtful=%zu mixed=%zu unseen=%zu nol=%zu foreign=%zu settled=%zu loneCols=%zu contested=%zu lw=%.17g cal=%.17g,%.17g,%.17g,%.17g idle=%s\n", s.lone, s.contestedWrong, s.expectedWrong, s.judged, s.masked, s.doubtful, s.mixed, s.unseen, s.noLetter, s.foreign, s.settled, s.loneColumns, s.contestedColumns, s.loneWrong, s.calibration.molecule, s.calibration.strandSite, s.calibration.second, s.calibration.weakSite, s.idle.c_str());
}
void wrongOut(const std::vector<std::vector<float>>& w) {
    put<uint64_t>(w.size());
    for (const auto& v : w) { put<uint64_t>(v.size()); for (float x : v) put(x); if (dumping) { std::printf("  wrong"); for (float x : v) std::printf(" %.9g", double(x)); std::printf("\n"); } }
}

struct Rng { std::mt19937_64 g; explicit Rng(uint64_t s) : g(s) {} size_t below(size_t n) { return n ? g() % n : 0; } bool one(size_t n) { return below(n) == 0; } double u() { return double(g() >> 11) / 9007199254740992.0; } };
char comp(char c) { switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a'; default: return c; } }
std::string rc(const std::string& s) { std::string t(s.rbegin(), s.rend()); for (char& c : t) c = comp(c); return t; }

constexpr uint64_t kCases = 400, kDeep = 3;                   // about a minute

// One case before the judge that TESSERACT_LEAN names: the hash of all that it says. deep: a small plasmid with 70,000 to 130,000 reads on it, half of the time from one strand only.
uint64_t ask(uint64_t seed, bool lean, bool deep, size_t& turns) {
    const char* names[] = {"TESSERACT_THIN_LETTERS", "TESSERACT_BEST_LETTER", "TESSERACT_LETTER_TRUST", "TESSERACT_LONE_JUDGED", "TESSERACT_SMALL_LETTERS", "TESSERACT_LOCAL_FLOOR"};
    Rng r(seed * 7919 + 13), w(seed * 104729 + (lean ? 17 : 0));      // w: how the question is asked, and not which
    H = 1469598103934665603ULL;
    turns = 0;
    // ---- rules
    for (const char* n : names) ::unsetenv(n);
    std::string rules;
    const auto set = [&](const char* n, const std::string& v) { ::setenv(n, v.c_str(), 1); rules += std::string(n + 10) + "=" + v + " "; };
    switch (r.below(6)) {
        case 0: case 1: set(names[0], "1"); set(names[1], "1"); set(names[2], "1"); set(names[3], "1"); set(names[4], std::to_string(r.one(5) ? r.below(3) : 2)); break;      // --meta
        case 2: case 3: set(names[3], "1"); set(names[4], std::to_string(r.one(3) ? r.below(3) : 2)); break;                                     // isolates
        default: for (int k = 0; k < 4; ++k) if (r.one(2)) set(names[k], r.one(5) ? "0" : "1"); if (r.one(2)) set(names[4], std::to_string(r.below(3))); if (r.one(4)) set(names[5], "1");
    }
    // ---- the genomes and the records that were made of them
    std::vector<std::string> genome;
    const size_t nG = 1 + r.below(5);
    for (size_t c = 0; c < nG; ++c) {
        const size_t L = r.one(6) ? r.below(120) : 200 + r.below(2600);
        std::string s;
        for (size_t i = 0; i < L; ++i) s += "ACGT"[r.below(4)];
        genome.push_back(s);
    }
    if (genome.size() > 1 && r.one(2)) {            // a repeat, with a few letters that differ
        const size_t a = r.below(genome.size()), b = r.below(genome.size());
        if (genome[a].size() > 400 && genome[b].size() > 400) {
            const size_t n = 60 + r.below(300), x = r.below(genome[a].size() - n), y = r.below(genome[b].size() - n);
            std::string part = genome[a].substr(x, n);
            for (char& c : part) if (r.one(60)) c = "ACGT"[r.below(4)];
            if (r.one(2)) part = rc(part);
            genome[b].replace(y, n, part);
        }
    }
    if (r.one(3)) { genome.push_back(genome[0]); for (char& c : genome.back()) if (r.one(80)) c = "ACGT"[r.below(4)]; }      // a close strain
    if (deep) genome[0].resize(std::min<size_t>(genome[0].size(), 400));                                                        // more reads than 16 bits count, over few letters
    while (deep && genome[0].size() < 300) genome[0] += "ACGT"[r.below(4)];
    std::vector<std::string> records = genome;
    if (genome.size() > 1 && r.one(3)) records.pop_back();                                                                      // that no record holds
    const double off = r.one(3) ? 0 : 1.0 / double(20 + r.below(600));
    for (std::string& s : records) {
        for (char& c : s) if (r.u() < off) c = "ACGT"[r.below(4)];
        if (r.one(4) && s.size() > 50) { const size_t n = 1 + r.below(30), x = r.below(s.size() - n); s.replace(x, n, n, 'N'); }
        if (r.one(8) && s.size() > 50) for (int k = 0; k < 5; ++k) { char& c = s[r.below(s.size())]; c = static_cast<char>(std::tolower(c)); }
        if (r.one(6)) s = rc(s);
        if (r.one(10) && s.size() > 300) s = s.substr(r.below(100));
    }
    if (r.one(8)) records.insert(records.begin() + static_cast<long>(r.below(records.size() + 1)), std::string());
    if (r.one(12)) records.push_back("");
    // ---- the reads
    const size_t letters = [&] { size_t n = 0; for (const auto& s : genome) n += s.size(); return n; }();
    const int kindOfDepth = static_cast<int>(r.below(6));
    const double depth = kindOfDepth == 0 ? 1.2 + r.u() : kindOfDepth == 1 ? 3 : kindOfDepth == 2 ? 8 : kindOfDepth == 3 ? 20 : kindOfDepth == 4 ? 5 + 60 * r.u() : 2 + 4 * r.u();
    const bool paired = deep ? r.one(2) : !r.one(4), interleaved = paired && r.one(6);
    const size_t least = 25 + r.below(120), more = r.one(4) ? 500 : 60;
    const int qualities = static_cast<int>(r.below(7));
    const double error = r.one(4) ? 0.05 : 0.005, dup = r.one(3) ? 0.3 : 0.02, nRate = r.one(3) ? 0.02 : 0;
    const size_t libraries = r.one(5) ? 2 : 1;
    std::vector<Library> libs;
    const size_t wantLetters = deep ? static_cast<size_t>((70000 + double(r.below(60000))) * double(genome[0].size())) : static_cast<size_t>(depth * double(letters)) + 3000;
    const bool oneStrand = deep && (!paired || r.one(2));
    std::vector<double> share(genome.size());                                                                          // of the genomes: some deep, some thin
    double all = 0;
    for (size_t c = 0; c < genome.size(); ++c) if (deep) all += share[c] = c == 0 ? 0.999 : genome[c].size() == genome[0].size() ? 0.4 : 0.001; else { share[c] = (r.one(3) ? 0.1 : r.one(6) ? 12 : 1.0) * double(genome[c].size()); all += share[c]; }
    const size_t hot = r.one(4) ? r.below(genome.size()) : SIZE_MAX;                                                    // one place with very many reads
    for (size_t l = 0; l < libraries; ++l) {
        const std::string base = dir + "/" + std::to_string(l);
        std::string one, two;
        size_t made = 0, id = 0;
        std::vector<std::pair<std::string, std::string>> before;
        const auto spoil = [&](std::string s) {
            std::string q(s.size(), 'I');
            const double bad = r.one(6) ? 0.4 : 0.05;
            for (size_t i = 0; i < s.size(); ++i) {
                int v = 40;
                switch (qualities) {
                    case 0: v = 40; break;
                    case 1: v = r.u() < bad ? 2 + int(r.below(20)) : 37; break;
                    case 2: v = int(r.below(94)); break;                     // '!' .. '~'
                    case 3: v = r.one(2) ? 93 : 0; break;
                    case 4: v = int(r.below(42)); break;
                    case 5: v = r.u() < bad ? 2 : r.one(3) ? 11 : 25; break;
                    default: v = int(r.below(4)) * 12; break;
                }
                q[i] = static_cast<char>(33 + v);
                if (qualities == 3 && r.one(40)) q[i] = static_cast<char>(r.one(2) ? 127 : r.one(2) ? 200 : 31);      // no such quality
                const double e = qualities == 2 || qualities == 3 ? error : std::max(error, std::pow(10.0, -v / 10.0));
                if (r.u() < e) s[i] = "ACGT"[r.below(4)];
                if (r.u() < nRate) s[i] = 'N';
                if (nRate > 0 && r.one(200)) s[i] = static_cast<char>(std::tolower(s[i]));
            }
            if (r.one(300)) { q.assign(q.size(), 'I'); std::fill(s.begin(), s.end(), 'N'); }
            return std::make_pair(s, q);
        };
        const auto write = [&](std::string& to, const std::pair<std::string, std::string>& x) { to += "@r" + std::to_string(id) + "\n" + x.first + "\n+\n" + x.second + "\n"; };
        while (made < wantLetters / libraries && id < (deep ? 4000000u : 60000u)) {
            double at = r.u() * all;
            size_t c = 0;
            while (c + 1 < share.size() && at > share[c]) at -= share[c++];
            if (hot != SIZE_MAX && r.one(3)) c = hot;
            const std::string& g = genome[c];
            if (g.size() < 30) { ++made; continue; }
            const size_t insert = std::min(g.size(), 100 + r.below(400));
            const size_t from = c == hot && r.one(2) ? (g.size() - insert) / 2 : r.below(g.size() - insert + 1);
            std::string piece = g.substr(from, insert);
            if (!oneStrand && r.one(2)) piece = rc(piece);
            const size_t n1 = std::min(piece.size(), least + r.below(more)), n2 = std::min(piece.size(), least + r.below(more));
            std::string a = piece.substr(0, n1), b = rc(piece).substr(0, n2);
            if (r.one(50)) { a = ""; for (size_t i = 0; i < n1; ++i) a += "ACGT"[r.below(4)]; }                            // foreign
            if (r.one(60) && a.size() > 40) a = a.substr(0, a.size() / 2) + rc(a.substr(0, a.size() / 3));                  // chimeric
            for (size_t copies = r.u() < dup ? 2 + r.below(4) : 1; copies > 0; --copies) {
                write(one, spoil(a));
                if (paired) write(interleaved ? one : two, spoil(b));
                made += n1 + (paired ? n2 : 0);
                ++id;
            }
        }
        for (int m = 0; m < (paired && !interleaved ? 2 : 1); ++m) { std::FILE* f = std::fopen((base + (m ? "_2.fq" : "_1.fq")).c_str(), "wb"); const std::string& t = m ? two : one; if (std::fwrite(t.data(), 1, t.size(), f) != t.size()) return 9; std::fclose(f); }
        libs.push_back(Library{base + "_1.fq", paired && !interleaved ? base + "_2.fq" : "", interleaved});
    }
    if (r.one(3) && qualities != 3) hold(libs);
    // ---- how
    const int threads = 1 + static_cast<int>(w.below(4));
    const size_t room = w.one(4) ? 0 : w.one(3) ? 1 : size_t{1} << (8 + w.below(14));
    holdCalls(deep && room ? size_t{1} << (24 + w.below(5)) : room);                                                             // of a deep sample every turn takes long
    const size_t what = r.below(9);
    std::vector<Site> guessed;
    for (size_t c = 0; c < records.size(); ++c) for (size_t p = 0; p < records[c].size(); ++p) if (r.one(60) || (p > 100 && p < 110 && r.one(2))) {
        Site s; s.record = c; s.position = p; s.written = records[c][p]; s.best = r.one(2) ? 'N' : 'C'; s.placeholder = r.one(2); s.action = Action::Mask; guessed.push_back(s);
    }
    if (r.one(9)) { Site s; s.record = records.size() + 3; s.best = 'N'; guessed.push_back(s); }
    std::vector<Stretch> some;
    for (size_t n = r.below(6); n > 0 && !records.empty(); --n) { const size_t c = r.below(records.size()), L = records[c].size(); if (!L) continue; const size_t a = r.below(L); some.push_back({c, a, std::min(L, a + r.below(r.one(2) ? 100 : 2000))}); }
    const auto note = [&](const Stats& s, const std::vector<Site>&) { turns = std::max(turns, s.turns); };
    std::vector<Site> sites, better;
    std::vector<std::vector<float>> wrong;
    if (what <= 1) {
        const Stats st = run(records, libs, threads, r.one(5) ? 2 : 1, sites, r.one(3) ? nullptr : &wrong, nullptr, r.one(3) ? nullptr : &better);
        statsOut(st); sitesOut("site", sites); sitesOut("better", better); wrongOut(wrong); note(st, sites);
    } else if (what == 2) {
        Judgement last;
        const size_t n = writeBetter(records, libs, threads, r.one(4) ? nullptr : &last, r.one(2));
        put<uint64_t>(n); for (const auto& s : records) put(s);
        if (dumping) std::printf("  written %zu\n", n);
        statsOut(last.stats); sitesOut("site", last.sites); wrongOut(last.wrong); note(last.stats, last.sites);
        if (r.one(2) && last.made) {                                       // as the later steps: with the trust of the first
            holdTrust(last.stats.trust);
            const std::vector<Site> held = heldPlaces(last.sites);
            const Stats st = run(records, libs, threads, 1, sites, r.one(2) ? &wrong : nullptr, nullptr, r.one(2) ? &better : nullptr, r.one(2) ? &held : &guessed, r.one(2));
            statsOut(st); sitesOut("again", sites); sitesOut("better", better); wrongOut(wrong); note(st, sites);
            holdTrust(Trust());
        }
    } else if (what == 3 || what == 4) {
        const Stats st = run(records, libs, threads, 1, sites, r.one(2) ? &wrong : nullptr, nullptr, r.one(2) ? &better : nullptr, &guessed, r.one(2));
        statsOut(st); sitesOut("site", sites); sitesOut("better", better); wrongOut(wrong); note(st, sites);
    } else if (what == 5) {
        const Placer placer(records, threads);
        const bool g = r.one(2), t = g && r.one(2);
        const Stats st = run(records, libs, threads, 1, sites, r.one(2) ? &wrong : nullptr, t ? nullptr : &placer, &better, g ? &guessed : nullptr, t);
        statsOut(st); sitesOut("site", sites); sitesOut("better", better); wrongOut(wrong); note(st, sites);
        calOut(learn(records, libs, threads));
    } else if (what == 6) {
        const Stats st = run(records, libs, threads, 1, sites);
        statsOut(st); sitesOut("site", sites); note(st, sites);
        std::vector<WeakLetter> weak;
        for (size_t c = 0; c < records.size(); ++c) for (size_t p = 0; p < records[c].size(); ++p) if (r.one(90)) weak.push_back({c, p, r.one(3) ? 'e' : 'b'});
        const SecondLook n = lookAgain(sites, records, libs, threads, weak, some);
        for (size_t x : {n.small, n.open, n.changed, n.filled, n.two, n.weak, n.weakChanged}) put<uint64_t>(x);
        statsOut(n.stats); sitesOut("looked", sites);
        for (const Witness& y : n.seen) { put(y.wrong); put(y.fragments); put(y.forWritten); put(y.forBest); put(y.best); if (dumping) std::printf("  seen %.9g %d %d %d %d\n", double(y.wrong), y.fragments, y.forWritten, y.forBest, y.best); }
        note(n.stats, sites);
    } else {                                                                // rows of some places only
        const bool g = r.one(2), t = g && r.one(2), wr = r.one(2);
        Stats st;
        if (lean) {
            const std::vector<Site> held = guessedPlaces(guessed);
            st = run(records, libs, threads, 1, sites, wr ? &wrong : nullptr, nullptr, nullptr, g ? &held : nullptr, t, &some);
        } else {                                                            // it has the rows of all places
            std::vector<Site> every;
            st = run(records, libs, threads, 1, every, wr ? &wrong : nullptr, nullptr, nullptr, g ? &guessed : nullptr, t);
            for (const Site& s : every) if (std::any_of(some.begin(), some.end(), [&](const Stretch& x) { return s.record == x.record && s.position >= x.from && s.position < x.to; })) sites.push_back(s);
        }
        statsOut(st, true); sitesOut("some", sites); wrongOut(wrong); note(st, sites);
    }
    holdCalls(0);
    for (size_t l = 0; l < libraries; ++l) for (const char* e : {"_1.fq", "_2.fq"}) std::remove((dir + "/" + std::to_string(l) + e).c_str());
    return H;
}
}  // namespace

int main(int argc, char** argv) {
    testenv::clearTesseractEnv();
    util::keepLittleFreed();
    const uint64_t first = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 1, count = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : kCases;
    dumping = std::getenv("TWO_JUDGES_TELL") != nullptr;
    const char* tmp = std::getenv("TMPDIR");
    dir = std::string(tmp && *tmp ? tmp : "/tmp") + "/two_judges_XXXXXX";
    if (!mkdtemp(&dir[0])) { std::printf("FAIL temporary directory\n"); return 1; }
    if (!std::freopen("/dev/null", "w", stderr)) return 1;
    size_t failures = 0, inTurns = 0, turns = 0;                 // turns: only the judge for --meta tells them
    const auto both = [&](uint64_t seed, bool deep) {
        uint64_t said[2];
        for (const int lean : {0, 1}) {
            ::setenv("TESSERACT_LEAN", lean ? "1" : "0", 1);
            if (dumping) std::printf("case %llu, TESSERACT_LEAN=%d\n", static_cast<unsigned long long>(seed), lean);
            said[lean] = ask(seed, lean != 0, deep, turns);
            inTurns += turns > 1;
        }
        if (said[0] == said[1]) return;
        ++failures;
        std::printf("FAIL case %llu%s: the two judges do not say the same\n", static_cast<unsigned long long>(seed), deep ? " (many reads)" : "");
    };
    for (uint64_t seed = first; seed < first + count; ++seed) both(seed, false);
    if (argc <= 1) for (uint64_t seed = 1; seed <= kDeep; ++seed) both(seed, true);
    ::rmdir(dir.c_str());
    if (argc <= 1 && inTurns < kCases / 20) { ++failures; std::printf("FAIL hardly a case in several turns: %zu\n", inTurns); }
    std::printf("%s: %llu samples before both judges, %zu of them in several turns, %zu failures\n", failures ? "FAILED" : "ALL PASSED",
                static_cast<unsigned long long>(count + (argc <= 1 ? kDeep : 0)), inTurns, failures);
    return failures ? 1 : 0;
}
