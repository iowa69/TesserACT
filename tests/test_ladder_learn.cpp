// LADDER (TESSERACT_LADDER_LEARN): carried junctions the gate would withhold, judged by the reads as sequenced
// (src/ladder_learn.{h,cpp}, carry_gate.h).
//
// 1. junctionLogOdds(): exact values, and each reason to refuse.
//    Who testifies: a molecule once, however often it was copied, by a read that itself shows both sides of W.
// 2. The error model: what a failing read or a two-colour G hides from single qualities.
// 3. A simulated library (failing read ends with G, chimeric molecules): the model from known joins and splices; true
//    junctions are kept, junctions of two loci at 0.3, 1, 10 and 100 times the depth, of neighbouring copies, across a
//    deleted stretch, over a stretch hard to read and from one chimeric molecule are not; both strands and any number of threads say the same.
// 4. Thin data, no qualities: nothing is kept, the gate decides as before. The gate with and without a judge.
#include "steady_draws.h"
#include "ladder_learn.h"

#include <algorithm>
#include <cmath>

#include "carry_gate.h"
#include "counter.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;
using namespace ts::ladder;

namespace {

Model hand() {
    Model m;
    m.ready = true;
    m.eta = 0.01;
    m.stray = 0.01;
    m.chance = 0.001;
    m.accident = 0.01;
    m.repeatShare = 0.04;
    m.repeatRate = 0.3;
    m.crossing = 1.5;
    return m;
}
Evidence seen(uint32_t agree, uint32_t contra, uint32_t straddle, uint32_t copy = 0, uint32_t fragments = 20) {
    Evidence e;
    e.agree = agree; e.contra = contra; e.straddle = straddle; e.otherCopy = copy; e.fragments = fragments;
    return e;
}

struct Library {
    std::mt19937 rng{7};
    std::vector<std::array<std::string, 4>> reads;   // r1, q1, r2, q2
    double uniform() { return draws::uniform_real_distribution<double>(0, 1)(rng); }
    // One end of a molecule: Q37 with 1 error in 2000; a quarter of the reads fail towards the end, Q12 with 1 in 6 wrong, mostly G.
    std::pair<std::string, std::string> end(const std::string& molecule, size_t length) {
        std::string s = molecule.substr(0, length), q(s.size(), static_cast<char>(33 + 37));
        const size_t fails = uniform() < 0.25 ? static_cast<size_t>(uniform() * static_cast<double>(s.size())) : s.size();
        for (size_t p = 0; p < s.size(); ++p) {
            const bool bad = p >= fails && uniform() < 0.7;
            if (bad) q[p] = 33 + 12;
            if (uniform() < (bad ? 0.17 : 0.0005)) s[p] = bad && uniform() < 0.8 ? 'G' : "ACGT"[rng() % 4];
        }
        return {s, q};
    }
    void molecule(const std::string& m, size_t length = 150) {
        const bool flip = uniform() < 0.5;
        const auto a = end(flip ? rc(m) : m, length), b = end(flip ? m : rc(m), length);
        reads.push_back({a.first, a.second, b.first, b.second});
    }
    void sequence(const std::string& s, double depth) {
        const size_t n = static_cast<size_t>(std::lround(depth * static_cast<double>(s.size()) / 300));
        for (size_t i = 0; i < n; ++i) {
            const size_t insert = static_cast<size_t>(std::max(160.0, draws::normal_distribution<double>(380, 50)(rng)));
            if (s.size() <= insert) continue;
            const size_t at = rng() % (s.size() - insert);
            std::string m = s.substr(at, insert);
            if (uniform() < 0.004) m = m.substr(0, insert / 2) + s.substr(rng() % (s.size() - insert), insert / 2);   // a chimeric molecule
            molecule(m);
        }
    }
    ts::SequenceStore load(bool qualities = true) const {
        static int serial = 0;
        const auto dir = std::filesystem::temp_directory_path() / ("tesseract-ladder-" + std::to_string(getpid()) + "-" + std::to_string(serial++));
        std::filesystem::create_directories(dir);
        {
            std::ofstream a(dir / "1"), b(dir / "2");
            for (size_t i = 0; i < reads.size(); ++i) {
                const auto& r = reads[i];
                if (qualities) a << "@" << i << "\n" << r[0] << "\n+\n" << r[1] << "\n", b << "@" << i << "\n" << r[2] << "\n+\n" << r[3] << "\n";
                else a << ">" << i << "\n" << r[0] << "\n", b << ">" << i << "\n" << r[2] << "\n";
            }
        }
        ts::SequenceStore st;
        ts::Library lib;
        lib.r1 = (dir / "1").string();
        lib.r2 = (dir / "2").string();
        std::string error;
        if (!st.load({lib}, 1, error)) { std::fprintf(stderr, "load: %s\n", error.c_str()); std::exit(2); }
        std::filesystem::remove_all(dir);
        return st;
    }
};

std::string mutate(std::string s, double rate, unsigned seed) {
    std::mt19937 rng(seed);
    for (char& c : s) if (draws::uniform_real_distribution<double>(0, 1)(rng) < rate) c = c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A';
    return s;
}
// `left` + word + `right`: a junction over the word, with 150 bases on either side.
Junction over(const std::string& left, const std::string& word, const std::string& right) {
    const std::string l = left.substr(left.size() - 150), r = right.substr(0, 150);
    return {l + word + r, l.size(), l.size() + word.size()};
}
bool same(const Evidence& a, const Evidence& b) {
    return a.agree == b.agree && a.contra == b.contra && a.straddle == b.straddle && a.otherCopy == b.otherCopy && a.duplicates == b.duplicates && a.unsure == b.unsure && a.fragments == b.fragments && a.baseDoubt == b.baseDoubt;
}
std::string say(const Evidence& e, const Model& m) {
    char b[200];
    std::snprintf(b, sizeof(b), " [agree %u duplicates %u contra %u straddle %u unsure %u copy %u fragments %u doubt %d odds %.1f]", e.agree, e.duplicates, e.contra, e.straddle, e.unsure, e.otherCopy, e.fragments, e.baseDoubt ? 1 : 0, junctionLogOdds(e, m));
    return b;
}

void decision() {
    std::puts("1. the decision");
    const Model m = hand();
    // Three agree: one is set aside, two votes of 99:1; no pairs, so no other term; other copies 0 of 20 weigh 0.04 x 0.7^20.
    const double votes = std::exp(2 * std::log(99.0)), across = std::exp(-3 * std::log(4.0 / 5.0));   // 3 fragments across: (1+2c)/(2+2c) = 4/5
    const double wrongU = (0.7 / votes + 0.3 / votes * across), pU = wrongU / (1 + wrongU);
    const double r = 0.04 * std::pow(0.7, 20) / (0.04 * std::pow(0.7, 20) + 0.96 * std::pow(0.99, 20)), w = 0.5 * r + (1 - r) * pU;
    expect(std::fabs(junctionLogOdds(seen(3, 0, 0), m) - std::log((1 - w) / w)) < 1e-9, "three agreeing fragments: the exact odds");
    expect(keeps(seen(3, 0, 0), m), "three agreeing fragments are enough");
    expect(!keeps(seen(1, 0, 0), m) && std::fabs(junctionLogOdds(seen(1, 0, 0, 0, 2000), m)) < 0.3, "one alone says nothing: it may have made the junction");
    expect(!keeps(seen(0, 0, 0), m), "no evidence, no join");
    expect(!keeps(seen(3, 2, 0), m), "three agree, two contradict: refused");
    expect(!keeps(seen(0, 0, 3), m), "three straddling pairs alone: neighbours show them too");
    bool votes2 = true;
    for (uint32_t pairs = 0; pairs <= 200; ++pairs)
        for (uint32_t c = 0; c < 4; ++c) votes2 &= !keeps(seen(0, c, pairs), m) && !keeps(seen(1, c, pairs), m) && !keeps(seen(2, c + 1, pairs), m) && !keeps(seen(3, c + 2, pairs), m);
    expect(votes2, "no number of pairs makes up for the votes: at most one more for than against is never enough");
    expect(junctionLogOdds(seen(3, 0, 60), m) < std::log(99.0 * 99.0 / 0.3) + 1e-9 && keeps(seen(3, 0, 60), m), "the votes keep it, and pairs add no more than the far places they exclude");
    expect(!keeps(seen(1, 1, 14), m), "the same with one fragment against: refused");
    expect(!keeps(seen(8, 0, 5, 9), m), "reads of another copy: not decided by votes");
    Evidence d = seen(8, 0, 5);
    d.baseDoubt = true;
    expect(!keeps(d, m), "the reads prefer another base: refused");
    Model off = m;
    off.ready = false;
    expect(!keeps(seen(50, 0, 50), off), "no model, no opinion");
    bool monotone = true;
    for (uint32_t a = 1; a < 12; ++a) for (uint32_t c = 0; c < 6; ++c)
        monotone &= junctionLogOdds(seen(a + 1, c, 0), m) >= junctionLogOdds(seen(a, c, 0), m) - 1e-9 && junctionLogOdds(seen(a, c + 1, 0), m) <= junctionLogOdds(seen(a, c, 0), m) + 1e-9;
    expect(monotone, "agreement never hurts, contradiction never helps");
}

// One junction over a clean window, and fragments laid on it by hand.
void witnesses() {
    std::puts("1b. who testifies");
    const std::string g = dna(1200, 91);
    const Junction j{g.substr(400, 360), 150, 210};   // W = 550..610 of g
    const std::string good(150, static_cast<char>(33 + 37));
    auto ask = [&](const std::vector<std::array<std::string, 4>>& reads, int threads = 1) {
        Library lib;
        lib.reads = reads;
        return collect(lib.load(), {j}, ErrorModel(), threads)[0];
    };
    // The molecule [at, at + insert), read from either end; `flip` swaps the mates.
    auto pair = [&](size_t at, size_t insert, bool flip) {
        const std::string l = g.substr(at, 150), r = rc(g.substr(at + insert - 150, 150));
        return flip ? std::array<std::string, 4>{r, good, l, good} : std::array<std::string, 4>{l, good, r, good};
    };
    Evidence e = ask({pair(500, 400, false), pair(500, 400, false), pair(500, 400, true), pair(500, 400, true)});
    expect(e.agree == 1 && e.duplicates == 3 && e.fragments == 4, "four copies of one molecule, either mate first: one witness");
    e = ask({pair(500, 400, false), pair(500, 401, false), pair(501, 400, false), pair(505, 360, true)});
    expect(e.agree == 4 && e.duplicates == 0, "another start or another end is another molecule, though the far mate is off the window");
    e = ask({pair(500, 160, false), pair(500, 160, true), pair(500, 170, false)});
    expect(e.agree == 2 && e.duplicates == 1, "the same with both mates on the window");
    auto worn = pair(500, 400, false);
    for (size_t p : {3, 17, 29}) worn[2][p] = worn[2][p] == 'A' ? 'C' : 'A';
    e = ask({pair(500, 400, false), worn});
    expect(e.agree == 1 && e.duplicates == 1, "a few wrong bases do not make a copy another molecule");
    std::vector<std::array<std::string, 4>> many;
    for (size_t i = 0; i < 40; ++i) many.push_back(pair(480 + i % 10, 400, i % 2 == 0));
    e = ask(many);
    expect(e.agree == 10 && e.duplicates == 30 && same(e, ask(many, 8)), "forty fragments of ten molecules, on any number of threads");

    auto beside = pair(500, 400, false);
    beside[0][110] = beside[0][110] == 'A' ? 'C' : 'A';   // 610, the first base after W
    beside[1][110] = 33 + 12;
    e = ask({beside});
    expect(e.agree == 0 && e.unsure == 1, "another base beside W, even of quality 12: the fragment decides nothing");
    e = ask({pair(500, 400, false)});
    expect(e.agree == 1 && e.unsure == 0, "read cleanly, it is one");
    e = ask({pair(462, 300, false)});   // ends at 612: two bases beyond W, the rest of that side only from the mate
    expect(e.agree == 0 && e.unsure == 1, "two bases beyond W match by chance, and the mate only shows that the flanks are near");
    e = ask({pair(466, 300, false)});
    expect(e.agree == 1 && e.unsure == 0, "six bases beyond W are enough");

    // Both mates of one damaged molecule show the same other base at 520, two other molecules the carried one.
    auto damaged = pair(505, 160, false), sound = pair(500, 400, false), sound2 = pair(490, 400, false);
    const char other = g[530] == 'A' ? 'C' : 'A';
    damaged[0][25] = other;
    damaged[2][160 - 1 - 25] = rc(std::string(1, other))[0];
    sound[1] = sound2[1] = std::string(150, static_cast<char>(33 + 25));
    expect(ask({damaged, sound, sound2}).baseDoubt == false, "two mates that overlap are one molecule: one vote for a base");
    expect(ask({damaged, pair(503, 160, false), sound}).baseDoubt == false && ask({damaged, sound}).baseDoubt, "one good against one poorer still counts");

    std::vector<std::array<std::string, 4>> deep(250000, std::array<std::string, 4>{g.substr(500, 150), good, "", ""});
    e = ask(deep);
    expect(!e.baseDoubt && e.agree == 1, "a quarter of a million reads on one place: the base votes do not overflow");
}

void errors() {
    std::puts("2. the error model");
    ErrorModel phred;
    expect(std::fabs(sideLogOdds({{true, errorKey(20, 20, 0)}}, phred) - std::log(0.99 * 4)) < 1e-12, "one matching base of quality 20: 0.99 / 0.25");
    expect(std::fabs(sideLogOdds({{false, errorKey(20, 20, 0)}}, phred) - std::log(0.01 / 3 * 4)) < 1e-12, "one other base: 0.0033 / 0.25");
    // 100 bases of a failing read, 20 wrong, all G of quality 12.
    std::vector<std::pair<bool, int>> tail;
    for (int i = 0; i < 100; ++i) tail.push_back({i % 5 != 3, errorKey(i % 5 == 3 ? 12 : 30, 14, i % 5 == 3 ? 2 : i % 4)});
    Tally n{}, bad{};
    n[static_cast<size_t>(errorKey(12, 14, 2))] = 10000;
    bad[static_cast<size_t>(errorKey(12, 14, 2))] = 6000;
    ErrorModel learned;
    learned.learn(n, bad);
    expect(copyLogOdds(tail, phred) > std::log(100.0), "by single qualities the failing read looks like another copy");
    expect(copyLogOdds(tail, learned) < 0, "with the library's own rates it does not");
    std::vector<std::pair<bool, int>> real;
    for (int i = 0; i < 100; ++i) real.push_back({i % 20 != 3, errorKey(37, 37, i % 4)});
    expect(copyLogOdds(real, learned) > std::log(100.0), "five good bases that differ are another copy");
    expect(std::fabs(learned.wrong[static_cast<size_t>(errorKey(37, 37, 1))] - phred.wrong[static_cast<size_t>(errorKey(37, 37, 1))]) < 1e-12, "a silent library leaves Phred");
}

void simulation() {
    std::puts("3. a simulated library");
    const size_t W = 60;
    std::string chromosome = dna(150000, 11);
    const std::string word = dna(W, 12);
    // Loci that share `word`: one in the chromosome, one in a plasmid of each depth.
    chromosome.replace(20000, W, word);
    const std::string unit = dna(180, 13), second = mutate(unit, 0.08, 14);   // neighbouring copies, 92 % alike
    chromosome.replace(40000, 360, unit + second);
    const std::string direct = dna(W, 15);                                     // a word twice, 120 bases between
    chromosome.replace(60000, W, direct);
    chromosome.replace(60180, W, direct);
    const std::string small = dna(40, 16);                                     // two loci a chimeric molecule joins
    chromosome.replace(80300, 40, small);
    chromosome.replace(99960, 40, small);
    const std::string family = dna(500, 17);                                   // two far copies of 500 bases, 96 % alike
    std::string sister = mutate(family, 0.04, 18);
    sister.replace(200, W, family.substr(200, W));                             // the longest word both have
    sister[199] = family[199] == 'A' ? 'C' : 'A';
    sister[200 + W] = family[200 + W] == 'A' ? 'C' : 'A';
    chromosome.replace(110000, 500, family);
    chromosome.replace(130000, 500, sister);
    struct Hard { std::string left, word, right; };
    std::vector<Hard> hard;
    Library lib;
    lib.sequence(chromosome, 30);
    // left, word, a stretch that no read enters, word, right: pairs span it, and a smaller k joins left, word, right.
    for (unsigned n = 0; n < 24; ++n) {
        const Hard h{dna(700, 200 + n), dna(60, 300 + n), dna(700, 400 + n)};
        const std::string whole = h.left + h.word + dna(100, 500 + n) + h.word + h.right;
        for (int i = 0; i < 230; ++i) {
            const size_t insert = static_cast<size_t>(std::max(160.0, draws::normal_distribution<double>(490, 40)(lib.rng))), at = lib.rng() % (whole.size() - insert);
            auto enters = [](size_t a) { return a + 150 > 762 && a < 858; };
            if (!enters(at) && !enters(at + insert - 150)) lib.molecule(whole.substr(at, insert));
        }
        const std::string jumped = (h.left + h.word + h.right).substr(655, 380);
        if (n >= 12) for (int copy = 0; copy < 3; ++copy) lib.molecule(jumped);
        hard.push_back(h);
    }
    const double depth[] = {0.3, 1, 10, 100};
    std::vector<std::string> plasmid;
    for (int i = 0; i < 4; ++i) {
        std::string p = dna(6000, 20 + static_cast<unsigned>(i));
        p.replace(3000, W, word);
        plasmid.push_back(p);
        lib.sequence(p, 30 * depth[i]);
    }
    const std::string x = chromosome.substr(80000, 300), y = chromosome.substr(100000, 300), chimera = x + small + y;
    lib.molecule(chimera.substr(130, 380));
    const ts::SequenceStore reads = lib.load();
    const Model m = learn(reads, {chromosome}, 98, 4);
    std::printf("  model: ready %d eta %.4f chance %.4f stray %.4f accident %.4f crossing %.2f known %zu of %zu splices %zu of %zu\n", m.ready ? 1 : 0, m.eta, m.chance,
                m.stray, m.accident, m.crossing, m.controlsKept, m.controls, m.decoysKept, m.decoys);
    expect(m.ready && m.controls >= 300, "the model is learned");
    expect(m.controlsKept * 10 >= m.controls * 9, "nine of ten known joins would be kept");
    expect(m.decoysKept == 0, "no splice would be kept");
    expect(m.eta > 0.0005 && m.eta < 0.05, "a contradiction at a known join is rare, and not impossible");
    const double e12 = m.err.wrong[static_cast<size_t>(errorKey(12, 18, 2))], e37 = m.err.wrong[static_cast<size_t>(errorKey(37, 37, 0))];
    expect(e12 > 0.2 && e37 < 0.003, "a G of quality 12 in a failing read is wrong more often than its quality says");

    std::vector<Junction> js;
    std::vector<std::string> what;
    std::vector<bool> right;
    auto add = [&](const Junction& j, const std::string& name, bool keep) { js.push_back(j); what.push_back(name); right.push_back(keep); };
    for (size_t at : {5000, 33000, 71000, 90000, 120000}) add(over(chromosome.substr(at, 200), chromosome.substr(at + 200, W), chromosome.substr(at + 200 + W, 200)), "true junction at " + std::to_string(at), true);
    for (int i = 0; i < 4; ++i) {
        const std::string& p = plasmid[static_cast<size_t>(i)];
        char name[40];
        std::snprintf(name, sizeof(name), "%.1fx", depth[i]);
        add(over(chromosome.substr(19800, 200), word, p.substr(3000 + W, 200)), std::string("chromosome to a plasmid of ") + name, false);
        add(over(p.substr(2800, 200), word, chromosome.substr(20000 + W, 200)), std::string("the other way round, ") + name, false);
        if (depth[i] >= 1) add(over(p.substr(1000, 200), p.substr(1200, W), p.substr(1200 + W, 200)), std::string("true junction in the plasmid of ") + name, true);
    }
    // Over the same bases of both copies: one copy is left out.
    add(over(chromosome.substr(39800, 200) + unit.substr(0, 100), unit.substr(100, 30), second.substr(130) + chromosome.substr(40360, 200)), "one of two neighbouring copies left out", false);
    add(over(chromosome.substr(59800, 200), direct, chromosome.substr(60180 + W, 200)), "120 bases between two equal words left out", false);
    add(over(family.substr(0, 200), family.substr(200, W), sister.substr(200 + W)), "from one far copy, 96 % alike, into the other", false);
    add(over(sister.substr(0, 200), family.substr(200, W), family.substr(200 + W)), "and from that one back", false);
    add(over(family.substr(0, 200), family.substr(200, W), family.substr(200 + W)), "true junction inside such a copy: not known, so left to the gate", false);
    add(over(x, small, y), "made by one chimeric molecule", false);
    std::string wrong = js[0].seq;
    wrong[js[0].wEnd] = wrong[js[0].wEnd] == 'A' ? 'C' : 'A';
    add({wrong, js[0].wBegin, js[0].wEnd}, "true junction with a wrong base beside the shared word", false);
    std::string inside = js[0].seq;
    inside[js[0].wBegin + 30] = inside[js[0].wBegin + 30] == 'A' ? 'C' : 'A';
    add({inside, js[0].wBegin, js[0].wEnd}, "true junction with a wrong base inside the shared word", false);
    const size_t simulated = js.size();
    for (int n = 0; n < 24; ++n) {
        const Hard& h = hard[static_cast<size_t>(n)];
        add(over(h.left, h.word, h.right), n < 12 ? "a hard stretch between two equal words left out" : "the same, made by one molecule sequenced three times", false);
    }
    const std::vector<Evidence> ev = collect(reads, js, m.err, 1);
    size_t pairsOnly = 0, copied = 0;
    for (size_t i = simulated; i < js.size(); ++i) { pairsOnly += ev[i].straddle >= 11 && ev[i].agree + ev[i].contra <= 1; copied += ev[i].duplicates == 2; }
    expect(pairsOnly >= 12 && copied >= 8, "there pairs straddle and nearly nothing crosses, and the copies are seen as copies");
    for (size_t i = 0; i < js.size(); ++i) expect(keeps(ev[i], m) == right[i], what[i] + (right[i] ? ": kept" : ": refused") + say(ev[i], m));
    std::vector<Junction> back;
    for (const Junction& j : js) back.push_back({rc(j.seq), j.seq.size() - j.wEnd, j.seq.size() - j.wBegin});
    const std::vector<Evidence> evBack = collect(reads, back, m.err, 1), evMany = collect(reads, js, m.err, 8);
    bool strands = true, threads = true;
    for (size_t i = 0; i < js.size(); ++i) { strands &= same(ev[i], evBack[i]); threads &= same(ev[i], evMany[i]); }
    for (size_t i = 0; i < js.size(); ++i)
        if (what[i].find("far copy") != std::string::npos) expect(ev[i].agree == 0 && ev[i].otherCopy + ev[i].contra >= 5, "no fragment agrees with a switch between copies");
        else if (what[i].find("inside such") != std::string::npos) expect(ev[i].agree >= 5 && ev[i].otherCopy >= 5, "there the other copy's reads are seen as such");
    expect(strands, "the other strand gives the same evidence");
    expect(threads, "eight threads give the same evidence");
    {   // --meta: the reads as sequenced come from a file, and say the same
        ts::SequenceStore laid = lib.load();
        laid.hideOriginals();
        const size_t held = laid.originalQualityBytes();
        const bool done = laid.layOriginals(std::filesystem::temp_directory_path().string());
        expect(done && held > 0 && laid.originalQualityBytes() == 0 && laid.originalsLaid() && laid.hasSequencedQualities(), "the letters as sequenced leave the memory for a file");
        const std::vector<Evidence> fromFile = collect(laid, js, m.err, 8);
        bool alike = true, letters = true;
        for (size_t i = 0; i < js.size(); ++i) alike &= same(ev[i], fromFile[i]);
        expect(alike, "the same evidence from there");
        const auto sameLetters = [&] {
            for (size_t r = 0; r < reads.size(); r += 7)
                for (uint32_t p = 0; p < reads.length(r); ++p)
                    if (reads.sequencedBaseAt(r, p) != laid.sequencedBaseAt(r, p) || reads.sequencedQualityAt(r, p) != laid.sequencedQualityAt(r, p)) return false;
            return true;
        };
        letters = sameLetters();
        laid.originalsBack();
        expect(letters && !laid.originalsLaid() && laid.originalQualityBytes() >= held && laid.originalsHidden() && sameLetters(), "and the same letters and qualities, there and back in memory");
        expect(laid.layOriginals(std::filesystem::temp_directory_path().string()), "laid out once more");
        laid.dropOriginals();
        expect(!laid.originalsLaid() && !laid.hasSequencedQualities() && laid.sequencedBaseAt(0, 0) == -1, "dropped, they are nowhere");
    }

    std::puts("4. thin data and the gate");
    expect(!learn(reads, {chromosome.substr(0, 9000)}, 98, 2).ready, "too few known joins: no model");
    Library thin;
    thin.sequence(chromosome, 0.4);
    expect(!learn(thin.load(), {chromosome}, 98, 2).ready, "0.4x: no model");
    const ts::SequenceStore plain = lib.load(false);
    const Model without = learn(plain, {chromosome}, 98, 2);
    std::printf("  without qualities: ready %d eta %.4f\n", without.ready ? 1 : 0, without.eta);
    expect(!without.ready && std::none_of(js.begin(), js.end(), [&](const Junction& j) { return keeps(collect(plain, {j}, without.err, 2)[0], without); }), "reads without qualities: no opinion, the gate decides");

    Library few;
    few.sequence(chromosome.substr(0, 3000), 3);
    unsetenv("TESSERACT_TIPS");
    expect(!few.load().hasSequencedQualities(), "neither flag: the reads as sequenced are not kept");
    setenv("TESSERACT_LADDER_LEARN", "1", 1);
    const ts::SequenceStore own = few.load();
    expect(own.hasSequencedQualities() && own.originalsHidden() && !own.hasOriginalQualities(), "this flag alone keeps them, hidden from every other stage");
    unsetenv("TESSERACT_LADDER_LEARN");
    setenv("TESSERACT_TIPS", "1", 1);

    const int k = 77;
    const std::string carried = chromosome.substr(19500, 500) + word + plasmid[1].substr(3000 + W, 500);
    const std::vector<std::string> carry = {carried, chromosome.substr(70000, 1000)};
    auto solidOf = [&](ts::KmerTable& t) { ts::KmerCounter c(k, 2); c.count(reads, carry, 4); c.extractSolid(2, t); };
    ts::KmerTable t0, t1, t2;
    solidOf(t0); solidOf(t1); solidOf(t2);
    const ts::CarryGateStats g0 = ts::gateCarryOnlyJunctions(carry, t0, k, 4, 2, 1);
    std::vector<ts::CarryRun> asked;
    const ts::CarryGateStats g1 = ts::gateCarryOnlyJunctions(carry, t1, k, 4, 2, 1, [&](const std::vector<ts::CarryRun>& r) { asked = r; return std::vector<char>(r.size(), 0); });
    const ts::CarryGateStats g2 = ts::gateCarryOnlyJunctions(carry, t2, k, 4, 2, 1, [&](const std::vector<ts::CarryRun>& r) { return std::vector<char>(r.size(), 1); });
    expect(g0.runsGated == 1 && g0.kmersWithheld == static_cast<size_t>(k) - 1 - W, "without a judge the gate withholds the junction");
    expect(asked.size() == 1 && asked[0].contig == 0 && asked[0].last + 1 == 500 && asked[0].first + k - 1 == 500 + W, "the judge is asked about it, with the shared word between the flanks");
    expect(g1.runsGated == g0.runsGated && g1.kmersWithheld == g0.kmersWithheld && t1.size() == t0.size(), "a judge that says no changes nothing");
    expect(g2.runsGated == 0 && g2.runsReleased == 1 && g2.kmersWithheld == 0 && t2.size() == t0.size() + g0.kmersWithheld, "a judge that says yes keeps every word");
    Model mine;
    expect(judge(reads, {chromosome, carried}, {{1, asked[0].first, asked[0].last, 0, 0}}, k, 99, 2, true, false, mine) == std::vector<char>{0}, "the real judge refuses this one");
    Model audit = m;
    const size_t at = 33200;
    const ts::CarryRun good{0, at - 16, at - 1, 0, 0};   // a true place, run of 16, word of 60
    expect(judge(reads, {chromosome}, {good}, k, 99, 2, true, false, audit) == std::vector<char>{1}, "and keeps a true one");
    expect(judge(reads, {chromosome}, {good}, k, 99, 2, false, false, audit) == std::vector<char>{0}, "in audit mode it keeps nothing");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_TIPS", "1", 1);   // the reads as sequenced stay in memory
    decision();
    witnesses();
    errors();
    simulation();
    return finish("test_ladder_learn");
}
