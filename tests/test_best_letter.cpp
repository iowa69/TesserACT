// TESSERACT_BEST_LETTER: src/base_certainty.{h,cpp}, writeBetter() and what it rests on.
//  1. learnOrigin(): drawn reads of a sample with and without foreign ones; no reads give no foreign ones.
//  2. foreignChance(): weak letters do not make a read foreign, good ones do; the column that is asked is left out. The code of a chance.
//  3. judge(): one read against another, by quality; foreign reads that agree are one witness; without foreign reads nothing changes.
//  4. applyMask(): a contradicted letter that is as sure as a lone one is written small, others N.
//  5. writeBetter(): a genome two reads deep whose text took one letter or the other by chance, with a close strain that the text does not
//     hold; the switch off; 1 and 5 threads.
//  7. The passes after the first place only the reads that a written letter can have moved: what the last one says is what a judgement of the
//     same records from the start says, to the last bit; on pairs, with repeats that differ in a few letters. Counters that count down.
//  6. A read is heard up to its end: 20 places where the read with the right letter ends 1 to 8 letters behind it, both ends, both strands.
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "base_certainty.h"
#include "counters.h"
#include "second_layer_parallel.h"
#include "steady_draws.h"
#include "test_env.h"
#include "written_letters.h"

using namespace ts;
using namespace ts::certainty;

static int checks = 0, failures = 0;
static void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}
static char other(char c) { return c == 'A' ? 'G' : c == 'C' ? 'T' : c == 'G' ? 'C' : 'A'; }
static std::string randomSequence(std::mt19937& g, size_t n) { std::string s; while (s.size() < n) s += "ACGT"[g() % 4]; return s; }

static void testOrigin() {
    std::mt19937 g(5);
    draws::uniform_real_distribution<double> u(0, 1);
    for (const double rate : {0.0, 0.02, 0.3}) {
        std::vector<Differences> reads;
        std::vector<double> clean(151, 0);
        for (int i = 0; i < 60000; ++i) {
            const bool foreign = u(g) < rate;
            Differences d;
            d.read = static_cast<uint64_t>(i);
            d.columns = 150;
            for (int c = 0; c < 150; ++c) {
                const double chance = c < 120 ? 5e-4 : 0.03;         // the last letters are weak
                if (u(g) < (foreign ? 0.02 + chance : chance)) d.chance.push_back(static_cast<float>(chance));
            }
            if (d.chance.empty()) ++clean[150]; else reads.push_back(d);
        }
        const Origin o = learnOrigin(reads, clean);
        expect(rate > 0 ? std::abs(o.foreign() / rate - 1) < 0.4 : o.foreign() < 4e-3, "share of foreign reads " + std::to_string(rate) + ", learned " + std::to_string(o.foreign()));
        if (rate > 0) expect(o.divergence() > 0.012 && o.divergence() < 0.03, "their distance is 0.02, learned " + std::to_string(o.divergence()));
    }
    const Origin none = learnOrigin({}, {});
    expect(none.foreign() == 0 && none.divergence() == 0, "no reads: none is foreign");
}

static void testChance() {
    Origin o;
    o.share = {{0.95, 0.0125, 0.0125, 0.0125, 0.0125}};
    Differences good, weak, none;
    good.columns = weak.columns = none.columns = 150;
    good.chance = {5e-4f, 5e-4f, 5e-4f};
    weak.chance = {0.1f, 0.1f, 0.1f};
    expect(foreignChance(o, good, -1) > 0.98, "three good letters that differ: a copy");
    expect(foreignChance(o, weak, -1) < 0.1, "three weak ones: misread");
    expect(foreignChance(o, none, -1) < 0.05, "none: it belongs here");
    expect(foreignChance(o, good, 1) < foreignChance(o, good, -1) && foreignChance(o, good, 1) > 0.6, "the column asked is not heard, the two others are");
    Differences one = good;
    one.chance.resize(1);
    expect(foreignChance(o, one, 0) < 0.05, "a difference is no witness for itself");
    expect(foreignOf(0) == 0 && foreignCode(0) == 1 && foreignCode(1) == 127 && foreignOf(1) < 1e-5, "code: ends");
    for (const double p : {1e-4, 0.01, 0.3, 0.5, 0.9, 0.999}) {
        const double q = foreignOf(foreignCode(p));
        expect(std::abs(std::log10(q / (1 - q)) - std::log10(p / (1 - p))) <= 0.05, "code: " + std::to_string(p) + " comes back as " + std::to_string(q));
    }
}

static Observation call(uint32_t fragment, int base, int quality, double foreign) {
    Observation o;
    o.fragment = fragment; o.base = static_cast<uint8_t>(base); o.quality = static_cast<uint8_t>(quality);
    o.foreign = foreign < 0 ? uint8_t(0) : foreignCode(foreign);
    return o;
}

static void testJudge() {
    Calibration c;
    c.error[70] = 2e-4; c.error[20] = 0.05;
    c.divergence = 0.01;
    constexpr double kEven = 0.75;
    Decision d = decide(judge({call(1, 0, 20, 1e-3), call(2, 1, 70, 1e-3)}, c), 0, kEven);
    expect(d.best == 1 && kWrongCost * d.bestWrong <= 1 && d.wrong > 0.98, "a weak letter against a good one: the good one, wrong " + std::to_string(d.bestWrong));
    d = decide(judge({call(1, 0, 70, 1e-3), call(2, 1, 70, 1e-3)}, c), 0, kEven);
    expect(d.bestWrong > 0.4, "two good letters: nobody knows");
    d = decide(judge({call(1, 0, 70, 1e-3), call(2, 1, 70, 0.999)}, c), 0, kEven);
    expect(d.best == 0 && d.wrong < 0.05, "two good letters, one of a foreign read: the own one, wrong " + std::to_string(d.wrong));
    d = decide(judge({call(1, 0, 70, 1e-3), call(2, 1, 70, 0.999), call(3, 1, 70, 0.999), call(4, 1, 70, 0.999)}, c), 0, kEven);
    expect(d.best == 0, "three foreign reads that agree are one witness");
    d = decide(judge({call(1, 0, 20, 1e-3), call(2, 1, 70, 0.999)}, c), 0, kEven);
    expect(kWrongCost * d.bestWrong > 1, "a weak own letter against a good foreign one: not certain either way");
    // Two foreign reads that agree: the text is of their copy. With an own read that agrees nothing changes either.
    d = decide(judge({call(1, 1, 70, 0.999), call(2, 1, 70, 0.999)}, c), 1, kEven);
    expect(d.best == 1 && d.wrong < 1e-4, "only foreign reads, all with the written letter: it stands, wrong " + std::to_string(d.wrong));
    d = decide(judge({call(1, 0, 70, 0.999), call(2, 1, 70, 0.999)}, c), 1, kEven);
    expect(d.bestWrong > 0.4, "two foreign reads against each other: nobody knows, wrong " + std::to_string(d.bestWrong));
    // Is a letter misread, or real in one of two copies?
    const Evidence copies = judge({call(1, 0, 70, 0.5), call(2, 1, 70, 0.999)}, c), poor = judge({call(1, 0, 20, 1e-3), call(2, 1, 70, 1e-3)}, c);
    expect(misreadChance(copies, 0) < 0.05 && misreadChance(copies, 1) < 0.05 && misreadChance(copies, 2) > 0.9,
           "good letters of an own and a foreign read: both real, misread " + std::to_string(misreadChance(copies, 0)) + ", " + std::to_string(misreadChance(copies, 1)));
    expect(misreadChance(poor, 0) > 0.8 && misreadChance(poor, 1) < 0.02, "a weak letter against a good one: misread " + std::to_string(misreadChance(poor, 0)));
    expect(misreadChance(copies, -1) == 1 && misreadChance(Evidence(), 0) < 1, "no letter, no evidence");
    // The table of misread letters counts those of foreign reads hardly at all.
    Origin o;
    o.share = {{0.98, 0, 0.02, 0, 0}};
    expect(misreadShare(o, 0, 1e-4) == 1 && misreadShare(o, 1, 1e-4) < 0.02 && misreadShare(o, 1, 0.5) > 0.9, "a foreign read that differs with a good letter, and with a weak one");
    // Without foreign reads the distance means nothing.
    const std::vector<Observation> plain = {call(1, 0, 20, -1), call(2, 1, 70, -1), call(3, 1, 20, -1)};
    Calibration same = c;
    same.divergence = 0;
    const Evidence a = judge(plain, c), b = judge(plain, same);
    expect(a.one == b.one && a.two == b.two, "reads that were not asked: as before");
}

// Reads of 150; one in eight turns into noise at its end. Their letters are the text wherever they come first, so where two reads meet the
// letter is chance. A second strain (one letter in a hundred) has as many reads on the first half and is not in the text there.
static void testWrite() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/best_letter_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string path = dir + "/1.fq.gz";
    std::mt19937 g(11);
    draws::uniform_real_distribution<double> u(0, 1);
    const std::string genome = randomSequence(g, 300000);
    std::string strain = genome, text(genome.size(), 'N');
    for (char& x : strain) if (u(g) < 0.01) x = other(x);
    gzFile f = gzopen(path.c_str(), "wb1");
    std::vector<char> shown(genome.size(), 0);         // a read of the genome shows its letter
    for (int i = 0; i < 9000; ++i) {
        const bool second = i % 3 == 2;
        const size_t from = g() % ((second ? genome.size() / 2 : genome.size()) - 150);
        std::string seq = (second ? strain : genome).substr(from, 150), qual(150, 'I');
        const size_t noise = i % 8 == 0 ? 90 + g() % 40 : 150;
        for (size_t j = 0; j < 150; ++j) {
            const bool bad = j >= noise;
            if (u(g) < (bad ? 0.7 : 0.01)) qual[j] = '/';
            if (u(g) < (bad ? 0.2 : 2e-4)) seq[j] = "ACGT"[g() % 4];
            if (!second && text[from + j] == 'N') text[from + j] = seq[j];
            if (!second && seq[j] == genome[from + j]) shown[from + j] = 1;
        }
        gzprintf(f, "@t%d\n%s\n+\n%s\n", i, seq.c_str(), qual.c_str());
    }
    gzclose(f);
    for (size_t p = 0; p < text.size(); ++p) if (text[p] == 'N') text[p] = genome[p];
    std::vector<certainty::Library> single(1);
    single[0].r1 = path;
    ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
    std::vector<Site> sites, better;
    run({text}, single, 2, 1, sites, nullptr, nullptr, &better);
    expect(better.empty() && !sites.empty(), "switch off: no other letter");
    ::setenv("TESSERACT_BEST_LETTER", "1", 1);
    std::vector<std::string> a = {text}, b = {text};
    const size_t written = writeBetter(a, single, 5), again = writeBetter(b, single, 1);
    expect(a == b && written == again, "five threads = one thread");
    holdCalls(size_t{1} << 17);
    for (const char* lean : {"0", "1"}) {                     // the judge of one genome, which does not tell its turns, and the one for --meta
        ::setenv("TESSERACT_LEAN", lean, 1);
        std::vector<std::string> c = {text};
        Judgement inParts;
        const size_t n = writeBetter(c, single, 3, &inParts);
        expect(n == written && c == a, std::string("calls held for few columns at a time: the same letters, TESSERACT_LEAN=") + lean);
        expect(*lean == '0' || inParts.stats.turns > 2, "... in several turns: " + std::to_string(inParts.stats.turns));
    }
    ::unsetenv("TESSERACT_LEAN");
    holdCalls(size_t{2} << 30);
    size_t before = 0, after = 0, right = 0, wrong = 0, couldBe = 0, mixedIn = 0;
    for (size_t p = 0; p < text.size(); ++p) {
        before += text[p] != genome[p];
        after += a[0][p] != genome[p];
        couldBe += text[p] != genome[p] && shown[p];
        if (a[0][p] != text[p]) { ++(a[0][p] == genome[p] ? right : wrong); mixedIn += a[0][p] != genome[p] && a[0][p] == strain[p]; }
    }
    std::printf("  wrong letters %zu (a read shows the right one at %zu), after %zu; written %zu: right %zu, wrong %zu (%zu of the other strain)\n", before, couldBe, after, written, right, wrong, mixedIn);
    expect(written == right + wrong && a[0].size() == text.size(), "what is counted is what changed");
    expect(couldBe > 300 && 10 * right > 7 * couldBe, "most letters that a read shows are written");
    sites.clear();
    const Stats st = run(a, single, 2, 1, sites, nullptr, nullptr, &better);
    expect(static_cast<double>(wrong) <= st.lone * static_cast<double>(written), "no more wrong ones than the bar says, " + std::to_string(st.lone));
    expect(better.empty() || better.size() * 100 < written, "asked again, the text stands");
    // The table names every letter that was written, also after the contig was cut and turned and more was written; the text stays as it is.
    {
        std::vector<Rewritten> letters;
        std::vector<std::string> c = {text};
        expect(writeBetter(c, single, 3, nullptr, false, &letters) == written && c == a, "with a list of the letters: the same ones");
        const size_t cut = 120007;
        const auto rc = [](std::string s) { std::reverse(s.begin(), s.end()); for (char& x : s) x = x == 'A' ? 'T' : x == 'C' ? 'G' : x == 'G' ? 'C' : 'A'; return s; };
        std::vector<std::string> two = {c[0].substr(0, cut), rc(c[0].substr(cut))};
        Judgement last;
        writeBetter(two, single, 3, &last, false, &letters);
        std::vector<Site> table = last.sites;
        // Two genomes at a letter of which nobody doubts anything, and the wiring heard no read there.
        size_t sureAt = 5000;
        const auto has = [&](size_t p) { return std::any_of(table.begin(), table.end(), [&](const Site& s) { return s.record == 0 && s.position == p; }); };
        while (two[0][sureAt] != text[sureAt] || two[0][sureAt] != genome[sureAt] || has(sureAt)) ++sureAt;
        GenomeLetter unheard;
        unheard.position = sureAt; unheard.written = unheard.best = two[0][sureAt]; unheard.other = other(unheard.written); unheard.wrong = 1; unheard.reads = unheard.otherReads = 0;
        addGenomeLetters(table, {unheard}, 0.01, 1);
        const auto shown = [&](std::vector<std::string>& rows) {
            std::string all;
            for (size_t r = 0; r < two.size(); ++r) { std::string x = two[r]; applyMask(x, std::to_string(r), two, table, r, 0, &rows, 2); all += x + "|"; }
            return all;
        };
        std::vector<std::string> rowsBefore, rows;
        const std::string textBefore = shown(rowsBefore);
        const size_t doubts = table.size();
        std::vector<Site> named = nameRewritten(letters, table, two, single, 3);
        expect(table.size() == doubts, "the list of the letters in doubt is as long as it was");
        addSites(table, named);
        const std::string textNow = shown(rows);
        const auto capitals = [](std::string s) { for (char& x : s) if (x >= 'a' && x <= 'z') x = static_cast<char>(x - 'a' + 'A'); return s; };
        expect(capitals(textNow) == capitals(textBefore), "no letter changes for a row");
        std::map<std::pair<size_t, size_t>, std::vector<std::string>> at;
        for (const std::string& row : rows) {
            std::vector<std::string> f;
            for (size_t i = 0, j; i <= row.size(); i = j + 1) { j = std::min(row.find('\t', i), row.size()); f.push_back(row.substr(i, j - i)); }
            expect(at.emplace(std::make_pair(std::stoul(f[0]), std::stoul(f[1])), f).second, "one row for a letter: " + row);
        }
        size_t changed = 0, without = 0, unread = 0, unlike = 0, extra = 0;
        for (size_t r = 0; r < 2; ++r) for (size_t p = 0; p < two[r].size(); ++p) {
            const char was = r == 0 ? text[p] : rc(std::string(1, text[text.size() - 1 - p]))[0];
            const auto row = at.find({r, p});
            if (was == two[r][p]) { extra += row != at.end() && row->second[2] == "corrected"; continue; }
            ++changed;
            if (row == at.end()) { ++without; continue; }
            unread += row->second[6] == "0";
            unlike += row->second[2] == "corrected" && (row->second[3][0] != two[r][p] || row->second[4] != row->second[3]);
        }
        std::printf("  letters written %zu, without a row %zu, without a read %zu; rows before %zu, now %zu\n", changed, without, unread, rowsBefore.size(), rows.size());
        expect(changed >= written && without == 0 && unread == 0 && unlike == 0 && extra == 0, "a row with its reads for every letter that was written, and for no other: without " + std::to_string(without) +
               ", without reads " + std::to_string(unread) + ", another letter " + std::to_string(unlike) + ", not written " + std::to_string(extra));
        // What the judge wrote is no evidence for itself. In capitals it stands where two molecules lie and the reads alone are as sure of it as of other letters.
        size_t capital = 0, thin = 0, vouched = 0;
        for (const auto& [place, row] : at) {
            const char now = textNow[(place.first ? cut + 1 : 0) + place.second];
            if (row[2] == "strain" || now < 'A' || now > 'Z') continue;
            const char was = place.first == 0 ? text[place.second] : rc(std::string(1, text[text.size() - 1 - place.second]))[0];
            if (was == now) continue;
            ++capital;
            thin += std::stoul(row[6]) < 2;
            vouched += std::stod(row[5]) > 0.01;
        }
        size_t needless = 0;                                  // and no other is small for it
        for (const Site& s : named) needless += s.action != Action::Keep && s.fragments > 1 && s.wrong <= 0.01;
        expect(capital > 0 && thin == 0 && vouched == 0 && needless == 0, "written letters in capitals " + std::to_string(capital) + ", of these on one molecule " + std::to_string(thin) + ", not sure without themselves " + std::to_string(vouched));
        const auto strainRow = at.find({0, sureAt});
        expect(strainRow != at.end() && strainRow->second[2] == "strain" && std::stoul(strainRow->second[6]) >= 4 && std::stoul(strainRow->second[7]) >= 3 && strainRow->second[7] == strainRow->second[8],
               "two genomes, and the wiring heard no read: the row has those of the judge" + (strainRow == at.end() ? std::string() : ": " + strainRow->second[6] + " " + strainRow->second[7]));
    }
    // A step behind put a letter of these where no read lies (the judge has no read there). A read showed it when it was written, and the row has
    // the numbers of that time; it is small. It is not changed back: the graph may have the letter of another strain there.
    {
        std::vector<Rewritten> letters;
        std::vector<std::string> c = {text};
        writeBetter(c, single, 3, nullptr, false, &letters);
        size_t p = 1000;
        while (c[0][p] == text[p]) ++p;
        const std::string foreign = randomSequence(g, 40);       // reads that stood here belong elsewhere now
        std::vector<std::string> alone = {foreign + c[0].substr(p - 15, 31) + randomSequence(g, 40), text};     // `text`: the reads belong there, and the judge learns from it
        const size_t at = 40 + 15;
        for (const bool mask : {false, true}) for (const bool heard : {false, true}) {
            const std::vector<std::string>& records = heard ? c : alone;
            std::vector<Site> table(1);
            table[0].position = static_cast<uint32_t>(heard ? p : at);
            table[0].written = records[0][table[0].position];
            table[0].action = mask ? Action::Mask : Action::Unseen;
            const std::vector<Site> named = nameRewritten(letters, table, records, single, 2);
            std::string x = records[0];
            std::vector<std::string> rows;
            applyMask(x, "c", records, table, 0, 0, &rows, 2);
            std::vector<std::string> f;
            if (rows.size() == 1) for (size_t i = 0, j; i <= rows[0].size(); i = j + 1) { j = std::min(rows[0].find('\t', i), rows[0].size()); f.push_back(rows[0].substr(i, j - i)); }
            const char shown = x[table[0].position], now = records[0][table[0].position];
            if (heard) expect(f.size() == 9 && std::stoul(f[6]) > 0 && std::toupper(shown) == now, "a written letter that the judge had no read for, and that reads show when they are asked again: their numbers" + (rows.empty() ? "" : ": " + rows[0]));
            else expect(f.size() == 9 && shown == std::tolower(now) && f[3][0] == now && f[4][0] == now && std::stoul(f[6]) > 0 && f[5] != "NA", "... and that none shows now: the same letter, small, with the numbers it was written with" + (rows.empty() ? "" : ": " + rows[0]));
            expect(std::none_of(named.begin(), named.end(), [&](const Site& s) { return s.position == table[0].position; }), "one row for it");
        }
    }
    ::unsetenv("TESSERACT_BEST_LETTER");
    ::unsetenv("TESSERACT_THIN_LETTERS");
    std::remove(path.c_str());
    ::rmdir(dir.c_str());
}

// Two reads lie over a place and the text has the misread letter of the one. The other shows the right letter and ends just behind it.
static void testEnds() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/read_ends_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string path = dir + "/1.fq.gz";
    std::mt19937 g(17);
    const std::string genome = randomSequence(g, 48000);
    const auto rc = [](std::string s) { std::reverse(s.begin(), s.end()); for (char& x : s) x = x == 'A' ? 'T' : x == 'C' ? 'G' : x == 'G' ? 'C' : 'A'; return s; };
    std::string text = genome;
    gzFile f = gzopen(path.c_str(), "wb1");
    int n = 0;
    const auto give = [&](std::string seq, std::string qual, bool turn) {
        if (turn) { seq = rc(seq); std::reverse(qual.begin(), qual.end()); }
        gzprintf(f, "@e%d\n%s\n+\n%s\n", n++, seq.c_str(), qual.c_str());
    };
    struct Spot { size_t at; int rest; bool end, turn; };
    std::vector<Spot> spots;
    for (const int rest : {1, 2, 3, 4, 8}) for (const int k : {0, 1, 2, 3}) spots.push_back({2000 + 2000 * spots.size(), rest, (k & 1) != 0, (k & 2) != 0});
    for (int i = 0; i < 7000; ++i) {                  // everywhere else the genome is deep
        const size_t from = g() % (genome.size() - 150);
        bool thin = false;
        for (const Spot& s : spots) thin |= from < s.at + 150 && from + 150 > s.at - 150;
        if (thin) continue;
        std::string seq = genome.substr(from, 150), qual(150, 'I');
        for (size_t j = 0; j < 150; ++j) if (g() % 50 == 0) { qual[j] = '/'; if (g() % 10 == 0) seq[j] = other(seq[j]); }
        give(seq, qual, g() & 1);
    }
    for (const Spot& s : spots) {
        const size_t good = s.end ? s.at + static_cast<size_t>(s.rest) - 150 : s.at + 1 - static_cast<size_t>(s.rest), bad = s.end ? s.at - 30 : s.at - 119;
        std::string seq = genome.substr(bad, 150), qual(150, 'I');
        text[s.at] = seq[s.at - bad] = other(genome[s.at]);
        qual[s.at - bad] = '/';
        give(seq, qual, !s.turn);
        give(genome.substr(good, 150), std::string(150, 'I'), s.turn);
    }
    gzclose(f);
    std::vector<certainty::Library> single(1);
    single[0].r1 = path;
    ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
    ::setenv("TESSERACT_BEST_LETTER", "1", 1);
    std::vector<std::string> a = {text};
    writeBetter(a, single, 3);
    for (const Spot& s : spots) expect(a[0][s.at] == genome[s.at], "the read that " + std::string(s.end ? "ends " : "begins ") + std::to_string(s.rest) + " letters from the place" + (s.turn ? ", turned," : "") + " is heard");
    ::unsetenv("TESSERACT_BEST_LETTER");
    ::unsetenv("TESSERACT_THIN_LETTERS");
    std::remove(path.c_str());
    ::rmdir(dir.c_str());
}

// What applyMask() makes of a letter that is contradicted and still as sure as a lone one.
static void testSettled() {
    std::mt19937 g(2);
    const std::vector<std::string> one = {randomSequence(g, 600)};
    Site s;
    s.position = 300; s.action = Action::Mask; s.written = s.best = one[0][300]; s.wrong = 0.02; s.fragments = 2; s.forWritten = s.forBest = 1;
    for (const bool settled : {false, true}) for (const int small : {0, 1, 2}) {
        s.settled = settled;
        std::string text = one[0];
        std::vector<std::string> rows;
        applyMask(text, "a", one, {s}, 0, 0, &rows, small);
        const bool letter = small == 2 || (small == 1 && settled);
        const std::string word = !letter ? "masked" : settled ? "weighed" : "guess";
        expect((text[300] == 'N') != letter && rows.size() == 1 && rows[0].find("\t" + word + "\t") != std::string::npos,
               "settled " + std::to_string(settled) + " small letters " + std::to_string(small) + ": " + (rows.empty() ? "no row" : rows[0]));
        text[300] = static_cast<char>(text[300] & ~0x20);
        expect(!letter || text == one[0], "the same letter, small");
    }
    s.settled = s.bothReal = true;
    for (const int small : {0, 1, 2}) {
        std::string text = one[0];
        std::vector<std::string> rows;
        applyMask(text, "a", one, {s}, 0, 0, &rows, small);
        expect((text[300] == 'N') == (small == 0) && rows.size() == 1 && rows[0].find(small ? "\tmixed\t" : "\tmasked\t") != std::string::npos, "two real letters, one read each, small letters " + std::to_string(small));
    }
    s.settled = s.bothReal = false;
    // Small letters 2: every uncertain place gets the letter with the best chance, on either strand, and the row tells of the letter that stands.
    {
        const std::string record = one[0].substr(0, 299) + "CAG" + one[0].substr(302);      // position 300: A
        const auto shown = [&](const Site& y, std::string text, std::vector<std::string>* rows) {
            const std::vector<std::string> records = {record};
            applyMask(text, "a", records, {y}, 0, 0, rows, 2);
            return text;
        };
        Site y = s;
        y.written = 'A'; y.best = 'G'; y.wrong = 0.8; y.fragments = 3; y.forWritten = 1; y.forBest = 2;
        y.chance = {{0.2f, 0.05f, 0.7f, 0.05f}};
        std::vector<std::string> rows;
        std::string text = shown(y, record, &rows);
        expect(text[300] == 'g' && rows.size() == 1 && rows[0].find("\t300\tguess\tG\tG\t0.3\t3\t2\t2") != std::string::npos, "the better letter: " + rows[0]);
        text[300] = 'A';
        expect(text == record, "... and nothing else");
        std::string back = record;
        std::reverse(back.begin(), back.end());
        for (char& c : back) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
        expect(shown(y, back, nullptr)[record.size() - 301] == 'c', "a turned text: the letter of its own strand");
        y.action = Action::Doubt;
        expect(shown(y, record, nullptr)[300] == 'g', "an uncertain letter at the end of a contig is small too");
        y.action = Action::Mask;
        y.chance = {{0.3f, 0.1f, 0.3f, 0.3f}}; y.best = 'A';
        expect(shown(y, record, nullptr)[300] == 'a', "none is better than the written one: that stands");
        y.chance = {{0.26f, 0.14f, 0.3f, 0.3f}}; y.best = 'T';
        expect(shown(y, record, nullptr)[300] == 't', "three candidates: the most probable one");
        y.settled = y.bothReal = true;
        expect(shown(y, record, nullptr)[300] == 'a', "two real letters: the text follows one genome, its letter stands");
        y.settled = y.bothReal = false;
        y.chance = {}; y.best = 'N'; y.wrong = 0.5; y.fragments = y.forWritten = y.forBest = 0;
        expect(shown(y, record, nullptr)[300] == 'a', "no read shows it: the letter that the graph held, small");
        y.placeholder = true;
        expect(shown(y, record, nullptr)[300] == 'N', "a letter that only holds the place: N");
        y.best = 'C'; y.chance = {{0.01f, 0.97f, 0.01f, 0.01f}};
        for (const Action a : {Action::Mask, Action::Doubt, Action::Unseen, Action::Mixed}) for (const int small : {0, 1, 2}) {
            y.action = a;
            std::string text = record;
            std::vector<std::string> rows;
            applyMask(text, "a", {record}, {y}, 0, 0, &rows, small);
            expect(text[300] == 'N' && rows.size() == 1 && rows[0].find("\tN\t") != std::string::npos, "... and that whatever else is said of it, as long as no read calls a letter");
            y.position = 0;
            text = record;
            applyMask(text, "a", {record}, {y}, 0, 0, nullptr, small);
            expect(text[0] == 'N', "... at the end of a contig, too");
            y.position = 300;
        }
        y.action = Action::Mask;
        y.fragments = y.forBest = 1;
        expect(shown(y, record, nullptr)[300] == 'c', "... unless the reads show one");
        // ... and that one may be the letter that held the place: the text shows it, so the table names it, too.
        y.best = 'A'; y.chance = {{0.97f, 0.01f, 0.01f, 0.01f}}; y.wrong = 0.03; y.fragments = y.forWritten = y.forBest = 1;
        expect(shown(y, record, &(rows = {}))[300] == 'a' && rows.size() == 1 && rows[0].find("\t300\tlone\tA\tA\t0.03\t1\t1\t1") != std::string::npos, "the letter that held the place, shown by a read: " + (rows.empty() ? "" : rows[0]));
        y = s;
        y.written = 'A'; y.best = 'G'; y.otherGenome = 'A'; y.wrong = 0.9; y.settled = false;
        expect(shown(y, record, &(rows = {}))[300] == 'a' && rows.size() == 1 && rows[0].find("\tstrain\tA\tG\t") != std::string::npos, "two close genomes: the letter of the one that the contig follows");
        Site t = y;
        t.chance = {{0.1f, 0.2f, 0.3f, 0.4f}};
        turn(t);
        expect(t.written == 'T' && t.best == 'C' && t.otherGenome == 'T' && t.chance[0] == 0.4f && t.chance[1] == 0.3f && t.chance[3] == 0.1f, "a site on the other strand");
    }
    // Letters of which it is open which of two close genomes has them (TESSERACT_STRAIN_PHASE), among the sites of the judge.
    {
        const std::vector<std::string> records = {"ACGTACGTCCATTGACGGTA"};
        const auto site = [](size_t at, Action a, uint32_t fragments) { Site y; y.position = at; y.written = y.best = 'A'; y.action = a; y.wrong = 0.1; y.fragments = y.forWritten = y.forBest = fragments; return y; };
        const auto letter = [&](size_t at, char other, double wrong) { GenomeLetter l; l.position = at; l.written = l.best = records[0][at]; l.other = other; l.wrong = wrong; l.reads = 7; l.otherReads = 5; return l; };
        const auto shown = [&](const std::vector<Site>& judged, const std::vector<GenomeLetter>& letters, double sure, double small, std::vector<std::string>* rows) {
            std::vector<Site> sites = judged;
            addGenomeLetters(sites, letters, sure, small);
            std::string text = records[0];
            applyMask(text, "c", records, sites, 0, 0, rows, 1);
            return text;
        };
        const std::vector<GenomeLetter> three = {letter(12, 'G', 0.2), letter(3, 'C', 0.005), letter(8, 'N', 0.02)};
        std::vector<std::string> rows;
        expect(shown({}, three, 0.01, 0.05, &rows) == "ACGTACGTcCATNGACGGTA", "sure: a letter like any other; as good as the small ones: small; else N");
        expect(rows == std::vector<std::string>({"c\t3\tstrain\tT\tT\t0.005\t12\t7\t7\tC", "c\t8\tstrain\tC\tC\t0.02\t12\t7\t7\tN", "c\t12\tstrain\tT\tT\t0.2\t12\t7\t7\tG"}), "a row for each, however it is shown");
        expect(shown({}, three, -1, -1, nullptr) == "ACGNACGTNCATNGACGGTA", "without a rule: N");
        GenomeLetter turned = letter(12, 'G', 0.9), nameless = letter(8, 'N', 0.9);
        turned.otherReads = 9;
        expect(shown({}, {turned, nameless}, 0.01, 0.05, &(rows = {})) == "ACGTACGTNCATNGACGGTA" &&
                   rows == std::vector<std::string>({"c\t8\tstrain\tC\tN\t0.9\t12\t7\t5\tC", "c\t12\tstrain\tT\tG\t0.9\t16\t7\t9\tT"}),
               "more likely the other way round: the table names the likelier letter, the contig shows N as before" + (rows.empty() ? "" : ": " + rows.back()));
        expect(shown({}, {letter(0, 'C', 1), letter(19, 'C', 1), letter(3, 'C', 1)}, 0.01, 0.05, &(rows = {})) == "ACGNACGTCCATTGACGGTA" && rows.size() == 3 && rows[0] == "c\t0\tstrain\tA\tA\tNA\t12\t7\t7\tC",
               "no contig begins or ends with N; a chance that is not known is NA");
        expect(shown({}, {letter(3, 'C', 0.005), letter(3, 'G', 0.3)}, 0.01, 0.05, nullptr) == "ACGNACGTCCATTGACGGTA", "two for one letter: the less sure one counts");
        rows.clear();
        expect(shown({site(1, Action::Mask, 4), site(3, Action::Mask, 4), site(8, Action::Doubt, 4), site(12, Action::Mask, 1)}, {letter(3, 'C', 0.005), letter(8, 'A', 0.005), letter(12, 'G', 0.005)}, 0.01, 0.05, &rows)
               == "ANGNACGTCCATtGACGGTA" && rows.size() == 4 && rows[0].find("masked") != std::string::npos, "one row per place, and what the judge doubts stays in doubt");
        // The wiring counts the reads of the graph. Where the judge has written the letter of a read since then, the wiring knows of none: the table keeps the judge's.
        GenomeLetter unheard = letter(12, 'T', 1);
        unheard.best = 'C';
        unheard.reads = unheard.otherReads = 0;
        Site heard = site(12, Action::Mask, 3);
        heard.written = heard.best = 'T';
        heard.forWritten = heard.forBest = 2;
        shown({heard}, {unheard}, 0.01, 1, &(rows = {}));
        expect(rows == std::vector<std::string>({"c\t12\tstrain\tT\tC\tNA\t3\t2\t0\tT"}), "the reads that the judge has at a place of which the wiring has none" + (rows.empty() ? "" : ": " + rows.back()));
        unheard.best = 'T';
        unheard.other = 'C';
        shown({heard}, {unheard}, 0.01, 1, &(rows = {}));
        expect(rows == std::vector<std::string>({"c\t12\tstrain\tT\tT\tNA\t3\t2\t2\tC"}), "... for the most probable letter, too" + (rows.empty() ? "" : ": " + rows.back()));
    }
    s.action = Action::Mixed;
    s.settled = s.bothReal = false;
    for (const bool on : {false, true}) {
        ::setenv("TESSERACT_BEST_LETTER", on ? "1" : "0", 1);
        ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
        std::string text = one[0];
        std::vector<std::string> rows;
        expect(applyMask(text, "a", one, {s}, 0, 0, &rows, 1) == 0 && text == one[0] && rows.size() == (on ? 1u : 0u) && (!on || rows[0].find("\tmixed\t") != std::string::npos),
               "two real letters: the text stands, the table says so with the switch");
    }
    ::unsetenv("TESSERACT_BEST_LETTER");
    ::unsetenv("TESSERACT_THIN_LETTERS");
}

static void testSingleReadError() {
    const auto near = [](double a, double b) { return std::fabs(a - b) < 1e-9; };
    expect(near(certainty::singleReadError({}), 0.01), "no letter of a single read: 1 in 100");
    expect(near(certainty::singleReadError({0.4}), 0.01), "one odd letter does not lift it");
    expect(near(certainty::singleReadError({0.027, 0.5, 0.027}), 0.027), "nor among a few");
    expect(near(certainty::singleReadError({0.002, 0.003, 0.004}), 0.01), "never below 1 in 100");
    std::vector<double> few, many;
    for (int i = 0; i < 86; ++i) few.push_back(i % 3 ? 0.0275 : 0.0185);
    for (int i = 0; i < 100000; ++i) many.push_back(i % 3 ? 0.0275 : 0.0185);
    const double a = certainty::singleReadError(few), b = certainty::singleReadError(many);
    expect(std::fabs(a - b) < 3e-4 && std::fabs(b - 0.0245) < 1e-4, "86 letters say what 100,000 say: " + std::to_string(a) + " and " + std::to_string(b));
}

static void testCounters() {
    const size_t n = 5000;
    Counters c(n);
    std::vector<uint32_t> want(n, 0);
    std::mt19937 g(3);
    std::vector<std::vector<std::pair<size_t, bool>>> work(8);       // what stands there before comes first, then up and down on eight threads
    for (size_t i = 0; i < n; ++i) for (uint32_t x = i % 50 == 0 ? 66000 : g() % 600; x > 0; --x) { c.add(i); ++want[i]; }
    for (auto& w : work) for (int j = 0; j < 400000; ++j) {
        const size_t i = g() % 4 ? g() % 100 * 50 : g() % n;
        const bool up = g() % 2 || want[i] < 100000 / 8;             // never more taken than there is
        want[i] += up ? 1u : UINT32_MAX;
        w.push_back({i, up});
    }
    secondlayer::parallel(work.size(), 8, [&](size_t t) { for (const auto& [i, up] : work[t]) if (up) c.add(i); else c.take(i); });
    size_t differ = 0, large = 0;
    for (size_t i = 0; i < n; ++i) { differ += c[i] != want[i]; large += want[i] > 65535; }
    expect(differ == 0 && large > 50, "counters up and down on eight threads: " + std::to_string(differ) + " differ");
}

// What the last pass says of the records is what a judgement from the start says, to the last bit.
static Stats asFromTheStart(const std::vector<std::string>& records, const std::vector<Library>& pairs, const Judgement& last, const std::string& with) {
    std::vector<Site> sites, better;
    std::vector<std::vector<float>> wrong;
    holdTrust(last.stats.trust);                           // TESSERACT_LETTER_TRUST learns on the first text only; without it nothing is held
    const Stats st = run(records, pairs, 3, 1, sites, &wrong, nullptr, &better);
    holdTrust(Trust());
    const Stats& was = last.stats;
    expect(was.trust.learned() == (std::getenv("TESSERACT_LETTER_TRUST") != nullptr), "a trust in the written letters is learned with its switch only" + with);
    expect(last.made && st.pairs == was.pairs && st.placed == was.placed && st.rescued == was.rescued && st.ambiguous == was.ambiguous && st.insertLow == was.insertLow && st.insertHigh == was.insertHigh,
           "the reads lie where they lie from the start" + with);
    expect(st.calibration.error == was.calibration.error && st.calibration.level == was.calibration.level && st.calibration.strandSite == was.calibration.strandSite && st.calibration.second == was.calibration.second
           && st.origin.share == was.origin.share && st.lone == was.lone && st.expectedWrong == was.expectedWrong && st.contestedWrong == was.contestedWrong && st.learned == was.learned && st.judged == was.judged,
           "what is learned is the same to the last bit" + with);
    size_t differ = sites.size() != last.sites.size();
    for (size_t i = 0; !differ && i < sites.size(); ++i) {
        const Site &x = sites[i], &y = last.sites[i];
        differ += x.record != y.record || x.position != y.position || x.written != y.written || x.best != y.best || x.action != y.action || x.wrong != y.wrong || x.fragments != y.fragments
            || x.forWritten != y.forWritten || x.forBest != y.forBest || x.agree != y.agree || x.chance != y.chance || x.settled != y.settled || x.bothReal != y.bothReal;
    }
    expect(!sites.empty() && differ == 0 && wrong == last.wrong, "every site and every probability is the same" + with);
    return st;
}

static void testPasses() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/best_passes_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string r1 = dir + "/1.fq.gz", r2 = dir + "/2.fq.gz";
    std::mt19937 g(23);
    draws::uniform_real_distribution<double> u(0, 1);
    const auto rc = [](std::string s) { std::reverse(s.begin(), s.end()); for (char& x : s) x = x == 'A' ? 'T' : x == 'C' ? 'G' : x == 'G' ? 'C' : 'A'; return s; };
    std::string genome = randomSequence(g, 120000);
    for (int i = 0; i < 12; ++i) {                     // repeats, most of them with letters that differ, some turned round
        const size_t from = g() % 100000, to = g() % 118000, length = 200 + g() % 1500;
        std::string copy = genome.substr(from, length);
        if (i % 3) for (char& x : copy) if (u(g) < 0.02) x = other(x);
        genome.replace(to, std::min(length, genome.size() - to), (i & 1 ? rc(copy) : copy).substr(0, genome.size() - to));
    }
    std::string strain = genome, first(genome.size(), 'N');
    for (char& x : strain) if (u(g) < 0.01) x = other(x);
    gzFile a = gzopen(r1.c_str(), "wb1"), b = gzopen(r2.c_str(), "wb1");
    for (int i = 0; i < 3500; ++i) {
        const bool second = i % 3 == 2;
        const size_t length = 250 + g() % 200, from = g() % (genome.size() - 450);
        std::string mate[2] = {(second ? strain : genome).substr(from, 80 + g() % 71), ""};
        mate[1] = (second ? strain : genome).substr(from, length).substr(length - 150);
        for (int m = 0; m < 2; ++m) {
            std::string& s = mate[m];
            const size_t at = m ? from + length - 150 : from;
            std::string q(s.size(), 'I');
            for (size_t j = 0; j < s.size(); ++j) {
                const bool bad = i % 8 == 0 && (m ? s.size() - j : j) > 100;
                if (u(g) < (bad ? 0.7 : 0.01)) q[j] = '/';
                if (u(g) < (bad ? 0.2 : 1e-3)) s[j] = "ACGTN"[g() % 5];
                if (first[at + j] == 'N') first[at + j] = s[j];              // the text has the letter of the read that came first
            }
            if (m) { s = rc(s); std::reverse(q.begin(), q.end()); for (char& x : s) if (x != 'A' && x != 'C' && x != 'G' && x != 'T') x = 'N'; }
            gzprintf(m ? b : a, "@p%d\n%s\n+\n%s\n", i, s.c_str(), q.c_str());
        }
    }
    gzclose(a);
    gzclose(b);
    std::vector<std::string> text;
    for (size_t p = 0; p < first.size(); ++p) if (first[p] == 'N' && g() % 4) first[p] = genome[p];
    for (size_t p = 0, n; p < first.size(); p += n) { n = std::min<size_t>(first.size() - p, 5000 + g() % 30000); text.push_back(first.substr(p, n)); }
    const std::vector<Library> pairs{{r1, r2, false}};
    ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
    ::setenv("TESSERACT_BEST_LETTER", "1", 1);
    for (const bool trust : {false, true}) for (const int threads : {1, 4}) {
        if (trust) ::setenv("TESSERACT_LETTER_TRUST", "1", 1);
        const std::string with = std::to_string(threads) + (trust ? " threads, trust by depth" : " threads");
        std::vector<std::string> records = text;
        Judgement last;
        const size_t written = writeBetter(records, pairs, threads, &last, true);
        const Stats st = asFromTheStart(records, pairs, last, ", " + with);
        expect(written > 50 && st.rescued > 50 && st.ambiguous > 10, std::to_string(written) + " letters are written, " + std::to_string(st.rescued) + " reads have several places and a mate that knows, " + std::to_string(st.ambiguous) + " several, " + with);
    }
    ::unsetenv("TESSERACT_LETTER_TRUST");
    ::unsetenv("TESSERACT_BEST_LETTER");
    ::unsetenv("TESSERACT_THIN_LETTERS");
    std::remove(r1.c_str());
    std::remove(r2.c_str());
    ::rmdir(dir.c_str());
}

// Reads that lie elsewhere move to a letter once it is written: a stretch stands twice, one letter apart. The first copy is written with three
// misread letters near its left end, so its reads from inside the stretch lie on the second copy, their mates with them. Those that reach over
// the left end show the three letters; when they are written, the others belong to the first copy, on which none of them lay. Short reads, of which
// every word holds one of the three letters, find the first copy by the new words alone; two that hold the misread letters lay there by the old
// words alone. The mates of the short ones are so far away that nothing changes for them.
static void testComing() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/best_coming_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string r1 = dir + "/1.fq.gz", r2 = dir + "/2.fq.gz";
    std::mt19937 g(31);
    const auto rc = [](std::string s) { std::reverse(s.begin(), s.end()); for (char& x : s) x = x == 'A' ? 'T' : x == 'C' ? 'G' : x == 'G' ? 'C' : 'A'; return s; };
    const size_t kLeft = 2000;
    const std::string stretch = randomSequence(g, 700);
    std::string second = stretch;
    second[60] = other(second[60]);
    const std::string right1 = randomSequence(g, 2000), left1 = randomSequence(g, kLeft), right2 = randomSequence(g, 2000), left2 = randomSequence(g, kLeft);
    const std::string genome[2] = {left1 + stretch + right1, left2 + second + right2};
    std::vector<std::string> text{genome[0], genome[1]};
    for (const size_t p : {5u, 12u, 19u}) text[0][kLeft + p] = other(text[0][kLeft + p]);
    std::vector<Read> inside, brief, misread;              // of the first copy
    gzFile a = gzopen(r1.c_str(), "wb1"), b = gzopen(r2.c_str(), "wb1");
    const std::string q(150, 'I');
    for (int i = 0; i < 2000; ++i) {
        const bool here = i % 20 == 0;                     // from the first letters of the stretch
        const bool small = i % 20 == 10, old = i == 10 || i == 30;       // ends there with a short read; that shows the letters as they are written
        const size_t length = small ? 340 + g() % 60 : 300 + g() % 100, last = small ? 30 : 150;
        const size_t from = here ? kLeft + g() % 5 : small ? kLeft + g() % 5 + last - length : g() % (genome[0].size() - length);
        const std::string whole = (old ? text[0] : genome[here || small ? 0 : i & 1]).substr(from, length), mate[2] = {whole.substr(0, 150), rc(whole.substr(length - last))};
        const std::string sure[2] = {q, std::string(last, old ? '#' : 'I')};       // the misread ones are poor reads, else the letters stay
        const int turned = static_cast<int>(g() & 1);
        gzprintf(a, "@c%d\n%s\n+\n%s\n", i, mate[turned].c_str(), sure[turned].c_str());
        gzprintf(b, "@c%d\n%s\n+\n%s\n", i, mate[1 - turned].c_str(), sure[1 - turned].c_str());
        if (here || small) { Read r; r.seq = mate[small]; r.qual = sure[small]; (here ? inside : old ? misread : brief).push_back(r); }
    }
    gzclose(a);
    gzclose(b);
    const std::vector<Library> pairs{{r1, r2, false}};
    ::setenv("TESSERACT_THIN_LETTERS", "1", 1);
    ::setenv("TESSERACT_BEST_LETTER", "1", 1);
    const auto on = [&](const std::vector<Read>& reads, const std::vector<std::string>& records, uint32_t record) {
        const Placer placer(records);
        size_t n = 0;
        for (const Read& r : reads) { std::vector<Place> at; placer.places(r, at); for (const Place& x : at) n += x.record == record; }
        return n;
    };
    expect(inside.size() == 100 && brief.size() == 98 && misread.size() == 2, "so many of each kind");
    expect(on(inside, text, 1) == 100 && on(inside, text, 0) == 0, "before: all of them on the second copy, none on the first");
    expect(on(brief, text, 1) == 98 && on(brief, text, 0) == 0, "before: the short ones too");
    expect(on(misread, text, 1) == 0 && on(misread, text, 0) == 2, "before: the misread ones on the first");
    for (const bool trust : {false, true}) for (const int threads : {1, 4}) {
        if (trust) ::setenv("TESSERACT_LETTER_TRUST", "1", 1);
        std::vector<std::string> records = text;
        Judgement last;
        const size_t written = writeBetter(records, pairs, threads, &last, true);
        const std::string with = ", " + std::to_string(threads) + (trust ? " threads, trust by depth" : " threads");
        expect(written == 3 && records[0] == genome[0] && records[1] == genome[1], "the three letters are written, no other" + with);
        expect(on(inside, records, 0) == 100 && on(inside, records, 1) == 0, "after: all of them on the first copy" + with);
        expect(on(brief, records, 0) == 98 && on(brief, records, 1) == 98, "after: the short ones on both" + with);
        expect(on(misread, records, 0) == 0 && on(misread, records, 1) == 0, "after: the misread ones nowhere" + with);
        const Stats st = asFromTheStart(records, pairs, last, ", reads that come from elsewhere" + with);
        expect(st.rescued >= inside.size(), "their mates follow them, the short ones their mates" + with);
    }
    ::unsetenv("TESSERACT_LETTER_TRUST");
    ::unsetenv("TESSERACT_BEST_LETTER");
    ::unsetenv("TESSERACT_THIN_LETTERS");
    std::remove(r1.c_str());
    std::remove(r2.c_str());
    rmdir(dir.c_str());
}

int main() {
    testenv::clearTesseractEnv();
    testCounters();
    testPasses();
    testComing();
    testSingleReadError();
    testSettled();
    testOrigin();
    testChance();
    testJudge();
    testWrite();
    testEnds();
    std::printf("best letter: %d checks, %d failed\n", checks, failures);
    return failures ? 1 : 0;
}
