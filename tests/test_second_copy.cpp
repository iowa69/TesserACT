// The second copy of a stretch, as a second strain in the sample of an isolate makes it (src/isolate/second_copy.h).
//
//   1. the records: random assemblies with scaffolds, random parts that stay: every table still speaks of the same bases, every part is there
//      letter by letter, every base in doubt and every row of the edit table names the letter it named before;
//   2. the rule: what is taken out and what never is: a true repeat, a thin plasmid with a gene of the chromosome, a circle, a second strain as
//      deep as the first, a short stretch;
//   3. no word is lost: in random mixtures every word that stood in the contigs stands there afterwards;
//   4. what the reads say: the text of a thin strain is shown as often as one copy, a true repeat beside a place that is hard to sequence as two;
//   5. the step on the records, with its switch: 0 and 2 change nothing; without reads nothing goes; --meta never asks.
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "record_book.h"
#include "late_steps.h"
#include "rules.h"

#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <set>

using namespace v3r;
using namespace ts;
using book::Book;

namespace {

constexpr int K = 31;
constexpr size_t kReach = 500;

std::string file(const std::string& name) {
    static const std::filesystem::path dir = std::filesystem::temp_directory_path() / ("second_copy_" + std::to_string(std::random_device{}()));
    std::filesystem::create_directories(dir);
    return (dir / name).string();
}

// Pairs of 100 letters from molecules of 300: of each text so many times its letters.
std::vector<certainty::Library> reads(std::mt19937& g, const std::string& name, const std::vector<std::pair<std::string, double>>& texts) {
    std::ofstream one(file(name + "_1.fq")), two(file(name + "_2.fq"));
    size_t n = 0;
    for (const auto& t : texts)
        for (size_t i = static_cast<size_t>(t.second * static_cast<double>(t.first.size()) / 200); i > 0; --i) {
            std::string f = t.first.substr(g() % (t.first.size() - 300), 300);
            if (g() & 1) f = rc(f);
            one << "@r" << n << "\n" << f.substr(0, 100) << "\n+\n" << std::string(100, 'F') << "\n";
            two << "@r" << n++ << "\n" << rc(f).substr(0, 100) << "\n+\n" << std::string(100, 'F') << "\n";
        }
    return {{file(name + "_1.fq"), file(name + "_2.fq"), false}};
}

std::string letters(std::mt19937& g, size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; }

// As long as `own` and K - 1 letters on either side, but for letters at its ends that happen to be those of the other text too.
bool around(size_t length, const std::string& own) { return length <= own.size() + 2 * (K - 1) && length + 12 >= own.size() + 2 * (K - 1); }

std::set<std::string> words(const std::vector<std::string>& texts) {
    std::set<std::string> w;
    for (const std::string& t : texts) {
        const std::string other = rc(t);
        for (size_t i = 0; i + K <= t.size(); ++i) w.insert(std::min(t.substr(i, K), other.substr(t.size() - K - i, K)));
    }
    return w;
}

void records() {
    std::mt19937 g(11);
    size_t gone = 0, parts = 0, sitesSeen = 0, rowsSeen = 0;
    for (int round = 0; round < 400; ++round) {
        std::vector<std::string> s;
        const size_t n = 2 + g() % 4;
        for (size_t i = 0; i < n; ++i) {
            std::string t = letters(g, 60 + g() % 300);
            for (size_t more = g() % 4; more > 0; --more) t += std::string(1 + g() % 30, 'N') + letters(g, 60 + g() % 300);
            s.push_back(t);
        }
        Book b(s);
        std::vector<mosaic::Kept> kept;
        std::vector<std::vector<std::pair<size_t, size_t>>> want(b.pieces.size());
        for (size_t i = 0; i < b.pieces.size(); ++i) {
            const size_t l = b.pieces[i].seq.size();
            want[i] = {{0, l}};
            if (i == 0 || g() % 2) continue;                  // one contig stays in any case
            want[i].clear();
            for (size_t at = g() % 2 ? 0 : g() % l; at < l;) {
                const size_t to = g() % 4 ? std::min(l, at + 1 + g() % 120) : l;
                if (g() % 3) want[i].push_back({at, to});
                at = to + 1 + g() % 60;
            }
            kept.push_back({i, want[i]});
            gone += want[i].empty();
            parts += want[i].size();
        }
        oneplace::Applied rows;
        for (size_t i = 0; i < b.pieces.size(); ++i)
            for (size_t from = g() % 40; from + 6 < b.pieces[i].seq.size(); from += 1 + g() % 80) {
                rows.editRows.push_back("SL\t" + b.pieces[i].seq.substr(from, 6) + "\t" + std::to_string(from) + "\t" + std::to_string(from + 6) + "\t6");
                rows.editPieces.push_back(i);
            }
        for (size_t i = 0; i < n; ++i)
            for (size_t at = g() % 40; at < b.scaffolds[i].size(); at += 1 + g() % 40) {
                if (b.scaffolds[i][at] == 'N') continue;
                certainty::Site y;
                y.record = i; y.position = at; y.written = b.scaffolds[i][at]; y.best = y.written; y.wrong = b.scaffolds[i][at];
                y.action = certainty::Action::Doubt;
                b.uncertain.push_back(y);
            }
        const auto before = b.pieces;
        const mosaic::Parted done = mosaic::part({}, {}, b.rec, kept);
        oneplace::follow(rows, done.moved);
        std::string why;
        expect(b.sound(&why), "the records are sound after contigs were left out: " + why);
        bool good = true;
        size_t now = 0;
        for (size_t i = 0; i < before.size(); ++i) {
            good = good && done.moved[i].size() == want[i].size();
            for (size_t j = 0; good && j < want[i].size(); ++j) {
                const auto& m = done.moved[i][j];
                good = m.from == static_cast<long>(want[i][j].first) && m.to == static_cast<long>(want[i][j].second) && m.from + m.shift == 0 &&
                       b.pieces[m.piece].seq == before[i].seq.substr(want[i][j].first, want[i][j].second - want[i][j].first);
            }
            now += want[i].size();
        }
        expect(good && now == b.pieces.size(), "every part that stays is a contig, letter by letter, and there is no other");
        for (const certainty::Site& y : b.uncertain) {
            expect(y.record < b.scaffolds.size() && y.position < b.scaffolds[y.record].size() && b.scaffolds[y.record][y.position] == static_cast<char>(y.wrong), "a base in doubt is the same letter");
            ++sitesSeen;
        }
        for (size_t i = 0; i < rows.editRows.size(); ++i) {
            const std::string& e = rows.editRows[i];
            const size_t t2 = e.find('\t', 3), t3 = e.find('\t', t2 + 1), t4 = e.find('\t', t3 + 1);
            const size_t from = std::stoul(e.substr(t2 + 1, t3 - t2 - 1)), to = std::stoul(e.substr(t3 + 1, t4 - t3 - 1));
            expect(to <= b.pieces[rows.editPieces[i]].seq.size() && e.substr(3, t2 - 3).find(b.pieces[rows.editPieces[i]].seq.substr(from, to - from)) != std::string::npos, "a row of the edit table names the same letters");
            ++rowsSeen;
        }
    }
    std::printf("  records: %zu contigs left out, %zu parts kept, %zu bases in doubt and %zu rows followed\n", gone, parts, sitesSeen, rowsSeen);
    expect(gone > 100 && parts > 500 && sitesSeen > 10000 && rowsSeen > 5000, "the rounds hold what they should");
}

struct Sample {                                               // contigs with their depths
    std::vector<std::string> texts;
    std::vector<double> depths;
    std::vector<char> stays;
    void add(const std::string& t, double depth, bool stay = false) { texts.push_back(t); depths.push_back(depth); stays.push_back(stay); }
    secondcopy::Answer ask(size_t least = 0) const {
        std::vector<secondcopy::Contig> c;
        for (size_t i = 0; i < texts.size(); ++i) c.push_back({&texts[i], depths[i], stays[i] != 0});
        return secondcopy::find(c, K, kReach, least);
    }
};

void rule() {
    std::mt19937 g(5);
    const std::string A = letters(g, 40000), B = letters(g, 30000), own1 = letters(g, 900), own2 = letters(g, 700), other = letters(g, 9000);
    const auto genome = [&] { Sample s; s.add(A, 40); s.add(rc(B), 38); return s; };
    {
        Sample s = genome();                                  // what the engine made of a second strain: shared, own, shared, own, shared of another contig
        s.add(A.substr(5000, 9000) + own1 + A.substr(15000, 12000) + own2 + B.substr(100, 4000), 6);
        const secondcopy::Answer a = s.ask();
        expect(a.asked == 1 && a.copies.size() == 1 && a.copies[0].contig == 2, "the thin contig that repeats two others is found, also on the other strand");
        if (a.copies.size() == 1) {
            const auto& own = a.copies[0].own;
            expect(own.size() == 2 && s.texts[2].substr(own[0].first, own[0].second - own[0].first).find(own1) != std::string::npos &&
                   s.texts[2].substr(own[1].first, own[1].second - own[1].first).find(own2) != std::string::npos, "both own stretches stay, each for itself");
            expect(own.size() == 2 && around(own[0].second - own[0].first, own1) && around(own[1].second - own[1].first, own2) && a.copies[0].beside == 40, "with K - 1 letters on either side");
        }
        s.depths[2] = 21;
        expect(s.ask().copies.empty(), "above half of the depth it may stand in every cell");
        s.depths[2] = 6; s.stays[2] = 1;
        expect(s.ask().copies.empty(), "a plasmid or a circle is not asked");
    }
    {
        Sample s = genome();
        s.add(A.substr(5000, 9000), 5);
        const secondcopy::Answer a = s.ask();
        expect(a.copies.size() == 1 && a.copies[0].own.empty() && a.copies[0].repeated == 9000, "a contig without a letter of its own goes as a whole");
        std::string t = A.substr(5000, 9000);
        for (size_t at = 700; at < t.size(); at += 1000) t[at] = rc(t.substr(at, 1))[0];
        s.texts[2] = t;
        const secondcopy::Answer b = s.ask();
        expect(b.copies.size() == 1 && b.copies[0].own.size() == 9, "letters that differ do not hide it, and the words that hold them stay");
    }
    {
        Sample s = genome();                                  // the same stretch twice in the genome: each copy has the depth of one
        s.add(other + A.substr(5000, 9000) + letters(g, 2000), 36);
        expect(s.ask().copies.empty(), "a true repeat stays");
        s.depths[2] = 27;
        expect(s.ask().copies.empty(), "also where the depth sinks");
    }
    {
        Sample s = genome();                                  // a plasmid of few cells with a stretch of the chromosome
        s.add(other.substr(0, 5000) + A.substr(5000, 4000) + other.substr(5000), 4);
        expect(s.ask().asked == 1 && s.ask().copies.empty(), "a thin plasmid that has more of its own stays whole");
        s.texts[2] = other.substr(0, 5000) + A.substr(5000, 4000) + other.substr(5000, 500) + A.substr(20000, 2000);
        expect(s.ask().copies.empty(), "also where one shared stretch alone would go: less than half of it would be taken out");
        s.texts[2] = other.substr(0, 500) + A.substr(5000, 4000) + other.substr(5000, 500) + A.substr(20000, 2000);
        expect(s.ask().copies.size() == 1, "with little of its own it does not");
        s.texts[2] = other.substr(0, 1500) + A.substr(5000, 400) + other.substr(1500, 100);
        expect(s.ask().copies.empty(), "a short stretch stays where it is");
        s.texts[2] = other.substr(0, 100) + A.substr(5000, 400) + other.substr(1500, 100);
        expect(s.ask().copies.empty(), "less than a molecule is not taken out");
    }
    {
        Sample s = genome();                                  // the other strain is the larger half: nothing is thin
        const std::string all = A + B;
        s.add(all.substr(0, 60000) + letters(g, 3000), 20);
        s.add(all.substr(60000) + letters(g, 60000), 20);
        expect(s.ask().copies.empty(), "nothing goes when the main depth is that of the other strain");
        expect(Sample().ask().copies.empty(), "no contigs, no copies");
    }
    {
        Sample s;                                             // a library whose depths scatter: half is no proof there
        const double depth[] = {40, 90, 17, 60, 24, 75, 30, 12, 55, 100};
        for (const double d : depth) s.add(letters(g, 5000), d);
        s.add(s.texts[1].substr(500, 4000), 14);
        const secondcopy::Answer a = s.ask();
        expect(a.spread > 0.5 && a.thin < 14 && a.copies.empty(), "where the depths scatter, thin begins lower");
    }
}

void nothingLost() {
    std::mt19937 g(23);
    size_t copies = 0, taken = 0;
    for (int round = 0; round < 60; ++round) {
        Sample s;
        const std::string A = letters(g, 6000 + g() % 6000), B = letters(g, 6000 + g() % 6000);
        s.add(A, 30 + g() % 10);
        s.add(B, 30 + g() % 10);
        for (size_t c = 1 + g() % 3; c > 0; --c) {            // thin contigs of shared and own stretches in any order, with letters that differ, and N
            std::string t;
            for (size_t j = 1 + g() % 7; j > 0; --j) {
                const std::string& of = g() % 2 ? A : B;
                if (g() % 3 == 0) t += letters(g, 1 + g() % 900);
                else { const std::string x = of.substr(g() % 3000, 200 + g() % 2800); t += g() % 2 ? x : rc(x); }
            }
            for (size_t e = g() % 4; e > 0; --e) t[g() % t.size()] = "ACGTN"[g() % 5];
            s.add(t, 2 + g() % 8);
        }
        const size_t least = round % 2 ? 200 : 0;
        const secondcopy::Answer a = s.ask(least);
        std::vector<std::string> left;
        std::set<size_t> gone;
        for (const secondcopy::Copy& c : a.copies) {
            gone.insert(c.contig);
            size_t stays = 0, end = 0;
            for (const auto& o : c.own) { left.push_back(s.texts[c.contig].substr(o.first, o.second - o.first)); stays += o.second - o.first; expect(o.first >= end && o.second >= o.first + std::max<size_t>(least, 1), "the parts stand one behind the other, each long enough"); end = o.second; }
            expect(c.repeated + stays == s.texts[c.contig].size() && c.repeated > kReach, "what is taken out is counted");
            taken += c.repeated;
        }
        copies += gone.size();
        for (size_t i = 0; i < s.texts.size(); ++i) if (!gone.count(i)) left.push_back(s.texts[i]);
        std::set<std::string> before = words(s.texts);
        for (const std::string& w : words(left)) before.erase(w);
        size_t lost = 0;
        for (const std::string& w : before) lost += w.find('N') == std::string::npos;
        expect(lost == 0, "every word of the contigs is still there");
    }
    std::printf("  nothing lost: %zu thin contigs taken apart, %zu letters taken out\n", copies, taken);
    expect(copies > 40, "the rounds hold what they should");
}

void witness() {
    std::mt19937 g(41);
    const std::string A = letters(g, 40000), own1 = letters(g, 600), own2 = letters(g, 800), thin = own1 + A.substr(9000, 6000) + own2;
    const auto asked = [&](const std::string& name, const std::vector<std::string>& texts, const std::vector<double>& depths, const std::vector<std::pair<std::string, double>>& sample) {
        Sample s;
        for (size_t i = 0; i < texts.size(); ++i) s.add(texts[i], depths[i]);
        std::vector<secondcopy::Contig> c;
        for (size_t i = 0; i < texts.size(); ++i) c.push_back({&s.texts[i], depths[i], false});
        const secondcopy::Answer a = s.ask();
        expect(a.copies.size() == 1, "by its text and its depth the contig is asked about: " + name);
        if (a.copies.empty()) return false;
        const auto lib = reads(g, name, sample);
        const secondcopy::Seen one = secondcopy::look(c, a, lib, 1)[0], three = secondcopy::look(c, a, lib, 3)[0];
        expect(one.here == three.here && one.beside == three.beside && one.here > 0, "the same counts with one thread and with three");
        std::printf("  %s: %.0f of the text, %.0f beside it\n", name.c_str(), one.here, one.beside);
        return one.once(a.copies[0], depths[a.copies[0].contig]);
    };
    expect(asked("strain", {A, thin}, {30, 6}, {{A, 40}, {letters(g, 3000) + thin + letters(g, 3000), 8}}), "a strain at a fifth of the depth: its text is shown once and a little");
    // The genome holds the stretch twice; around the second place few molecules were read.
    expect(!asked("repeat", {A, thin}, {30, 9}, {{A, 40}, {A.substr(9000, 6000), 40}, {thin, 0.5}, {own1, 12}, {own2, 12}}), "a true repeat in a thin place: the reads show its text twice");
    const std::string B = letters(g, 40000);
    expect(asked("whole", {B, A.substr(9000, 6000), thin}, {30, 30, 6}, {{A, 40}, {B, 40}, {thin, 8}}), "also where a deeper contig is repeated from end to end");
}

void step() {
    std::mt19937 g(31);
    const std::string A = letters(g, 30000), own = letters(g, 900), little = letters(g, 40);
    const std::string thin = A.substr(2000, 6000) + own + A.substr(9000, 5000) + little + A.substr(20000, 7000);
    UnitigGraph graph;
    graph.setK(K);
    const std::vector<certainty::Library> lib = reads(g, "step", {{A, 40}, {thin, 6}});
    for (const char* mode : {"0", "2", "1"}) {
        setenv("TESSERACT_SECOND_COPY", mode, 1);
        Book b({A, thin});
        b.covs = {40, 5};
        b.pieces[0].cov = 40;
        b.pieces[1].cov = 5;
        b.rec.graph = &graph;
        oneplace::Applied placed;
        std::vector<late::Piece> behind;
        late::Task t;
        t.records = &b.rec; t.placed = &placed; t.behind = &behind; t.threads = 2; t.least = 200; t.libraries = lib;
        const late::Done d = late::run(t, late::modes());
        std::string why;
        expect(b.sound(&why), "the records are sound: " + why);
        const std::vector<std::string> now = b.texts();
        if (*mode != '1') { expect(now == std::vector<std::string>({A, thin}) && behind.empty() && !d.wrote(), "off and log only change nothing"); continue; }
        expect(now.size() == 3 && now[0] == A && now[1].find(own) != std::string::npos && around(now[1].size(), own), "the long own stretch is a contig");
        expect(now.size() == 3 && now[2].find(little) != std::string::npos && now[2].size() == t.least, "the short one too, with as many letters around it as a contig has to have");
        expect(d.copy.whole.size() == 1 && d.copy.whole[0].text == thin && secondcopy::names(d.copy)[0] == "COPY_1_length_18940_cov_5.0000", "and the whole contig in the file of its own");
        expect(!secondcopy::json(d.copy).empty() && secondcopy::html(d.copy).find("second_copies.fasta") != std::string::npos, "the report says it");
    }
    {
        Book b({A, thin});
        b.pieces[0].cov = 40;
        b.pieces[1].cov = 5;
        b.rec.graph = &graph;
        oneplace::Applied placed;
        const secondcopy::Result none = secondcopy::run(b.rec, placed, {}, 2, 1, 0, 200);
        expect(!none.wrote() && b.texts() == std::vector<std::string>({A, thin}), "without reads nobody can tell, and the contig stays");
    }
    unsetenv("TESSERACT_SECOND_COPY");
    size_t n = 0;
    const auto value = [&](const rules::Rule* r) { for (size_t i = 0; i < n; ++i) if (!std::strcmp(r[i].flag, "TESSERACT_SECOND_COPY")) return std::string(r[i].value); return std::string("-"); };
    const rules::Rule* isolate = rules::table(n);
    expect(value(isolate) == "1", "an isolate asks");
    const rules::Rule* meta = rules::metaTable(n);
    expect(value(meta) == "0", "--meta does not: there two strains are two genomes");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    records();
    rule();
    nothingLost();
    witness();
    step();
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
    return finish("test_second_copy");
}
