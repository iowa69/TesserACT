// The last question to the known links (TESSERACT_LAST_LINKS; src/isolate/last_links.h, src/link_tips.h) on the records of a finished assembly.
//
//   1. tied(): which pairs of contig ends a gap of a scaffold ties, and which not;
//   2. follow(): what the books of the second layer say about places stays true when the step behind it joins, turns or shortens the pieces;
//   3. on read files, in a genome with stretches that stand twice, from which the judge learns: two neighbours whose tips lie on each other but hold
//      wrong letters are joined, letter by letter as the genome, with a sound set of records, one row in the edit table, and no gap. The same two without a
//      scaffold that ties them stay as they are. So do neighbours whose shared letters differ in one that the reads of both places show, and two that
//      share a unit of a row that holds one unit more, though many reads go from the one into the other;
//   4. the solvers are asked again as well: of what they name, a known link is written and nothing else;
//   5. log only, or pairs that cannot be used: nothing changes. The result does not depend on the number of threads.
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "record_book.h"
#include "last_links.h"
#include "late_steps.h"
#include "steady_draws.h"

#include <filesystem>
#include <fstream>
#include <random>
#include <set>

using namespace v3r;
using namespace ts;
using book::Book;
using secondlayer::Books;
using secondlayer::Decided;
using secondlayer::Join;

namespace {

std::string file(const std::string& name) {
    static const std::filesystem::path dir = std::filesystem::temp_directory_path() / ("last_links_" + std::to_string(std::random_device{}()));
    std::filesystem::create_directories(dir);
    return (dir / name).string();
}

std::string letters(std::mt19937& g, size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; }
char otherThan(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

std::string every(const Book& b) {                            // what the files are made of
    std::string s;
    for (size_t i = 0; i < b.scaffolds.size(); ++i) s += b.scaffolds[i] + b.tags[i] + std::to_string(b.covs[i]) + "\n";
    for (const EmitPiece& p : b.pieces) s += p.seq + p.tag + std::to_string(p.cov) + "/" + std::to_string(p.objBegin) + "\n";
    for (const certainty::Site& y : b.uncertain) s += std::to_string(y.record) + ":" + std::to_string(y.position) + y.best + std::to_string(y.wrong) + "\n";
    return s;
}

void ties() {
    std::mt19937 g(3);
    const std::string gap(10, 'N'), a = letters(g, 80), b = letters(g, 80), c = letters(g, 80), d = letters(g, 80);
    using Pairs = std::vector<std::pair<int, int>>;
    Book two({a + gap + b, c, d});
    expect(lastlinks::tied(two.rec) == Pairs{{1, 2}}, "the two contigs of a scaffold, and no others");
    Book four({a + gap + b + gap + c + gap + d});
    expect(lastlinks::tied(four.rec) == Pairs({{1, 2}, {3, 4}, {5, 6}}), "each with the next");
    four.pieces[1].drop = 1;
    expect(lastlinks::tied(four.rec) == Pairs({{3, 4}}), "a contig that is not written stands between its neighbours");
    four.pieces[1].drop = 0;
    four.pieces[2].cutFrontSeq = four.pieces[2].seq.substr(0, 5);
    expect(lastlinks::tied(four.rec) == Pairs({{1, 2}, {5, 6}}), "letters that the trim took from an end stand between them");
}

void books() {
    Books layer, later;
    const auto entry = [](size_t piece, size_t at, size_t length, bool grows, bool exact = true) { secondlayer::Entry e; e.piece = piece; e.at = at; e.length = length; e.join.grows = grows; e.join.exact = exact; return e; };
    layer.entries = {entry(0, 100, 20, false), entry(1, 90, 9, true), entry(1, 1, 7, true), entry(2, 50, 0, false), entry(2, 95, 4, true), entry(0, 0, 0, false, false)};
    layer.joins = 2; layer.links = 1; layer.grown = 3; layer.grownLetters = 10 + 8 + 5;
    layer.blanks = {{0, 105, false}, {1, 95, true}, {1, 3, false}, {2, 97, false}};
    later.joins = 1;
    // Piece 0 (200 letters) goes whole into piece 0; piece 1 (100) is turned, without its last 5 letters, which stood at the join; piece 2 loses all behind letter 90.
    later.moved = {{0, 1, 0, 0, 200}, {0, -1, 300, 0, 95}, {1, 1, 0, 0, 90}};
    secondlayer::follow(layer, later);
    expect(layer.joins == 2 && layer.links == 1 && layer.grown == 2 && layer.grownLetters == 5 + 8, "a grown end that lost letters counts those it has, one without any is not counted");
    const auto stands = [&](size_t i, size_t piece, size_t at, size_t length) { const auto& e = layer.entries[i]; return e.piece == piece && e.at == at && e.length == length; };
    expect(stands(0, 0, 100, 20) && stands(1, 0, 206, 5) && stands(2, 0, 293, 8) && stands(3, 1, 50, 0) && !layer.entries[4].open.empty(), "each where its letters stand now");
    expect(layer.blanks.size() == 2 && layer.blanks[0].piece == 0 && layer.blanks[0].at == 105 && layer.blanks[1].at == 297, "and the open letters that are left");
    const size_t joins = layer.joins;
    secondlayer::follow(layer, Books());
    expect(layer.joins == joins && layer.blanks.size() == 2, "a step that wrote nothing moves nothing");
}

// A genome with ten stretches that stand twice, sequenced 20-fold, and the contigs of its places.
struct Sample {
    std::mt19937 g{77};
    std::string genome, unit, spacer;
    std::vector<certainty::Library> lib{{file("r_1.fq"), file("r_2.fq"), false}};
    std::vector<std::string> wide;                            // four parts, each with places to learn from
    std::string variant, other;                               // one stretch, but for a letter
    Sample() {
        std::vector<std::string> twice;
        for (int i = 0; i < 10; ++i) twice.push_back(letters(g, 60 + 12 * static_cast<size_t>(i)));
        for (int part = 0; part < 4; ++part) {
            std::string s = letters(g, 1500);
            for (int i = 0; i < 5; ++i) s += twice[static_cast<size_t>((5 * part + i) % 10)] + letters(g, 2600);
            wide.push_back(s);
        }
        unit = letters(g, 70);
        spacer = letters(g, 55);
        variant = letters(g, 80);
        other = variant;
        other[40] = otherThan(other[40]);
        // part 0, part 1: plain neighbours. part 1, part 2: a row of three units, longer than a read. part 2, part 3: two variants of one stretch.
        genome = wide[0] + wide[1] + unit + spacer + unit + spacer + unit + wide[2] + variant + letters(g, 90) + other + wide[3];
        std::ofstream one(file("r_1.fq")), two(file("r_2.fq"));
        draws::normal_distribution<double> length(340, 40);
        for (size_t n = 0; n < 20 * genome.size() / 300; ++n) {
            const size_t l = static_cast<size_t>(std::max(160.0, length(g)));
            std::string f = genome.substr(g() % (genome.size() - l), l);
            if (g() & 1) f = rc(f);
            std::string r[2] = {f.substr(0, 150), rc(f).substr(0, 150)}, q[2] = {std::string(150, 'F'), std::string(150, 'F')};
            for (int k = 0; k < 2; ++k)
                for (size_t x = 0; x < 150; ++x) if (g() % 1000 == 0) { r[k][x] = otherThan(r[k][x]); q[k][x] = '-'; }
            one << "@r" << n << "\n" << r[0] << "\n+\n" << q[0] << "\n";
            two << "@r" << n << "\n" << r[1] << "\n+\n" << q[1] << "\n";
        }
    }
    // Part 0 goes 25 letters into part 1, and part 1 begins 15 letters before its start: 40 letters shared, and the outermost ones of both are wrong.
    std::vector<std::string> contigs() const {
        std::string a = wide[0] + wide[1].substr(0, 25), b = wide[0].substr(wide[0].size() - 15) + wide[1] + unit;
        for (const size_t back : {1, 3, 4, 7}) a[a.size() - back] = otherThan(a[a.size() - back]);
        for (const size_t at : {0, 2, 5}) b[at] = otherThan(b[at]);
        return {a, b, unit + spacer + unit + wide[2] + variant, other + wide[3]};      // the third begins with the second unit of the row, and the second ends with the first
    }
    std::string joined() const { return wide[0] + wide[1] + unit; }
};

Book bookOf(const Sample& s, bool tied) {
    const auto c = s.contigs();
    const std::string gap(10, 'N');
    Book b(tied ? std::vector<std::string>{c[0] + gap + c[1] + gap + c[2] + gap + c[3]} : c);
    certainty::Site y;                                        // one of the wrong letters is known to be doubtful, and shown small
    y.position = c[0].size() - 7;
    y.written = y.best = c[0][y.position];
    y.action = certainty::Action::Mask;
    y.wrong = 0.4;
    b.uncertain.push_back(y);
    return b;
}

Books ask(const Sample& s, Book& b, int mode = 1, int threads = 2, oneplace::Applied* rows = nullptr, bool pairs = true) {
    oneplace::Applied none;
    static UnitigGraph graph;
    b.rec.graph = &graph;
    std::vector<late::Piece> behind;
    late::Task t;
    t.records = &b.rec; t.placed = rows ? rows : &none; t.behind = &behind; t.libraries = s.lib; t.threads = threads; t.least = 100; t.pairs = pairs;
    late::Modes m;
    m.links = mode;
    return late::run(t, m).links;
}

void tips(const Sample& s) {
    const auto before = secondlayer::voter();                 // the solvers name nothing: what is joined is joined by the letters of both tips
    secondlayer::voter() = [](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) { return Decided(); };
    Book b = bookOf(s, true);
    oneplace::Applied rows;
    const Books done = ask(s, b, 1, 2, &rows);
    std::string why;
    expect(b.sound(&why), "the records are sound: " + why);
    const auto texts = b.texts();
    expect(done.joins == 1 && done.links == 0 && done.gapsClosed == 1 && texts.size() == 3, "one of the three gaps is closed: " + std::to_string(done.joins));
    expect(!texts.empty() && texts[0] == s.joined(), "and the contig is the genome, letter by letter");
    expect(rows.editRows.size() == 1 && rows.editRows[0].find(":rule=last_overlap\t") != std::string::npos, "one row in the edit table");
    expect(b.uncertain.empty(), "a doubt about a letter that the other contig knows better is gone");
    Book eight = bookOf(s, true);
    ask(s, eight, 1, 8);
    expect(every(eight) == every(b), "eight threads give the same");

    Book apart = bookOf(s, false);
    const std::string as = every(apart);
    expect(ask(s, apart).joins == 0 && every(apart) == as, "without a scaffold that ties them the same ends stay as they are");
    Book log = bookOf(s, true);
    const std::string was = every(log);
    expect(!ask(s, log, 2).wrote() && every(log) == was, "log only");
    expect(!ask(s, log, 0).wrote() && every(log) == was, "off");
    expect(!ask(s, log, 1, 2, nullptr, false).wrote() && every(log) == was, "pairs that cannot be used");
    secondlayer::voter() = [](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        Decided d;
        Join j;
        j.a = 1; j.b = 7; j.exact = true; j.p = j.sure = 0.999; j.reason = "all agree";
        d.joins = {j};
        return d;
    };
    expect(!ask(s, log).wrote() && every(log) == was, "the solvers name another neighbour, which no scaffold ties: neither is joined");
    secondlayer::voter() = before;
}

void solvers(const Sample& s) {
    const auto before = secondlayer::voter();
    const auto exact = [](int a, int b) { Join j; j.a = a; j.b = b; j.gap = 0; j.exact = true; j.p = j.sure = 0.999; j.reason = "all agree"; return j; };
    secondlayer::voter() = [&](const oneplace::Written& now, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        Decided d;
        d.joins = {exact(1, 2), exact(5, 6), exact(3, 8)};
        Join l = exact(0, 7);
        l.exact = false;
        d.links = {l};
        expect(now.texts.size() == 5, "they see the contigs as they are");
        return d;
    };
    std::mt19937 g(5);
    std::vector<std::string> c;
    for (int i = 0; i < 5; ++i) c.push_back(letters(g, 400));
    Book b({c[0] + std::string(20, 'N') + c[1], c[2], c[3], c[4]});
    oneplace::Applied rows;
    const Books done = ask(s, b, 1, 2, &rows);
    std::string why;
    expect(done.joins == 1 && done.links == 0 && done.grown == 0 && b.sound(&why) && std::set<std::string>(b.scaffolds.begin(), b.scaffolds.end()) == std::set<std::string>({c[0] + c[1], c[2], c[3], c[4]}), "the known link alone is written " + why);
    expect(rows.editRows.size() == 1 && rows.editRows[0].find(":rule=last_links\t") != std::string::npos, "with a name of its own in the edit table");
    secondlayer::voter() = before;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
    setenv("TESSERACT_LAYER_BAR", "5", 1);
    ties();
    books();
    const Sample s;
    solvers(s);
    tips(s);
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
    return finish("test_last_links");
}
