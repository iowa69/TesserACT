// The late steps together (src/late_steps.h, src/mosaic_open.h): repair, second layer and circles on the records of a finished assembly.
//
//   1. parting: random assemblies with scaffolds, circles and plasmid groups, random places: every table still speaks of the same bases, no
//      letter is lost, every base in doubt and every row of the edit table names the letter it named before; a circle that was cut is none;
//   2. the repair on read files: the contig that exists nowhere is opened, the letters around are judged again, log only changes nothing,
//      any mishap changes nothing;
//   3. the layer behind it cannot close the place again, nor lead another contig into it, by a join or by a link; the right join is written;
//   4. all together: with every switch off or on log nothing changes; the circles come last;
//   5. a contig that gets the letters of its own copy: what only it had shown of the other copy is written as a short piece of the graph.
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "record_book.h"
#include "late_steps.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <random>

using namespace v3r;
using namespace ts;
using book::Book;
using secondlayer::Decided;
using secondlayer::Join;

namespace {

std::string file(const std::string& name) {
    static const std::filesystem::path dir = std::filesystem::temp_directory_path() / ("late_steps_" + std::to_string(std::random_device{}()));
    std::filesystem::create_directories(dir);
    return (dir / name).string();
}

std::string letters(std::mt19937& g, size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; }

std::string every(const Book& b) {                            // what the files are made of
    std::string s;
    for (size_t i = 0; i < b.scaffolds.size(); ++i) s += b.scaffolds[i] + b.tags[i] + std::to_string(b.covs[i]) + "/" + std::to_string(b.blocks[i]) + "/" + std::to_string(b.phases[i]) + "\n";
    for (const EmitPiece& p : b.pieces) s += p.seq + p.tag + std::to_string(p.cov) + "/" + std::to_string(p.objBegin) + "\n";
    for (const certainty::Site& y : b.uncertain) s += std::to_string(y.record) + ":" + std::to_string(y.position) + y.best + "\n";
    for (const p2::RecordRow& r : b.stage.rows) s += std::to_string(r.piece) + r.verdict + r.topology + r.edit + std::to_string(r.lenAfter) + "\n";
    return s;
}

void parting() {
    std::mt19937 g(7);
    size_t cutsMade = 0, circles = 0, sitesSeen = 0, rowsSeen = 0;
    for (int round = 0; round < 300; ++round) {
        std::vector<std::string> s;
        const size_t n = 1 + g() % 5;
        for (size_t i = 0; i < n; ++i) {
            std::string t = letters(g, 40 + g() % 300);
            for (size_t more = g() % 3; more > 0; --more) t += std::string(1 + g() % 30, 'N') + letters(g, 40 + g() % 300);
            s.push_back(t);
        }
        Book b(s);
        b.rec.groups = 0;
        for (size_t i = 0; i < n; ++i) {                      // the last ones are plasmids, single ones are circles
            const bool plasmid = i > 0 && g() % 2;
            if (plasmid || (i > 0 && b.blocks[i - 1] > 0)) b.blocks[i] = ++b.rec.groups;
            const bool ring = b.scaffolds[i].find('N') == std::string::npos && g() % 2;
            b.tags[i] = (b.blocks[i] ? "_plas_" + std::to_string(b.blocks[i]) : std::string("_chr")) + (ring ? "_circular" : "");
            for (EmitPiece& p : b.pieces) if (p.scaffold == i) p.tag = b.tags[i];
            if (ring) ++b.stage.st.writtenCircular;
        }
        for (p2::RecordRow& r : b.stage.rows) {
            const bool ring = b.pieces[r.piece].tag.find("_circular") != std::string::npos;
            r.topology = ring ? "circular" : "linear";
            r.verdict = ring ? "verified" : "-";
        }
        const size_t circlesBefore = b.stage.st.writtenCircular;
        // a base in doubt at some places: its letter is noted in `wrong`, which nobody touches
        for (size_t i = 0; i < n; ++i)
            for (size_t at = g() % 40; at < b.scaffolds[i].size(); at += 1 + g() % 40) {
                if (b.scaffolds[i][at] == 'N') continue;
                certainty::Site y;
                y.record = i; y.position = at; y.written = b.scaffolds[i][at]; y.best = y.written; y.wrong = b.scaffolds[i][at];
                y.action = certainty::Action::Doubt;
                b.uncertain.push_back(y);
            }
        oneplace::Applied rows;
        for (size_t i = 0; i < b.pieces.size(); ++i) {
            const size_t l = b.pieces[i].seq.size(), from = g() % (l - 8);
            rows.editRows.push_back("SL\t" + b.pieces[i].seq.substr(from, 6) + "\t" + std::to_string(from) + "\t" + std::to_string(from + 6) + "\t6");
            rows.editPieces.push_back(i);
        }
        std::vector<std::pair<size_t, size_t>> cuts;
        std::vector<mosaic::Change> changes;
        std::vector<char> cut(b.pieces.size(), 0);
        for (size_t i = 0; i < b.pieces.size(); ++i) {
            for (size_t k = g() % 3; k > 0; --k) { cuts.push_back({i, 10 + g() % (b.pieces[i].seq.size() - 20)}); cut[i] = 1; }
            if (g() % 3 == 0) { const size_t at = g() % b.pieces[i].seq.size(); changes.push_back({i, at, rc(std::string(1, b.pieces[i].seq[at]))[0]}); }
        }
        std::vector<std::string> whole;
        for (const EmitPiece& p : b.pieces) whole.push_back(p.seq);
        for (const mosaic::Change& c : changes) whole[c.piece][c.at] = c.letter;
        const auto oldPieces = b.pieces;
        const mosaic::Parted done = mosaic::part(cuts, changes, b.rec);
        oneplace::follow(rows, done.moved);
        std::string why;
        expect(b.sound(&why), "the records are sound after parting: " + why);
        bool kept = done.moved.size() == whole.size(), linear = true;
        for (size_t i = 0; i < whole.size() && kept; ++i) {
            std::string again;
            for (const auto& m : done.moved[i]) {
                const EmitPiece& p = b.pieces[m.piece];
                again += p.seq;
                kept = kept && static_cast<long>(p.seq.size()) == m.to - m.from;
                if (cut[i]) linear = linear && p.tag.find("_circular") == std::string::npos && p.tag.find("_plas_") == std::string::npos;
                else kept = kept && (p.tag.find("_circular") == std::string::npos) == (oldPieces[i].tag.find("_circular") == std::string::npos);
            }
            kept = kept && again == whole[i];
        }
        expect(kept, "every contig is there, letter by letter");
        expect(linear, "a part has neither the name of a circle nor a plasmid group");
        size_t lost = 0;
        for (size_t i = 0; i < oldPieces.size(); ++i) lost += cut[i] && oldPieces[i].tag.find("_circular") != std::string::npos;
        expect(b.stage.st.writtenCircular + lost == circlesBefore && done.circles == lost, "the count of circles");
        for (const p2::RecordRow& r : b.stage.rows) expect((r.topology == "linear") == (b.pieces[r.piece].tag.find("_circular") == std::string::npos), "the row and the name agree on the circle");
        for (const certainty::Site& y : b.uncertain) {
            expect(y.record < b.scaffolds.size() && y.position < b.scaffolds[y.record].size() && b.scaffolds[y.record][y.position] == static_cast<char>(y.wrong), "a base in doubt is the same letter");
            ++sitesSeen;
        }
        for (size_t i = 0; i < rows.editRows.size(); ++i) {
            const std::string& e = rows.editRows[i];
            const size_t t2 = e.find('\t', 3), t3 = e.find('\t', t2 + 1), t4 = e.find('\t', t3 + 1);
            const size_t from = std::stoul(e.substr(t2 + 1, t3 - t2 - 1)), to = std::stoul(e.substr(t3 + 1, t4 - t3 - 1));
            const std::string now = b.pieces[rows.editPieces[i]].seq.substr(from, to - from);
            const std::string named = e.substr(3, t2 - 3);    // a row over a cut has a part on both sides
            bool same = false;
            for (size_t off = 0; off + now.size() <= named.size(); ++off) {
                size_t differ = 0;
                for (size_t k = 0; k < now.size(); ++k) differ += now[k] != named[off + k];
                same = same || differ <= 1;
            }
            expect(to > from && to <= b.pieces[rows.editPieces[i]].seq.size() && same, "a row of the edit table names the same letters");
            ++rowsSeen;
        }
        cutsMade += cuts.size();
        circles += lost;
    }
    std::printf("  parting: %zu places, %zu circles opened, %zu bases in doubt and %zu rows followed\n", cutsMade, circles, sitesSeen, rowsSeen);
    expect(cutsMade > 300 && circles > 20, "the rounds hold what they should");
    oneplace::Applied counted;                                // the last column is a count, not always the length of the stretch
    counted.editRows = {"X\ty\t10\t20\t3", "X\ty\t30\t40\t3"};
    counted.editPieces = {0, 0};
    oneplace::follow(counted, {{{0, 1, 0, 0, 34}, {1, 1, -34, 34, 90}}});
    expect(counted.editRows == std::vector<std::string>({"X\ty\t10\t20\t3", "X\ty\t30\t34\t4", "X\ty\t0\t6\t6"}) && counted.editPieces == std::vector<size_t>({0, 0, 1}),
           "a row that stays whole keeps its count, a parted one counts its letters");
    Book b({"ACGTACGTAC"});
    bool thrown = false;
    try { mosaic::part({{0, 10}}, {}, b.rec); } catch (const std::logic_error&) { thrown = true; }
    expect(thrown, "a place outside the contig is an error");
}

// A W X and Y W R with W shorter than a molecule, at 10-fold, and a long ordinary stretch from which the step learns.
struct Sample {
    std::mt19937 g{101};
    std::string plain = letters(g, 120000), A = letters(g, 3000), X = letters(g, 3000), Y = letters(g, 3000), R = letters(g, 3000), W = letters(g, 160);
    std::vector<certainty::Library> lib{{file("m_1.fq"), file("m_2.fq"), false}};
    Sample() { write("m", {plain, A + W + X, Y + W + R}); }
    void write(const std::string& name, const std::vector<std::string>& texts) {
        std::ofstream one(file(name + "_1.fq")), two(file(name + "_2.fq"));
        int n = 0;
        for (const std::string& t : texts) {
            std::normal_distribution<double> wide(380, 50);
            for (size_t i = 0; i < t.size() / 30; ++i) {
                const size_t l = static_cast<size_t>(std::max(160.0, wide(g)));
                std::string f = t.substr(g() % (t.size() - l), l);
                if (g() & 1) f = rc(f);
                std::string r[2] = {f.substr(0, 150), rc(f).substr(0, 150)};
                std::string q[2] = {std::string(150, 'F'), std::string(150, 'F')};
                for (int k = 0; k < 2; ++k)
                    for (size_t x = 0; x < 150; ++x) if (g() % 1000 == 0) { r[k][x] = r[k][x] == 'A' ? 'C' : 'A'; q[k][x] = '-'; }
                one << "@r" << n << "\n" << r[0] << "\n+\n" << q[0] << "\n";
                two << "@r" << n++ << "\n" << r[1] << "\n+\n" << q[1] << "\n";
            }
        }
    }
};

mosaic::Opened open(Book& b, int mode, const std::vector<certainty::Library>& lib) {
    oneplace::Applied rows;
    return mosaic::open(b.rec, rows, lib, 2, mode, 100);
}

void repair(const Sample& s) {
    setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
    const std::string wrong = s.A + s.W + s.R;
    Book log({s.plain, wrong, s.X, s.Y});
    const std::string as = every(log);
    open(log, 2, s.lib);
    expect(every(log) == as, "log only: the assembly stays as it was");
    open(log, 1, {{file("none_1.fq"), file("none_2.fq"), false}});
    expect(every(log) == as, "reads that are not there: the same");

    Book b({s.plain, wrong, s.X, s.Y});
    b.tags[1] = b.pieces[1].tag = "_chr_circular";
    b.stage.rows[1].topology = "circular";
    b.stage.st.writtenCircular = 1;
    const mosaic::Opened o = open(b, 1, s.lib);
    std::string why;
    expect(o.opened == 1 && o.circles == 1 && b.scaffolds.size() == 5 && b.sound(&why), "the contig that exists nowhere is opened: " + why);
    bool found = false, any = false;
    for (const std::string& t : b.scaffolds)
        if (t.compare(0, 3000, s.A) == 0) for (const std::string& u : b.scaffolds) found = found || t + u == wrong;
    for (const std::string& t : b.tags) any = any || t.find("_circular") != std::string::npos;
    expect(found && !any && b.stage.st.writtenCircular == 0, "between its two sides, and it is no circle");
    Book right({s.plain, s.A + s.W + s.X, s.Y + s.W + s.R});
    const std::string good = every(right);
    expect(!open(right, 1, s.lib).wrote() && every(right) == good, "right contigs: nothing changes");
}

Join join(int a, int b) { Join j; j.a = a; j.b = b; j.exact = true; j.p = 0.999; return j; }
Join link(int a, int b, int gap) { Join j; j.a = a; j.b = b; j.gap = gap; j.exact = false; j.p = 0.99; j.spread = 20; return j; }

void layer(const Sample& s) {
    setenv("TESSERACT_MOSAIC", "1", 1);
    UnitigGraph graph;
    // The contigs as the repair leaves them: A | W R, and X, Y. The vote wants to close the place again, and to join A with W X, which is right.
    const std::vector<std::string> contigs{s.plain, s.Y, s.A, s.W + s.R, s.W + s.X};
    const auto run = [&](std::vector<Join> joins, std::vector<Join> links) {
        secondlayer::voter() = [=](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
            Decided d;
            d.joins = joins;
            d.links = links;
            return d;
        };
        Book b(contigs);
        b.rec.graph = &graph;
        oneplace::Applied rows;
        const secondlayer::Books k = secondlayer::run(b.rec, {}, s.lib, 2, 1, rows);
        std::string why;
        expect(b.sound(&why), "the records are sound after the layer: " + why);
        return std::make_pair(k, b.scaffolds);
    };
    const auto has = [](const std::vector<std::string>& v, const std::string& t) { for (const std::string& x : v) if (x == t || x == rc(t)) return true; return false; };
    const auto closed = run({join(5, 6)}, {});                // A:R with (W R):L
    expect(!closed.first.wrote() && closed.first.twoTexts == 1 && closed.second == contigs, "the opened place is not closed again");
    const auto both = run({join(5, 6), join(3, 8)}, {});      // and Y with W X, which is just as wrong
    expect(!both.first.wrote() && both.first.twoTexts == 2, "nor is another contig led into it");
    const auto good = run({join(5, 8), join(3, 6)}, {});      // A W X, Y W R
    expect(good.first.joins == 2 && good.first.twoTexts == 0 && has(good.second, s.A + s.W + s.X) && has(good.second, s.Y + s.W + s.R), "the right joins are written");
    const auto mixed = run({join(5, 6)}, {link(3, 0, 50)});
    expect(mixed.first.joins == 0 && mixed.first.links == 1 && mixed.first.twoTexts == 1, "a join that is refused leaves the others as they are");
    setenv("TESSERACT_MOSAIC", "0", 1);
    expect(run({join(5, 6)}, {}).first.joins == 1, "with the repair off nobody asks");
    setenv("TESSERACT_MOSAIC", "1", 1);
    // A link over W: A - N - R, with the molecules of A going to X and those of R coming from Y.
    const std::vector<std::string> apart{s.plain, s.Y, s.A + s.W.substr(0, 60), s.W.substr(100) + s.R, s.X};
    secondlayer::voter() = [&](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) { Decided d; d.links = {link(5, 6, 40)}; return d; };
    Book b(apart);
    b.rec.graph = &graph;
    oneplace::Applied rows;
    const secondlayer::Books k = secondlayer::run(b.rec, {}, s.lib, 2, 1, rows);
    expect(!k.wrote() && k.twoTexts == 1 && b.scaffolds == apart, "a link between the two sides is refused too");
    unsetenv("TESSERACT_MOSAIC");
}

void together(const Sample& s) {
    UnitigGraph graph;
    const std::string wrong = s.A + s.W + s.R;
    const auto run = [&](int m, int l, int r, bool pairs = true) {
        setenv("TESSERACT_MOSAIC", std::to_string(m).c_str(), 1);
        setenv("TESSERACT_SECOND_LAYER", std::to_string(l).c_str(), 1);
        setenv("TESSERACT_RING_PROOF", std::to_string(r).c_str(), 1);
        Book b({s.plain, wrong, s.X, s.Y});
        b.covs[1] = b.pieces[1].cov = 30.123456789;
        b.rec.graph = &graph;
        oneplace::Applied placed;
        std::vector<late::Piece> behind{{s.X.substr(100, 100), 3}, {rc(s.W).substr(20, 90), 4}};
        const size_t before = behind.size();
        const std::string as = every(b);
        late::Task t;
        t.records = &b.rec; t.placed = &placed; t.behind = &behind; t.libraries = s.lib; t.threads = 2; t.least = 100; t.pairs = pairs;
        const late::Done d = late::run(t, late::modes());
        expect(d.wrote() || (every(b) == as && behind.size() == before), "nothing written: every record is what it was");
        return std::make_pair(d, b.scaffolds.size());
    };
    secondlayer::voter() = [&](const oneplace::Written& now, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        Decided d;                                            // A with the end of W R, wherever they stand
        int a = -1, w = -1;
        for (size_t i = 0; i < now.texts.size(); ++i) {
            if (now.texts[i].compare(0, 2900, s.A, 0, 2900) == 0 && now.texts[i].size() < 4000) a = static_cast<int>(i);
            else if (now.texts[i].size() < 4000 && now.texts[i].size() >= 2900 && now.texts[i].substr(now.texts[i].size() - 2900) == s.R.substr(100)) w = static_cast<int>(i);
        }
        if (a >= 0 && w >= 0) d.joins = {join(2 * a + 1, 2 * w)};
        return d;
    };
    expect(!run(0, 0, 0).first.wrote() && !run(2, 2, 2).first.wrote() && !run(2, 0, 0).first.wrote() && !run(0, 1, 1).first.wrote(), "off and log only write nothing");
    const auto all = run(1, 1, 1);
    expect(all.first.opened.opened == 1 && all.second == 5 && !all.first.layer.wrote() && all.first.layer.twoTexts == 1, "the layer sees the opened contigs and does not close them again");
    expect(!run(1, 1, 1, false).first.wrote(), "pairs that cannot be used: nothing is asked");
    for (const char* v : {"TESSERACT_MOSAIC", "TESSERACT_SECOND_LAYER", "TESSERACT_RING_PROOF"}) unsetenv(v);
    expect(late::shown(30.123456789) == 30.1235, "a depth as the files show it");
}

void otherCopy(Sample& s) {
    std::string copy = s.A;                                   // differs in every 120th letter
    for (size_t i = 60; i < copy.size(); i += 120) copy[i] = copy[i] == 'A' ? 'C' : 'A';
    std::string mixed = s.X + s.A + s.Y;
    mixed[3000 + 1500] = copy[1500];
    s.write("c", {s.plain, s.X + s.A + s.Y, s.R + copy + s.W + letters(s.g, 2000)});
    const std::string segment = rc(copy.substr(1400, 200)), corrected = s.plain.substr(500, 90) + "A" + s.plain.substr(591, 90);
    UnitigGraph graph;
    for (const std::string& t : {segment, corrected, s.R}) { Unitig u; u.seq = t; u.coverage = 7; graph.nodes.push_back(u); }
    setenv("TESSERACT_MOSAIC", "1", 1);
    for (const bool pieces : {true, false}) {
        Book b({s.plain, mixed, s.R});
        b.rec.graph = &graph;
        oneplace::Applied placed;
        std::vector<late::Piece> behind;
        late::Task t;
        t.records = &b.rec; t.placed = &placed; t.behind = &behind; t.threads = 2; t.least = 300; t.pieces = pieces;
        t.libraries = {{file("c_1.fq"), file("c_2.fq"), false}};
        const late::Done d = late::run(t, late::modes());
        expect(d.opened.rewritten == 1 && b.scaffolds[1] == s.X + s.A + s.Y, "the contig has the letters of its own copy");
        expect(pieces ? behind.size() == 1 && behind[0].text == segment && behind[0].depth == 7 : behind.empty(), "the other copy is written from the graph, unless the user has said how short a record may be");
    }
    unsetenv("TESSERACT_MOSAIC");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    parting();
    Sample s;
    repair(s);
    layer(s);
    together(s);
    otherCopy(s);
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
    return finish("test_late_steps");
}
