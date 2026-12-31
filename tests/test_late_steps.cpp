// The late steps together (src/late_steps.h, src/mosaic_open.h): repair, second layer and circles on the records of a finished assembly.
//
//   1. parting: random assemblies with scaffolds, circles and plasmid groups, random places: every table still speaks of the same bases, no
//      letter is lost, every base in doubt and every row of the edit table names the letter it named before; a circle that was cut is none;
//   2. the repair on read files: the contig that exists nowhere is opened, the letters around are judged again, log only changes nothing,
//      any mishap changes nothing; letters of a join that no read shows at an opened end are left out, all others stay;
//   3. the layer behind it cannot close the place again, nor lead another contig into it, by a join or by a link; the right join is written;
//   4. all together: with every switch off or on log nothing changes; the circles come last;
//   5. a contig that gets the letters of its own copy: what only it had shown of the other copy is written as a short piece of the graph;
//   6. TESSERACT_RING_TIED: a thin place where two texts meet, for which the odds do not reach 100 to 1. The contig stays, a claim that it is a
//      circle does not.
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "record_book.h"
#include "late_steps.h"
#include "steady_draws.h"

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
        std::vector<mosaic::Opening> cuts;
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
    {   // a cut beside unknown letters: no contig begins or ends with one, and none of them is shown as a letter
        const std::string s = letters(g, 300), other = letters(g, 80);
        Book u({s, other});
        const auto site = [&](size_t at, bool unknown) {
            certainty::Site y;
            y.record = 0; y.position = at; y.written = u.scaffolds[0][at]; y.placeholder = unknown; y.action = certainty::Action::Mask; y.wrong = 0.5;
            if (!unknown) y.best = y.written;
            u.uncertain.push_back(y);
        };
        for (const size_t at : {50u, 98u, 99u, 100u}) site(at, true);
        site(200, false);                                     // in doubt, but a letter of the reads
        const mosaic::Parted done = mosaic::part({{0, 100}, {0, 201}}, {}, u.rec);
        std::string why;
        std::set<std::string> now, want{s.substr(0, 98), s.substr(101, 100), s.substr(201), other};
        for (const EmitPiece& p : u.pieces) now.insert(p.seq);
        expect(u.sound(&why) && now == want && done.moved[0].size() == 3, "unknown letters beside a cut belong to neither part " + why);
        size_t unknown = 0, known = 0;
        for (const certainty::Site& y : u.uncertain) {
            unknown += y.placeholder && y.action == certainty::Action::Mask && y.position == 50;
            known += !y.placeholder && y.action == certainty::Action::Doubt && y.position + 1 == u.scaffolds[y.record].size() && u.scaffolds[y.record].back() == s[200];
        }
        expect(u.uncertain.size() == 2 && unknown == 1 && known == 1, "the others stay as they are, and a known letter at the new end is written");
    }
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
    void write(const std::string& name, const std::vector<std::string>& texts, const std::vector<double>& depths = {}) {
        std::ofstream one(file(name + "_1.fq")), two(file(name + "_2.fq"));
        int n = 0;
        for (size_t at = 0; at < texts.size(); ++at) {
            const std::string& t = texts[at];
            draws::normal_distribution<double> wide(380, 50);
            for (size_t i = 0; i < static_cast<size_t>((depths.empty() ? 10 : depths[at]) * static_cast<double>(t.size()) / 300); ++i) {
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

// Letters of a join at an opened end. L J R stands in the genome; the contig has it with two false letters at the start of R, those of another
// place, Y R'. The few molecules that show J lie with most of their letters in R. Once the contig is opened behind J they are laid there, and J, at
// the end of the left part, stands on no read any more.
void remainders(const Sample& s) {
    setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
    std::mt19937 g(13);
    const std::string L = letters(g, 3000), R = letters(g, 3000), Y = letters(g, 3000);
    std::string J = letters(g, 13), F = R;
    J.back() = Y.back() == 'G' ? 'T' : 'G';                   // the two texts part right behind it
    for (const size_t at : {2, 5}) F[at] = F[at] == 'A' ? 'C' : 'A';
    std::ofstream one(file("j_1.fq")), two(file("j_2.fq"));
    int n = 0;
    const auto molecule = [&](const std::string& t, size_t at, size_t length) {
        const std::string f = n % 2 ? rc(t.substr(at, length)) : t.substr(at, length), q(150, 'F');
        one << "@j" << n << "\n" << f.substr(0, 150) << "\n+\n" << q << "\n";
        two << "@j" << n++ << "\n" << rc(f).substr(0, 150) << "\n+\n" << q << "\n";
    };
    draws::normal_distribution<double> wide(380, 50);
    const auto cover = [&](const std::string& t, double depth) {       // at both ends, too
        for (size_t i = 0; i < static_cast<size_t>(depth * static_cast<double>(t.size()) / 300); ++i) {
            const size_t l = static_cast<size_t>(std::max(160.0, wide(g)));
            molecule(t, i < 6 ? 4 * i : i < 12 ? t.size() - l - 4 * (i - 6) : g() % (t.size() - l), l);
        }
    };
    cover(s.plain, 10); cover(L, 10); cover(R.substr(8), 10); cover(Y.substr(0, 2800), 10);
    const std::string right = L + J + R, other = Y + F;
    for (size_t i = 0; i < 3; ++i) molecule(right, L.size() - 18 - 3 * i, 380 + 10 * i);
    for (size_t i = 0; i < 6; ++i) molecule(other, Y.size() - 60 - 9 * i, 370 + 10 * i);
    one.close(); two.close();
    const std::vector<certainty::Library> lib{{file("j_1.fq"), file("j_2.fq"), false}};

    struct Seen { mosaic::Opened o; std::set<std::string> texts; std::vector<std::string> rows; std::string why; bool sound; };
    const auto graphOf = [](const std::vector<std::string>& texts) {
        UnitigGraph h;
        for (const std::string& t : texts) { Unitig u; u.seq = t; u.coverage = 10; h.nodes.push_back(u); }
        return h;
    };
    const UnitigGraph apart = graphOf({s.plain, L, F, Y}), through = graphOf({s.plain, rc(L.substr(2800) + J + F.substr(0, 200)), Y});
    const auto run = [&](size_t from, size_t to, const UnitigGraph* graph, size_t least = 100, const std::string& more = "") {      // [from, to): the letters that the join wrote
        Book b({s.plain, L + J + F + more, Y});
        b.rec.graph = graph;
        oneplace::Applied rows;
        if (from < to) {
            rows.editRows.push_back("OP\tjoin:ends:gap=9:p=0.9960\t" + std::to_string(from) + "\t" + std::to_string(to) + "\t" + std::to_string(to - from));
            rows.editPieces.push_back(1);
        }
        Seen r;
        r.o = mosaic::open(b.rec, rows, lib, 2, 1, least);
        r.sound = b.sound(&r.why);
        for (const EmitPiece& p : b.pieces) r.texts.insert(p.seq);
        r.rows = rows.editRows;
        return r;
    };
    const auto count = [](const Seen& r, const std::string& what) { size_t k = 0; for (const std::string& x : r.rows) k += x.find(what) != std::string::npos; return k; };
    const size_t at = L.size();
    const Seen bare = run(at, at + J.size(), &apart);
    expect(bare.o.opened == 1 && bare.sound && bare.texts.count(L) && bare.texts.count(F), "letters of a join that no read shows stand at no opened end " + bare.why);
    expect(bare.o.leftOut == J.size() && count(bare, ":left_out=13\t") == 1 && count(bare, "MO\topen:") == 2 && count(bare, "OP\t") == 0, "and the table says how many were left out");
    const Seen longer = run(at - 40, at + J.size(), &apart);  // reads show the first 40 letters of this one
    expect(longer.o.opened == 1 && longer.sound && longer.texts.count(L) && longer.texts.count(F) && longer.o.leftOut == J.size() && count(longer, "OP\t") == 1,
           "what the reads show of a join stays " + longer.why);
    const auto whole = [&](const Seen& r) { return r.o.opened == 1 && r.o.leftOut == 0 && r.sound && r.texts.count(L + J) && r.texts.count(F); };
    expect(whole(run(0, 0, &apart)), "letters that no join wrote stay with one side");
    expect(whole(run(at, at + J.size(), &through)), "so do those that the join took from the graph");
    expect(whole(run(at, at + J.size(), nullptr)), "and those of which nobody can say where they come from");
    const std::string more = letters(g, 200);
    const Seen brief = run(at, at + J.size(), &apart, at + 5, more);
    const Seen fits = run(at, at + J.size(), &apart, at, more);
    expect(brief.o.opened == 0 && brief.o.left == 1 && brief.sound && brief.texts.count(L + J + F + more) && count(brief, "MO\t") == 0 && count(brief, "OP\t") == 1,
           "a place is not opened when a part would then be too short to be written");
    expect(fits.o.opened == 1 && fits.o.leftOut == J.size() && fits.sound && fits.texts.count(L), "and is when it is just long enough");
}

// The wrong contig named a circle, with the two places it is made of at 3-fold: of twelve samples some leave the question open.
void rings(Sample& s) {
    setenv("TESSERACT_RING_TIED", "1", 1);
    int open3 = 0, marked = 0, right = 0, silent = 0;
    for (int i = 0; i < 12; ++i) {
        s.write("t", {s.plain, s.A + s.W + s.X, s.Y + s.W + s.R}, {10, 3, 3});
        const std::vector<certainty::Library> lib{{file("t_1.fq"), file("t_2.fq"), false}};
        Book b({s.plain, s.A + s.W + s.R, s.X, s.Y}), good({s.plain, s.A + s.W + s.X, s.Y + s.W + s.R});
        for (Book* k : {&b, &good}) { k->tags[1] = k->pieces[1].tag = "_unk_circular"; k->stage.rows[1].topology = "circular"; k->stage.st.writtenCircular = 1; }
        open(b, 2, lib);
        for (const p2::RecordRow& r : b.stage.rows) silent += r.untied > 0;
        if (!open(b, 1, lib).wrote()) { ++open3; marked += b.stage.rows[1].untied > 0 && b.stage.rows[1].untiedOdds < mosaic::kSure; }
        open(good, 1, lib);
        for (const p2::RecordRow& r : good.stage.rows) right += r.untied > 0;
    }
    expect(open3 > 0 && marked > 0 && marked <= open3 && right == 0, "a claim is marked where nobody ties the two sides (" + std::to_string(marked) + " of " + std::to_string(open3) + " that were not opened), and no right contig is");
    expect(silent == 0, "log only: no claim is marked");
    unsetenv("TESSERACT_RING_TIED");
    Book off({s.plain, s.A + s.W + s.R, s.X, s.Y});
    open(off, 1, {{file("t_1.fq"), file("t_2.fq"), false}});
    for (const p2::RecordRow& r : off.stage.rows) expect(r.untied == 0, "nothing is marked without the switch");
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
        for (const size_t at : {500, 600}) {                  // two real letters: the first is no surer than a letter of a single read, and shown small
            certainty::Site y;
            y.position = at; y.written = y.best = s.plain[at]; y.action = certainty::Action::Mixed; y.settled = y.bothReal = at == 500; y.fragments = 20; y.wrong = 0.4;
            b.uncertain.push_back(y);
        }
        oneplace::Applied placed;
        std::vector<late::Piece> behind{{s.X.substr(100, 100), 3}, {rc(s.W).substr(20, 90), 4}};
        const size_t before = behind.size();
        const std::string as = every(b);
        late::Task t;
        t.records = &b.rec; t.placed = &placed; t.behind = &behind; t.libraries = s.lib; t.threads = 2; t.least = 100; t.pairs = pairs;
        const late::Done d = late::run(t, late::modes());
        expect(d.wrote() || (every(b) == as && behind.size() == before), "nothing written: every record is what it was");
        size_t kept = 0;
        for (const certainty::Site& y : b.uncertain) kept += b.scaffolds[y.record] == s.plain && y.position == 500 && y.settled;
        expect(kept == 1, "a contradicted letter that is shown small keeps its row when another record is changed");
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
    for (const int way : {0, 1, 2}) {
        const bool pieces = way != 1;                         // 2: the segment was left out before, as misread or as another organism's
        Book b({s.plain, mixed, s.R});
        b.rec.graph = &graph;
        oneplace::Applied placed;
        std::vector<late::Piece> behind;
        late::Task t;
        t.records = &b.rec; t.placed = &placed; t.behind = &behind; t.threads = 2; t.least = 300; t.pieces = pieces;
        t.libraries = {{file("c_1.fq"), file("c_2.fq"), false}};
        if (way == 2) t.out = {1, 0, 0};
        const late::Done d = late::run(t, late::modes());
        expect(d.opened.rewritten == 1 && b.scaffolds[1] == s.X + s.A + s.Y, "the contig has the letters of its own copy");
        if (way == 2) expect(behind.empty(), "what was left out before does not come back");
        else expect(pieces ? behind.size() == 1 && behind[0].text == segment && behind[0].depth == 7 : behind.empty(), "the other copy is written from the graph, unless the user has said how short a record may be");
    }
    unsetenv("TESSERACT_MOSAIC");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    parting();
    Sample s;
    repair(s);
    remainders(s);
    layer(s);
    together(s);
    otherCopy(s);
    rings(s);
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
    return finish("test_late_steps");
}
