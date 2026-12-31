// v1.8 scaffold (WP0): the two report hooks and their insertion points.
//
//   evaluate::run          (src/evaluate.h,     TESSERACT_EVALUATE, TESSERACT_EVAL_MAPPER)
//   report_graph::render   (src/report_graph.h, TESSERACT_GRAPH_FIGURE_CMD)
//
//   1. Off: both return an empty result, write nothing and start no process.
//   2. The report writers: with both results empty, report.json and report.html are the same
//      bytes whatever else the two fields hold behind `ran = false`; with a result, report.json
//      gains exactly one "evaluation" key and report.html one section per result, numbered
//      after the fixed sections.
//   3. evaluate::run on, without a usable mapper: says it ran, carries no verdict, never reads
//      as a pass, and writes its four files (the module itself: tests/test_evaluate.cpp).
//   4. report_graph::render on: runs CMD <gfa> <svg-out> (paths with spaces and quotes arrive
//      intact), embeds a well-formed SVG and keeps graph.svg; every failure is one explanatory
//      line and no file.
#include <algorithm>
#include <cerrno>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "evaluate.h"
#include "p2_json.h"
#include "report.h"
#include "report_graph.h"
#include "test_env.h"
#include "util.h"

using namespace ts;
namespace fs = std::filesystem;

namespace {

int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}

std::string slurp(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

void spit(const fs::path& p, const std::string& text, bool executable = false) {
    { std::ofstream out(p, std::ios::binary); out << text; }
    if (executable) ::chmod(p.c_str(), 0755);
}

bool has(const std::string& hay, const std::string& needle) { return hay.find(needle) != std::string::npos; }

size_t count(const std::string& hay, const std::string& needle) {
    size_t n = 0;
    for (size_t at = hay.find(needle); at != std::string::npos; at = hay.find(needle, at + needle.size())) ++n;
    return n;
}

// A small but complete report: two rungs, three contigs.
AssemblyReport sampleReport() {
    AssemblyReport rep;
    rep.version = "test";
    rep.command = "tesseract-asm -1 a.fq -2 b.fq -o out";
    rep.startedAt = "2026-01-01 00:00:00";
    rep.mode = "standard";
    rep.threads = 2;
    rep.reads = 1000;
    rep.inputBases = 150000;
    rep.maxReadLength = 150;
    rep.paired = true;
    rep.inputFiles = {"a.fq", "b.fq"};
    for (int k : {21, 55}) {
        KIteration it;
        it.k = k;
        it.totalKmers = 100000;
        it.distinctKmers = 9000;
        it.solidKmers = 8000;
        it.cutoff = 2;
        it.peakCoverage = 30;
        it.countHistogram = {0, 50, 20, 10, 5, 3, 2, 1};
        it.unitigsBuilt = 10;
        it.lengthBuilt = 9000;
        it.n50Built = 2000;
        it.unitigsFinal = 3;
        it.lengthFinal = 9000;
        it.n50Final = 5000;
        it.medianCoverage = 30;
        rep.iterations.push_back(it);
    }
    for (size_t len : {5000u, 3000u, 1000u}) {
        ContigRecord c;
        c.length = len;
        c.coverage = 30;
        c.gcPercent = 50;
        rep.contigs.push_back(c);
    }
    rep.contigPieces = 3;
    rep.contigN50 = 5000;
    rep.contigLargest = 5000;
    rep.contigTotal = 9000;
    rep.gfaSegments = 3;
    rep.gfaLinks = 2;
    rep.finalize();
    return rep;
}

struct Written { std::string json, html; bool ok = false; };

Written write(const AssemblyReport& rep, const fs::path& dir, const std::string& tag) {
    Written w;
    std::string err;
    const fs::path j = dir / (tag + ".json"), h = dir / (tag + ".html");
    w.ok = writeJsonReport(j.string(), rep, err) && writeHtmlReport(h.string(), rep, err);
    w.json = slurp(j);
    w.html = slurp(h);
    return w;
}

// ---- 1 + 3. evaluate::run ---------------------------------------------------------------------

void evaluation(const fs::path& dir) {
    const std::vector<std::string> names = {"NODE_1", "NODE_2"}, seqs = {"ACGT", "ACGTACGT"};
    evaluate::Input in;
    in.outDir = dir.string();
    in.contigsPath = (dir / "contigs.fasta").string();
    in.names = &names;
    in.seqs = &seqs;
    in.k = 127;

    for (const char* v : {static_cast<const char*>(nullptr), "0"}) {
        testenv::clearTesseractEnv();
        if (v) setenv("TESSERACT_EVALUATE", v, 1);
        setenv("TESSERACT_EVAL_MAPPER", "/usr/bin/minimap2", 1);   // a mapper alone turns nothing on
        const evaluate::Result r = evaluate::run(in);
        const std::string tag = v ? "TESSERACT_EVALUATE=0" : "TESSERACT_EVALUATE unset";
        check(!r.ran, tag + ": ran is false");
        check(r.json.empty() && r.html.empty() && r.verdict.empty() && r.findings.empty() &&
                  r.filesWritten.empty() && r.junctions == 0 && r.refuted == 0,
              tag + ": the result is empty");
        check(fs::is_empty(dir), tag + ": nothing is written");
    }

    testenv::clearTesseractEnv();
    setenv("TESSERACT_EVALUATE", "1", 1);
    std::fprintf(stderr, "  (two [evaluate] lines, each after a warning, are expected)\n");
    const evaluate::Result noMapper = evaluate::run(in);
    check(noMapper.ran, "on: ran is true");
    check(noMapper.verdict.empty() && !noMapper.readAudit, "on: no verdict and no read audit are claimed");
    check(noMapper.verdict != "PASS" && !has(noMapper.json, "PASS"), "on: without a read audit nothing reads as a pass");
    check(noMapper.json.rfind("{\"enabled\": true, \"implemented\": true, \"verdict\": \"\"", 0) == 0 && noMapper.json.back() == '}',
          "on: the JSON says enabled, implemented and no verdict:\n    " + noMapper.json);
    check(has(noMapper.json, "\"records\": 2"), "on: the JSON counts the records it was handed");
    check(has(noMapper.readAuditNote, "no mapper") && noMapper.mapper.empty(),
          "on, no mapper: the read audit is reported as not run for want of a mapper");
    check(has(noMapper.html, "No integrity verdict"), "on: the HTML fragment says no verdict is given");
    {
        std::vector<std::string> files;
        for (const auto& e : fs::directory_iterator(dir)) files.push_back(e.path().filename().string());
        std::sort(files.begin(), files.end());
        check(files == std::vector<std::string>({"evaluation.contigs.tsv", "evaluation.disputed.tsv", "evaluation.junctions.tsv", "evaluation.tsv"}) &&
                  noMapper.filesWritten.size() == 4, "on: the four evaluation files are written, and nothing else");
        check(has(slurp(dir / "evaluation.tsv"), "read_audit\t0\n") && has(slurp(dir / "evaluation.contigs.tsv"), "NODE_2\t8\t"),
              "on: they say the read audit did not run and list the records");
    }

    setenv("TESSERACT_EVAL_MAPPER", "/opt/my tools/minimap2", 1);
    const evaluate::Result withMapper = evaluate::run(in);
    check(withMapper.mapper == "/opt/my tools/minimap2" && has(withMapper.json, "\"mapper\": \"/opt/my tools/minimap2\""),
          "on, mapper given: the mapper path is carried through");
    check(!withMapper.readAudit && withMapper.verdict.empty() && !has(withMapper.readAuditNote, "no mapper") && has(withMapper.readAuditNote, "not found"),
          "on, a mapper that is not there: not run, no verdict, and not for want of a mapper: " + withMapper.readAuditNote);
    testenv::clearTesseractEnv();
}

// ---- 2. the report writers ----------------------------------------------------------------------

void reportWriters(const fs::path& dir) {
    testenv::clearTesseractEnv();
    AssemblyReport rep = sampleReport();
    const Written base = write(rep, dir, "base");
    check(base.ok && !base.json.empty() && !base.html.empty(), "writers: the sample report is written");
    check(!has(base.json, "\"evaluation\""), "off: report.json has no evaluation key");
    {   // Contigs are placed beside each other by later steps, too: where a gap is left the report does not say that there is none.
        AssemblyReport gap = rep;
        gap.resolveRun = true;
        const std::string none = "no N placeholders", later = "The N in scaffolds.fasta come from later steps", look = "The N in scaffolds.fasta come from a later look";
        const Written whole = write(gap, dir, "gap0");
        check(has(whole.html, none) && !has(whole.html, "The N in scaffolds.fasta"), "no gap: the report says so");
        gap.contigs[0].gapBases = 25;
        gap.finalize();
        const Written other = write(gap, dir, "gap1");
        check(!has(other.html, none) && has(other.html, later), "a gap of a later step: no word that there is none");
        gap.secondLayerLinks = 1;
        const Written layer = write(gap, dir, "gap2");
        check(!has(layer.html, none) && has(layer.html, look), "a gap of the second layer: the report names it");
    }
    {   // A file name may hold any byte; the reports are UTF-8. A valid name stays as it is.
        AssemblyReport odd = rep;
        odd.inputFiles = {"bad\xFF_\xE2\x82.fq", "dr\xC3\xA4w_\xF0\x9F\xA7\xAC.fq"};
        const Written w = write(odd, dir, "odd");
        for (const std::string& t : {w.json, w.html})
            check(util::validUtf8(t) == t && has(t, "bad\xEF\xBF\xBD_\xEF\xBF\xBD\xEF\xBF\xBD.fq") && has(t, "dr\xC3\xA4w_\xF0\x9F\xA7\xAC.fq"),
                  "a file name that is not UTF-8 leaves the reports valid");
        check(util::validUtf8(base.json) == base.json && util::validUtf8(base.html) == base.html, "the reports are valid UTF-8 anyway");
        check(p2::jsonEscape("a\xC0\xAF\xED\xA0\x80z") == "a\xEF\xBF\xBD\xEF\xBF\xBD\xEF\xBF\xBD\xEF\xBF\xBD\xEF\xBF\xBDz",
              "too long forms and half pairs are no UTF-8 either");
    }
    check(!has(base.html, "id=\"evaluation\"") && !has(base.html, "id=\"graph\"") && !has(base.html, "SECTION 13"),
          "off: report.html has no optional section");
    check(count(base.html, "<section id=") == 12 && has(base.html, ">12 Configuration</a>") && !has(base.html, "SECTION #"),
          "off: the twelve fixed sections, each with its number");
    {
        // Results first, then how they were made; the list above the page follows the same order.
        const char* const order[] = {"assembly", "composition", "quality", "outputs", "run", "timeline",
                                     "correction", "ladder", "simplify", "resolve", "polish", "config"};
        size_t lastSection = 0, lastLink = 0, n = 0;
        bool inOrder = true;
        for (const char* id : order) {
            const size_t sec = base.html.find("<section id=\"" + std::string(id) + "\"><div class=\"secnum\">SECTION " +
                                              std::to_string(++n) + "</div>");
            const size_t link = base.html.find("<li><a href=\"#" + std::string(id) + "\">" + std::to_string(n) + " ");
            inOrder = inOrder && sec != std::string::npos && link != std::string::npos && sec > lastSection && link > lastLink;
            lastSection = sec;
            lastLink = link;
        }
        check(inOrder, "off: results first, methods after, numbered as they stand");
        const size_t part = base.html.find("How it was made</h2>");
        check(count(base.html, "How it was made</h2>") == 1 && base.html.find("id=\"outputs\"") < part &&
                  part < base.html.find("<section id=\"run\""),
              "off: one heading parts results and methods");
    }

    // Content behind ran = false is not written.
    rep.evaluation.json = "{\"x\": 1}";
    rep.evaluation.html = "<p>EVAL-BODY</p>";
    const Written gated = write(rep, dir, "gated");
    check(gated.json == base.json && gated.html == base.html, "ran = false: both reports are byte-identical to off");

    // ran = true with empty fragments writes nothing either.
    rep.evaluation = evaluate::Result();
    rep.evaluation.ran = true;
    const Written emptyOn = write(rep, dir, "empty");
    check(emptyOn.json == base.json && emptyOn.html == base.html, "ran = true, empty fragments: byte-identical to off");

    // Evaluation only.
    rep.evaluation.json = "{\"x\": 1}";
    rep.evaluation.html = "<p>EVAL-BODY</p>";
    const Written ev = write(rep, dir, "ev");
    check(count(ev.json, "\"evaluation\": {\"x\": 1},\n") == 1, "evaluation: one key in report.json, the object as given");
    const size_t p2 = ev.json.find("\"layout\""), evAt = ev.json.find("\"evaluation\""), asmAt = ev.json.find("\"assembly\"");
    check(p2 != std::string::npos && p2 < evAt && evAt < asmAt, "evaluation: the key sits before \"assembly\"");
    {
        std::string without = ev.json;
        const std::string line = "    \"evaluation\": {\"x\": 1},\n";
        const size_t at = without.find(line);
        if (at != std::string::npos) without.erase(at, line.size());
        check(without == base.json, "evaluation: report.json differs from off by that one line only");
    }
    check(count(ev.html, "<section id=") == 13 && has(ev.html, "<section id=\"evaluation\"><div class=\"secnum\">SECTION 4</div><h2>Evaluation</h2>"),
          "evaluation: section 4 of report.html");
    check(has(ev.html, "<li><a href=\"#evaluation\">4 Evaluation</a></li>") && has(ev.html, ">13 Configuration</a>"),
          "evaluation: listed in the table of contents, the later ones move on by one");
    {
        // A SUSPECT verdict caps the grade in judge() like "content missing"; REVIEW and PASS do not.
        AssemblyReport sus = rep;
        sus.evaluation.verdict = "SUSPECT";
        const Written ws = write(sus, dir, "suspect");
        check(has(ws.html, "integrity suspect") && !has(base.html, "integrity suspect") && !has(ev.html, "integrity suspect"),
              "evaluation: SUSPECT qualifies the grade, no verdict leaves it alone");
        AssemblyReport pass = rep;
        pass.evaluation.verdict = "PASS";
        check(!has(write(pass, dir, "pass").html, "integrity suspect"), "evaluation: PASS does not qualify the grade");
    }
    check(count(ev.html, "<p>EVAL-BODY</p></section>") == 1, "evaluation: the fragment is inserted as it is");
    check(ev.html.find("<section id=\"quality\"") < ev.html.find("<section id=\"evaluation\"") &&
              ev.html.find("<section id=\"evaluation\"") < ev.html.find("<section id=\"outputs\""),
          "evaluation: among the results, after the quality checks");
    check(!has(ev.html, "id=\"graph\""), "evaluation only: no graph section");

    // Figure only: it stands in the first section, under the key numbers.
    rep.evaluation = evaluate::Result();
    rep.graphFigureHtml = "<p>FIG-BODY</p>";
    const Written fig = write(rep, dir, "fig");
    check(fig.json == base.json, "figure: report.json is unchanged");
    auto inFirst = [](const std::string& html, const std::string& what) {
        const size_t at = html.find(what);
        return at != std::string::npos && at > html.find("<section id=\"assembly\"") && at < html.find("<section id=\"composition\"");
    };
    check(count(fig.html, "<section id=") == 12 && count(fig.html, "<div id=\"graph\">") == 1 &&
              inFirst(fig.html, "<div id=\"graph\">") && inFirst(fig.html, "<p>FIG-BODY</p></div></section>") &&
              !has(fig.html, "id=\"evaluation\""),
          "figure only: in the first section of report.html");
    {
        AssemblyReport two = rep;
        two.graphViewHtml = "<p>VIEW-BODY</p>";
        const Written w = write(two, dir, "two");
        check(inFirst(w.html, "<p>VIEW-BODY</p><details><summary>") && inFirst(w.html, "<p>FIG-BODY</p></details>"),
              "view and figure: the view first, the fixed picture folded below it");
    }

    // Both: the graph in the first section, Evaluation as section 4.
    rep.evaluation.ran = true;
    rep.evaluation.json = "{\"x\": 1}";
    rep.evaluation.html = "<p>EVAL-BODY</p>";
    const Written both = write(rep, dir, "both");
    check(count(both.html, "<section id=") == 13 && has(both.html, ">4 Evaluation</a>") && inFirst(both.html, "<p>FIG-BODY</p>"),
          "both: the graph in the first section, Evaluation as section 4");
    check(both.json == ev.json, "both: report.json carries the evaluation only");
}

// ---- 1 + 4. report_graph::render ----------------------------------------------------------------

void figure(const fs::path& root) {
    // A directory name with a space and a single quote: both paths must reach the command whole.
    const fs::path dir = root / "out dir's";
    fs::create_directories(dir);
    const fs::path gfa = dir / "assembly graph.gfa";
    spit(gfa, "H\tVN:Z:1.0\nS\t0\tACGT\tLN:i:4\nS\t1\tACGT\tLN:i:4\nL\t0\t+\t1\t+\t3M\n");
    const fs::path svg = dir / "graph.svg";
    const fs::path bin = root / "bin";
    fs::create_directories(bin);

    // The stub drawer: counts the S lines of $1 and writes an SVG naming the count to $2.
    spit(bin / "draw.sh",
         "#!/bin/sh\n"
         "[ $# -eq 2 ] || { echo \"expected 2 arguments, got $#\"; exit 9; }\n"
         "n=$(grep -c '^S' \"$1\") || exit 8\n"
         "echo \"drawing $n segments\"\n"
         "printf '<?xml version=\"1.0\"?>\\n<!DOCTYPE svg>\\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"10\" height=\"10\">"
         "<title>segments=%s</title><path d=\"M0 0L10 10\"/></svg>\\n' \"$n\" > \"$2\"\n",
         true);
    spit(bin / "fail.sh", "#!/bin/sh\necho 'cannot lay out <this> graph'\necho partial > \"$2\"\nexit 3\n", true);
    spit(bin / "nofile.sh", "#!/bin/sh\nexit 0\n", true);
    spit(bin / "empty.sh", "#!/bin/sh\n: > \"$2\"\n", true);
    spit(bin / "text.sh", "#!/bin/sh\necho 'not a picture' > \"$2\"\n", true);
    spit(bin / "script.sh",
         "#!/bin/sh\nprintf '<svg xmlns=\"http://www.w3.org/2000/svg\"><SCRIPT>alert(1)</SCRIPT></svg>' > \"$2\"\n", true);
    spit(bin / "opts.sh",
         "#!/bin/sh\n[ \"$1\" = --min-length ] && [ \"$2\" = 1000 ] || exit 7\nshift 2\n"
         "printf '<svg xmlns=\"http://www.w3.org/2000/svg\"><title>opts</title></svg>' > \"$2\"\n", true);

    // Off: unset and empty.
    for (const char* v : {static_cast<const char*>(nullptr), ""}) {
        testenv::clearTesseractEnv();
        if (v) setenv("TESSERACT_GRAPH_FIGURE_CMD", v, 1);
        const std::string tag = v ? "TESSERACT_GRAPH_FIGURE_CMD empty" : "TESSERACT_GRAPH_FIGURE_CMD unset";
        check(report_graph::render(gfa.string(), dir.string()).empty(), tag + ": render() returns \"\"");
        check(!fs::exists(svg), tag + ": no graph.svg");
    }
    // Off also leaves a file of that name alone (the assembler's stale-output rule owns it).
    spit(svg, "OLD");
    testenv::clearTesseractEnv();
    check(report_graph::render(gfa.string(), dir.string()).empty() && slurp(svg) == "OLD", "off: an existing graph.svg is not touched");

    std::fprintf(stderr, "  ([graph-figure] lines are expected below)\n");

    // On, a working drawer.
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "draw.sh").c_str(), 1);
    const std::string ok = report_graph::render(gfa.string(), dir.string());
    check(has(ok, "<svg xmlns=\"http://www.w3.org/2000/svg\"") && has(ok, "<title>segments=2</title>"),
          "on: the SVG drawn from this GFA is embedded:\n    " + ok.substr(0, 200));
    check(!has(ok, "<?xml") && !has(ok, "<!DOCTYPE"), "on: the XML declaration and doctype are dropped");
    check(ok.rfind("<div class=\"graphfig\"", 0) == 0 && has(ok, "</svg></div>") && has(ok, "graph.svg"),
          "on: one fragment, the picture then a note naming graph.svg");
    check(!has(ok, "drawing 2 segments"), "on: the command's own output is not shown");
    check(fs::exists(svg) && has(slurp(svg), "<?xml") && has(slurp(svg), "segments=2"), "on: graph.svg is kept as the command wrote it");

    // The variable may carry options; the two paths are appended after them.
    setenv("TESSERACT_GRAPH_FIGURE_CMD", ((bin / "opts.sh").string() + " --min-length 1000").c_str(), 1);
    check(has(report_graph::render(gfa.string(), dir.string()), "<title>opts</title>"), "on: options in the variable are passed before the paths");

    // A drawer that wants `draw GRAPH -o OUT` (Plastr's form) is given a one-line shell wrapper;
    // this is the shape of the default the `tesseract` command passes. The two paths, with
    // their space and quote, must still arrive whole as $1 and $2.
    spit(bin / "dasho.sh",
         "#!/bin/sh\n[ $# -eq 4 ] && [ \"$1\" = draw ] && [ \"$3\" = -o ] || exit 7\n"
         "printf '<svg xmlns=\"http://www.w3.org/2000/svg\"><title>dash-o %s</title></svg>' "
         "\"$(grep -c '^S' \"$2\")\" > \"$4\"\n", true);
    setenv("TESSERACT_GRAPH_FIGURE_CMD",
           ("sh -c '" + (bin / "dasho.sh").string() + " draw \"$1\" -o \"$2\"' plastr-draw").c_str(), 1);
    check(has(report_graph::render(gfa.string(), dir.string()), "<title>dash-o 2</title>"),
          "on: a shell wrapper in the variable can reorder the two paths (draw GRAPH -o OUT)");

    // Failures: one explanatory line, no figure, the run goes on.
    struct Case { const char* script; const char* expect; bool svgKept; const char* what; };
    const Case cases[] = {
        {"fail.sh", "exited with status 3", false, "a non-zero exit"},
        {"nofile.sh", "wrote no graph.svg", false, "no output file"},
        {"empty.sh", "an empty graph.svg", false, "an empty output file"},
        {"text.sh", "is not an SVG", true, "an output that is not an SVG"},
        {"script.sh", "carries script", true, "an SVG that carries script"},
        {"missing.sh", "was not found", false, "a command that does not exist"},
    };
    for (const Case& c : cases) {
        spit(svg, "<svg>STALE</svg>");
        setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / c.script).c_str(), 1);
        const std::string f = report_graph::render(gfa.string(), dir.string());
        check(f.rfind("<p class=\"note\">The assembly graph was not drawn: ", 0) == 0 && has(f, c.expect),
              std::string(c.what) + ": one explanatory line (\"" + c.expect + "\"):\n    " + f);
        check(!has(f, "<svg") && !has(f, "STALE"), std::string(c.what) + ": nothing is embedded");
        check(fs::exists(svg) == c.svgKept && (!c.svgKept || !has(slurp(svg), "STALE")),
              std::string(c.what) + (c.svgKept ? ": the new file is kept for inspection" : ": no graph.svg is left, the stale one included"));
    }
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "fail.sh").c_str(), 1);
    const std::string failed = report_graph::render(gfa.string(), dir.string());
    check(has(failed, "cannot lay out &lt;this&gt; graph"), "a non-zero exit: the command's last line is quoted, HTML-escaped");

    // The drawer's own "drew N of M segments" line is quoted in the caption.
    spit(bin / "summary.sh",
         "#!/bin/sh\necho 'drew 1 of 2 segments <a>'\necho '  1 short segments hidden (< 1000 bp)'\n"
         "printf '<svg xmlns=\"http://www.w3.org/2000/svg\"><title>s</title></svg>' > \"$2\"\n", true);
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "summary.sh").c_str(), 1);
    check(has(report_graph::render(gfa.string(), dir.string()), "(drew 1 of 2 segments &lt;a&gt;)"),
          "on: the drawer's 'drew N of M segments' line is in the caption, escaped");

    // Findings: their segment ids reach the command as a third argument (a file, one per line),
    // and the file is gone afterwards. Without findings the command gets two arguments.
    spit(bin / "hl.sh",
         "#!/bin/sh\n[ $# -eq 3 ] || { echo \"expected 3 arguments, got $#\"; exit 9; }\n"
         "ids=$(tr '\\n' ',' < \"$3\")\n"
         "printf '<svg xmlns=\"http://www.w3.org/2000/svg\"><title>hl=%s</title></svg>' \"$ids\" > \"$2\"\n", true);
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "hl.sh").c_str(), 1);
    const std::string hl = report_graph::render(gfa.string(), dir.string(), {"7", "12"});
    check(has(hl, "<title>hl=7,12,</title>") && has(hl, "2 segment(s) named by the evaluation findings"),
          "highlight: the ids are passed in a file as the third argument, the caption says so:\n    " + hl.substr(0, 200));
    check(!fs::exists(dir / "graph.highlight.txt"), "highlight: the temporary file is removed");
    check(has(report_graph::render(gfa.string(), dir.string()), "expected 3 arguments, got 2"),
          "no findings: the command is given two arguments");

    // A command that never finishes is stopped, with everything it started, and is one line.
    spit(bin / "sleep.sh", "#!/bin/sh\nsleep 30 &\necho $! > \"$2.pid\"\nsleep 30\n", true);
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "sleep.sh").c_str(), 1);
    report_graph::setTimeoutSeconds(1);
    util::Timer clock;
    const std::string slow = report_graph::render(gfa.string(), dir.string());
    report_graph::setTimeoutSeconds(0);
    check(has(slow, "was stopped after 1 s") && slow.rfind("<p class=\"note\">The assembly graph was not drawn: ", 0) == 0 &&
              !has(slow, "<svg") && !fs::exists(svg),
          "timeout: one explanatory line, nothing embedded, no graph.svg:\n    " + slow);
    check(clock.elapsed() < 10.0, "timeout: render returned at the limit, not when the command ended");
    {
        long pid = 0;
        std::ifstream pf((dir / "graph.svg.pid").string());
        pf >> pid;
        bool gone = false;
        for (int i = 0; pid > 1 && i < 50 && !gone; ++i) {
            gone = ::kill(static_cast<pid_t>(pid), 0) != 0 && errno == ESRCH;
            if (!gone) usleep(100000);
        }
        check(pid > 1 && gone, "timeout: the backgrounded child was killed with the group");
    }
    // A command with a background child that holds the output open must not outlive the limit.
    spit(bin / "bg.sh", "#!/bin/sh\n(sleep 30; echo late) &\nexit 0\n", true);
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "bg.sh").c_str(), 1);
    report_graph::setTimeoutSeconds(1);
    util::Timer clock2;
    const std::string bg = report_graph::render(gfa.string(), dir.string());
    report_graph::setTimeoutSeconds(0);
    check(clock2.elapsed() < 10.0 && has(bg, "not drawn"), "timeout: a lingering child does not hold the run");

    // No GFA: the command is not run.
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (bin / "draw.sh").c_str(), 1);
    fs::remove(svg);
    check(has(report_graph::render("", dir.string()), "no assembly graph was written") && !fs::exists(svg),
          "no GFA (--no-gfa): one explanatory line, the command is not run");
    check(has(report_graph::render((dir / "absent.gfa").string(), dir.string()), "could not be read") && !fs::exists(svg),
          "an unreadable GFA: one explanatory line, the command is not run");
    testenv::clearTesseractEnv();
}

// A step the run had to do without: in report.json, once; nothing there in every other run.
void leftOut(const fs::path& dir) {
    const std::string before = write(sampleReport(), dir, "whole").json;
    check(!has(before, "steps_left_out"), "no step left out: report.json says nothing of it");
    std::fprintf(stderr, "  (one warning about a step left out is expected)\n");
    util::leftOut("base-certainty", "not enough memory");
    util::leftOut("base-certainty", "not enough memory");
    std::string now = write(sampleReport(), dir, "without").json;
    const std::string said = "    \"steps_left_out\": {\n        \"base-certainty\": \"not enough memory\"\n    },\n";
    check(util::stepsLeftOut().size() == 1 && has(now, said), "a step left out is in report.json, once");
    if (has(now, said)) now.erase(now.find(said), said.size());
    check(now == before, "the rest of report.json stays");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_v18_hooks_" + std::to_string(::getpid()));
    fs::remove_all(root);
    fs::create_directories(root / "eval");
    fs::create_directories(root / "rep");

    evaluation(root / "eval");
    reportWriters(root / "rep");
    figure(root);
    leftOut(root / "rep");

    fs::remove_all(root);
    std::printf("test_v18_hooks: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED", checks,
                failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
