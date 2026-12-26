// The assembly graph in report.html, drawn by the reader's browser.
//
// The report carries the graph as data (lengths, depths, GC, links, which contig runs where; no
// sequence) and Plastr's layout and painter as one script (src/plastr_draw_js.inc, made by
// Plastr's draw/bundle.mjs). Opening the page draws the picture, on any system, with nothing
// installed and no network. Report-only: it reads the files the run has written and changes none.
//
// On by default; TESSERACT_GRAPH_VIEW=0 leaves the section out. The older hook
// (report_graph.h, an external command that draws graph.svg) is independent of it.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace ts {
namespace report_graph_view {

struct Input {
    std::string gfaPath;                               // as written; "" when none was
    const std::vector<std::string>* names = nullptr;   // the contigs as written
    const std::vector<std::string>* seqs = nullptr;
    std::vector<std::string> highlight;                // GFA segments the evaluation names
};

// The data stay readable for a browser: of a graph with more segments, the longest are carried and
// the page says how many are not.
constexpr std::size_t kMaxSegments = 20000;

// The JSON text of the graph, "" with `why` set when there is nothing to draw. Every '<' is
// written as \u003c, so the text can stand inside a <script> element.
std::string dataJson(const Input& in, std::string& why);

// The section's body for report.html, or "" when switched off.
std::string render(const Input& in);

}  // namespace report_graph_view
}  // namespace ts
