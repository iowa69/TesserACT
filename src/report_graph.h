// The assembly-graph figure of report.html (v1.8, PLAN section 4): a static SVG of the final
// graph, drawn by an external command (the runner passes Plastr's headless drawer) and
// embedded inline, so the report stays one self-contained file.
//
// THIS FILE IS THE HOOK (work package WP0); the drawing itself is package WP-P's. The assembler
// calls render() once per run, after assembly_graph.gfa is written and before report.html is.
//
// Off by default. With TESSERACT_GRAPH_FIGURE_CMD unset or empty, render() returns "" at once:
// no process is started, no file is written, and report.html has no graph section -- it is the
// 1.7.0 report byte for byte.
//
// With TESSERACT_GRAPH_FIGURE_CMD set, the engine runs
//
//     CMD <gfa> <svg-out> [<highlight-ids>]
//
// through /bin/sh, with <gfa> = the GFA just written and <svg-out> = <outDir>/graph.svg, both
// shell-quoted and appended to the variable's text as it stands (so the text may carry
// options: "plastr draw --min-length 1000"). The command's own output is captured, not shown.
// The figure is report-only and can never fail the run:
//
//   exit status 0 and a well-formed SVG   -> the SVG is embedded; graph.svg is kept beside it
//   anything else                         -> one explanatory line in place of the figure
//                                            (command missing, non-zero exit, no or empty or
//                                            oversized output, not an SVG, or an SVG that
//                                            carries script and is therefore not inlined)
//   no GFA (--no-gfa)                     -> one explanatory line
#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace ts {
namespace report_graph {

// The SVG is embedded only up to this size; a larger one is left in graph.svg and named.
constexpr std::size_t kMaxInlineSvgBytes = 8u << 20;

// Returns the body of the report's "Assembly graph" section as an HTML fragment (the report
// writer adds the section frame and heading), or "" when the figure is off.
// `gfaPath` is the GFA as written ("" when none was), `outDir` the run's output directory.
// `highlight` are GFA segment names (evaluate::Result::highlightSegments); when not empty they
// are written one per line to <outDir>/graph.highlight.txt, passed as the command's third
// argument, and the file is removed again.
std::string render(const std::string& gfaPath, const std::string& outDir,
                   const std::vector<std::string>& highlight = std::vector<std::string>());

// The command is stopped (its whole process group killed) after this many seconds; a stopped
// command is one explanatory line, like any other failure.
constexpr int kDefaultTimeoutSeconds = 120;
// Overrides the limit for this process; <= 0 restores the default. For tests.
void setTimeoutSeconds(int seconds);

}  // namespace report_graph
}  // namespace ts
