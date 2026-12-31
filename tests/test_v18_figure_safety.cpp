// report_graph::render safety (runner_report-2, -8): an SVG that can run code is not inlined, nothing
// after the root element is embedded, and a signal to the engine also stops a running drawer.
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include "report_graph.h"
#include "test_env.h"

using namespace ts;
namespace fs = std::filesystem;

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}
bool has(const std::string& h, const std::string& n) { return h.find(n) != std::string::npos; }
void spit(const fs::path& p, const std::string& t, bool exe = false) {
    { std::ofstream o(p, std::ios::binary); o << t; }
    if (exe) ::chmod(p.c_str(), 0755);
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_v18_figsafe_" + std::to_string(::getpid()));
    fs::remove_all(root);
    fs::create_directories(root);
    const fs::path gfa = root / "g.gfa";
    spit(gfa, "S\t0\tACGT\n");
    // The drawer writes whatever $TS_SVG says (single-quoted printf format).
    struct Case { const char* name; const char* svg; bool embedded; };
    const Case cases[] = {
        {"plain", "<svg xmlns=\"http://www.w3.org/2000/svg\"><title>ok</title><a href=\"#x\"><path d=\"M0 0\"/></a></svg>", true},
        {"onload", "<svg xmlns=\"http://www.w3.org/2000/svg\" onload=\"alert(1)\"></svg>", false},
        {"onclick-spaced", "<svg xmlns=\"http://www.w3.org/2000/svg\"><rect OnClick = \"x()\"/></svg>", false},
        {"href-external", "<svg xmlns=\"http://www.w3.org/2000/svg\"><a href=\"https://evil.example/\"><rect/></a></svg>", false},
        {"xlink-href-js", "<svg xmlns=\"http://www.w3.org/2000/svg\"><a xlink:href=\"data:text/html,x\"><rect/></a></svg>", false},
        {"iframe", "<svg xmlns=\"http://www.w3.org/2000/svg\"><iframe src=\"x\"/></svg>", false},
        {"text-with-on-word", "<svg xmlns=\"http://www.w3.org/2000/svg\"><text>depth on 12 contigs</text></svg>", true},
    };
    for (const Case& c : cases) {
        spit(root / "o.svg.src", c.svg);
        spit(root / "draw.sh", "#!/bin/sh\ncp '" + (root / "o.svg.src").string() + "' \"$2\"\n", true);
        setenv("TESSERACT_GRAPH_FIGURE_CMD", (root / "draw.sh").c_str(), 1);
        const std::string html = report_graph::render(gfa.string(), root.string());
        check(has(html, "class=\"graphfig\"") == c.embedded, std::string("svg ") + c.name + (c.embedded ? " embedded" : " not embedded"));
    }
    // Content after </svg> is dropped, content before <svg> too.
    spit(root / "o.svg.src", "<?xml version=\"1.0\"?><svg xmlns=\"http://www.w3.org/2000/svg\"><title>t</title></svg><img src=x onerror=alert(2)>");
    spit(root / "draw.sh", "#!/bin/sh\ncp '" + (root / "o.svg.src").string() + "' \"$2\"\n", true);
    const std::string html = report_graph::render(gfa.string(), root.string());
    check(has(html, "<title>t</title>") && !has(html, "onerror") && !has(html, "<img"), "trailing markup after </svg> is not embedded");

    // SIGINT to the engine's group also ends the drawer.
    spit(root / "slow.sh", "#!/bin/sh\necho $$ > '" + (root / "pid").string() + "'\nsleep 30\n", true);
    setenv("TESSERACT_GRAPH_FIGURE_CMD", (root / "slow.sh").c_str(), 1);
    const pid_t child = fork();
    if (child == 0) {
        setpgid(0, 0);
        std::signal(SIGINT, SIG_DFL);   // a test started in the background by a script inherits "ignored", and the engine keeps to that
        report_graph::render(gfa.string(), root.string());
        _exit(0);
    }
    setpgid(child, child);
    for (int i = 0; i < 50 && !fs::exists(root / "pid"); ++i) usleep(100000);
    usleep(200000);
    kill(-child, SIGINT);
    int st = 0;
    waitpid(child, &st, 0);
    check(WIFSIGNALED(st) && WTERMSIG(st) == SIGINT, "the engine dies of SIGINT");
    std::ifstream pf(root / "pid");
    long dpid = 0;
    pf >> dpid;
    usleep(300000);
    check(dpid > 0 && kill(static_cast<pid_t>(dpid), 0) != 0, "the drawer does not outlive the engine's SIGINT");
    if (dpid > 0) kill(-static_cast<pid_t>(dpid), SIGKILL);

    fs::remove_all(root);
    std::printf("test_v18_figure_safety: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED", checks,
                failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
