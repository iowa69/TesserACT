// The graph-figure hook: the call site, the off path and the command contract
// (CMD <gfa> <svg-out> [<highlight-ids>]); what is drawn and how it is filtered is the drawer's.
#include "report_graph.h"

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cerrno>
#include <csignal>
#include <ctime>
#include <fcntl.h>
#include <poll.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;

#include "util.h"
#include "v18_flags.h"

namespace ts {
namespace report_graph {

namespace {

std::string htmlEscape(const std::string& s) {
    std::string o;
    o.reserve(s.size());
    for (char c : util::validUtf8(s)) {
        switch (c) {
            case '&': o += "&amp;"; break;
            case '<': o += "&lt;"; break;
            case '>': o += "&gt;"; break;
            case '"': o += "&quot;"; break;
            default: o += c;
        }
    }
    return o;
}

// One argument for /bin/sh: single-quoted, with any single quote written as '\''.
std::string shellQuote(const std::string& s) {
    std::string o = "'";
    for (char c : s) {
        if (c == '\'') o += "'\\''";
        else o += c;
    }
    o += '\'';
    return o;
}

// Case-insensitive search for an ASCII needle given in lower case.
bool containsNoCase(const std::string& hay, const char* needle) {
    const std::string n(needle);
    if (n.empty() || hay.size() < n.size()) return false;
    for (std::size_t i = 0; i + n.size() <= hay.size(); ++i) {
        std::size_t j = 0;
        while (j < n.size() &&
               static_cast<char>(std::tolower(static_cast<unsigned char>(hay[i + j]))) == n[j]) ++j;
        if (j == n.size()) return true;
    }
    return false;
}

bool startsNoCase(const std::string& s, std::size_t at, const char* lower) {
    for (std::size_t j = 0; lower[j]; ++j)
        if (at + j >= s.size() || static_cast<char>(std::tolower(static_cast<unsigned char>(s[at + j]))) != lower[j]) return false;
    return true;
}

// True when `svg` carries anything that can run code or fetch something when the page is opened:
// script, event-handler attributes (onload=, onclick=, ...), external or script links, or elements
// that embed other documents. A blocklist cannot be complete, so the check is deliberately
// strict: a figure that trips it is kept as graph.svg and not inlined.
bool svgIsActive(const std::string& svg) {
    for (const char* bad : {"<script", "javascript:", "vbscript:", "<foreignobject", "<iframe", "<embed",
                            "<object", "<audio", "<video", "<animate", "<set ", "<set>", "@import", "<!entity"})
        if (containsNoCase(svg, bad)) return true;
    const std::size_t n = svg.size();
    for (std::size_t i = 1; i + 2 < n; ++i) {
        const char prev = svg[i - 1];
        const bool boundary = std::isspace(static_cast<unsigned char>(prev)) || prev == '"' || prev == '\'' || prev == '/';
        if (!boundary) continue;
        const char c0 = static_cast<char>(std::tolower(static_cast<unsigned char>(svg[i])));
        const char c1 = static_cast<char>(std::tolower(static_cast<unsigned char>(svg[i + 1])));
        auto attrEquals = [&](std::size_t from) {   // after the name: optional spaces, then '='
            while (from < n && std::isspace(static_cast<unsigned char>(svg[from]))) ++from;
            return from < n && svg[from] == '=';
        };
        if (c0 == 'o' && c1 == 'n') {   // on<letters> =
            std::size_t j = i + 2;
            while (j < n && std::isalpha(static_cast<unsigned char>(svg[j]))) ++j;
            if (j > i + 2 && attrEquals(j)) return true;
        }
        // href / xlink:href may point only inside the document ("#id").
        std::size_t h = i;
        if (startsNoCase(svg, i, "xlink:")) h = i + 6;
        if (startsNoCase(svg, h, "href")) {
            std::size_t j = h + 4;
            while (j < n && std::isspace(static_cast<unsigned char>(svg[j]))) ++j;
            if (j < n && svg[j] == '=') {
                ++j;
                while (j < n && std::isspace(static_cast<unsigned char>(svg[j]))) ++j;
                if (j < n && (svg[j] == '"' || svg[j] == '\'')) ++j;
                if (j >= n || svg[j] != '#') return true;
            }
        }
    }
    return false;
}


// The last non-empty line of the command's output, shortened, for the explanatory line.
std::string lastLine(const std::string& text) {
    std::size_t end = text.size();
    while (end > 0 && std::isspace(static_cast<unsigned char>(text[end - 1]))) --end;
    std::size_t start = text.rfind('\n', end ? end - 1 : 0);
    start = (start == std::string::npos || start >= end) ? 0 : start + 1;
    std::string line = text.substr(start, end - start);
    for (char& c : line)
        if (static_cast<unsigned char>(c) < 0x20) c = ' ';
    if (line.size() > 200) line = line.substr(0, 200) + "...";
    return line;
}



constexpr int kTimedOut = -2;
int g_timeoutSeconds = kDefaultTimeoutSeconds;

double nowSeconds() {
    timespec ts{};
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return static_cast<double>(ts.tv_sec) + 1e-9 * static_cast<double>(ts.tv_nsec);
}

// The drawer runs in its own process group (so the timeout can kill all of it), which a terminal
// Ctrl-C does not reach. While it runs, SIGINT/SIGTERM/SIGHUP kill that group and then take their
// default action, so an aborted run leaves no drawer behind.
volatile sig_atomic_t g_drawerPgid = 0;
void killDrawerGroup(int sig) {
    const pid_t g = static_cast<pid_t>(g_drawerPgid);
    if (g > 0) kill(-g, SIGKILL);
    signal(sig, SIG_DFL);
    raise(sig);
}
const int kForwardSignals[] = {SIGINT, SIGTERM, SIGHUP};

// Runs `command` through /bin/sh in its own process group, collecting the tail of its combined
// output into `tail`. Returns the wait status, kTimedOut when it was killed at the deadline
// (the whole group: a drawer that starts Node must not leave it behind), or -1 if it could not
// be started.
int runWithTimeout(const std::string& command, int seconds, std::string& tail) {
    int fds[2];
    if (pipe(fds) != 0) return -1;
    // posix_spawn, like popen: no copy of the assembler's page tables (it runs at peak memory).
    posix_spawn_file_actions_t fa;
    posix_spawnattr_t attr;
    posix_spawn_file_actions_init(&fa);
    posix_spawnattr_init(&attr);
    posix_spawn_file_actions_addopen(&fa, 0, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_adddup2(&fa, fds[1], 1);
    posix_spawn_file_actions_adddup2(&fa, fds[1], 2);
    posix_spawn_file_actions_addclose(&fa, fds[0]);
    posix_spawn_file_actions_addclose(&fa, fds[1]);
    posix_spawnattr_setpgroup(&attr, 0);
    posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETPGROUP);
    const char* argv[] = {"sh", "-c", command.c_str(), nullptr};
    pid_t pid = 0;
    struct sigaction oldAct[3];
    bool handled[3] = {false, false, false};
    for (int i = 0; i < 3; ++i) {   // a signal that was ignored on entry (nohup, a background job) stays ignored
        struct sigaction act;
        std::memset(&act, 0, sizeof act);
        act.sa_handler = killDrawerGroup;
        sigemptyset(&act.sa_mask);
        if (sigaction(kForwardSignals[i], nullptr, &oldAct[i]) == 0 && oldAct[i].sa_handler != SIG_IGN &&
            sigaction(kForwardSignals[i], &act, nullptr) == 0)
            handled[i] = true;
    }
    const int rc = posix_spawn(&pid, "/bin/sh", &fa, &attr, const_cast<char* const*>(argv), environ);
    if (rc == 0) g_drawerPgid = pid;
    auto restoreSignals = [&]() {
        g_drawerPgid = 0;
        for (int i = 0; i < 3; ++i)
            if (handled[i]) sigaction(kForwardSignals[i], &oldAct[i], nullptr);
    };
    posix_spawn_file_actions_destroy(&fa);
    posix_spawnattr_destroy(&attr);
    close(fds[1]);
    if (rc != 0) {
        restoreSignals();
        close(fds[0]);
        return -1;
    }
    const double deadline = nowSeconds() + seconds;
    bool timedOut = false;
    bool reaped = false;
    int status = 0;
    double graceEnd = 0;   // set once the command itself has exited
    char buf[4096];
    for (;;) {
        const double now = nowSeconds();
        if (now >= deadline) { timedOut = true; break; }
        if (!reaped && waitpid(pid, &status, WNOHANG) == pid) {
            reaped = true;
            graceEnd = now + 1.0;   // a background child holding the pipe gets a second, not the limit
        }
        if (reaped && now >= graceEnd) break;
        pollfd p{fds[0], POLLIN, 0};
        const int r = poll(&p, 1, 100);
        if (r < 0 && errno == EINTR) continue;
        if (r < 0) break;
        if (r == 0) continue;
        const ssize_t got = read(fds[0], buf, sizeof buf);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) break;   // EOF: every writer is gone
        tail.append(buf, static_cast<std::size_t>(got));
        if (tail.size() > 8192) tail.erase(0, tail.size() - 4096);
    }
    close(fds[0]);
    kill(-pid, SIGKILL);   // the whole group: a drawer that starts Node must not leave it behind
    if (!reaped)
        while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
    restoreSignals();
    return timedOut && !reaped ? kTimedOut : status;
}

// The drawer's own account of what it drew ("drew 120 of 2400 segments"), when it printed one.
std::string drawerSummary(const std::string& output) {
    std::size_t pos = 0;
    while (pos < output.size()) {
        std::size_t e = output.find('\n', pos);
        if (e == std::string::npos) e = output.size();
        std::string line = output.substr(pos, e - pos);
        if (line.rfind("drew ", 0) == 0) {
            for (char& c : line)
                if (static_cast<unsigned char>(c) < 0x20) c = ' ';
            const std::size_t arrow = line.find(" -> ");   // the drawer's output path is not for the caption
            if (arrow != std::string::npos) line.erase(arrow);
            return line.size() > 300 ? line.substr(0, 300) : line;
        }
        pos = e + 1;
    }
    return std::string();
}

std::string notDrawn(const std::string& why) {
    std::fprintf(stderr, "[graph-figure] status=not_drawn reason=\"%s\"\n", why.c_str());
    return "<p class=\"note\">The assembly graph was not drawn: " + htmlEscape(why) +
           ". The graph itself is in assembly_graph.gfa when one was written; this does not "
           "affect the assembly.</p>";
}

}  // namespace

void setTimeoutSeconds(int seconds) { g_timeoutSeconds = seconds > 0 ? seconds : kDefaultTimeoutSeconds; }

std::string render(const std::string& gfaPath, const std::string& outDir,
                   const std::vector<std::string>& highlight) {
    const std::string cmd = v18::hooks().graphFigureCmd;
    if (cmd.empty()) return std::string();   // off: no process, no file, no section

    const std::string svgPath = outDir + "/graph.svg";
    // An older drawing must not be read as this run's when the command fails.
    std::remove(svgPath.c_str());

    if (gfaPath.empty()) return notDrawn("no assembly graph was written (--no-gfa)");
    if (std::FILE* probe = std::fopen(gfaPath.c_str(), "rb")) std::fclose(probe);
    else return notDrawn("the assembly graph file could not be read");

    // The evaluation's findings, as GFA segment names one per line, are handed over as a third
    // argument; the file is a temporary of this call.
    const std::string hlPath = outDir + "/graph.highlight.txt";
    std::remove(hlPath.c_str());
    bool haveHl = false;
    if (!highlight.empty()) {
        if (std::FILE* hf = std::fopen(hlPath.c_str(), "wb")) {
            for (const std::string& id : highlight) std::fprintf(hf, "%s\n", id.c_str());
            std::fclose(hf);
            haveHl = true;
        }
    }

    util::Timer timer;
    std::string full = cmd + " " + shellQuote(gfaPath) + " " + shellQuote(svgPath);
    if (haveHl) full += " " + shellQuote(hlPath);
    full += " 2>&1";
    std::fflush(stdout);
    std::fflush(stderr);
    std::string tail;
    const int status = runWithTimeout(full, g_timeoutSeconds, tail);
    if (haveHl) std::remove(hlPath.c_str());
    if (status == kTimedOut) {
        std::remove(svgPath.c_str());
        return notDrawn("the drawing command (TESSERACT_GRAPH_FIGURE_CMD) was stopped after " +
                        std::to_string(g_timeoutSeconds) + " s without finishing");
    }
    if (status == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        std::remove(svgPath.c_str());
        const std::string said = lastLine(tail);
        std::string why = "the drawing command (TESSERACT_GRAPH_FIGURE_CMD) ";
        if (status != -1 && WIFEXITED(status)) {
            const int code = WEXITSTATUS(status);
            why += code == 127 ? "was not found" : "exited with status " + std::to_string(code);
        } else {
            why += "did not finish";
        }
        if (!said.empty()) why += " (" + said + ")";
        return notDrawn(why);
    }
    char buf[4096];
    std::size_t n = 0;

    std::FILE* f = std::fopen(svgPath.c_str(), "rb");
    if (!f) return notDrawn("the drawing command wrote no graph.svg");
    std::string svg;
    while ((n = std::fread(buf, 1, sizeof buf, f)) > 0) {
        svg.append(buf, n);
        if (svg.size() > kMaxInlineSvgBytes) break;
    }
    std::fclose(f);
    if (svg.empty()) {
        std::remove(svgPath.c_str());
        return notDrawn("the drawing command wrote an empty graph.svg");
    }
    if (svg.size() > kMaxInlineSvgBytes) {
        return notDrawn("graph.svg is larger than " + std::to_string(kMaxInlineSvgBytes >> 20) +
                        " MiB and was not embedded; open graph.svg beside this report");
    }
    // Drop the XML declaration, doctype and anything else before the root element.
    const std::size_t root = svg.find("<svg");
    if (root == std::string::npos || svg.find("</svg>") == std::string::npos) {
        return notDrawn("the file the drawing command wrote is not an SVG; it is kept as graph.svg");
    }
    svg.erase(0, root);
    svg.erase(svg.rfind("</svg>") + 6);   // nothing after the root element is embedded
    while (!svg.empty() && std::isspace(static_cast<unsigned char>(svg.back()))) svg.pop_back();
    // A drawing with a viewBox scales down to the page instead of scrolling sideways.
    {
        const std::size_t tagEnd = svg.find('>');
        const std::string rootTag = svg.substr(0, tagEnd == std::string::npos ? 0 : tagEnd);
        auto hasAttr = [&](const char* name) {
            for (std::size_t at = rootTag.find(name); at != std::string::npos; at = rootTag.find(name, at + 1))
                if (at > 0 && std::isspace(static_cast<unsigned char>(rootTag[at - 1]))) return true;
            return false;
        };
        if (hasAttr("viewBox=") && !hasAttr("style="))
            svg.insert(4, " style=\"max-width:100%;height:auto;display:block\"");
    }
    // The report is a self-contained page that runs no foreign code: a drawing that carries
    // script is kept as a file and not inlined.
    if (svgIsActive(svg)) {
        return notDrawn("graph.svg carries script, event handlers or external links and was not embedded; "
                        "open graph.svg beside this report");
    }

    std::fprintf(stderr, "[graph-figure] status=drawn bytes=%zu seconds=%.1f highlighted=%zu\n", svg.size(),
                 timer.elapsed(), haveHl ? highlight.size() : static_cast<std::size_t>(0));
    const std::string said = drawerSummary(tail);
    std::string caption = "Drawn from assembly_graph.gfa by the command given in TESSERACT_GRAPH_FIGURE_CMD";
    if (!said.empty()) caption += " (" + htmlEscape(said) + ")";
    caption += ". The same picture is in graph.svg.";
    if (haveHl)
        caption += " " + std::to_string(highlight.size()) +
                   " segment(s) named by the evaluation findings were passed to the drawer to mark.";
    return "<div class=\"graphfig\" style=\"overflow:auto;max-width:100%\">" + svg + "</div><p class=\"note\">" +
           caption + "</p>";
}

}  // namespace report_graph
}  // namespace ts
