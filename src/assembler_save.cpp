// The save points of a run (save_point.h): what is written at each, who may go on from it, and how. The parts of the run: run_state.h.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <new>

#include "assembler.h"
#include "dm_audit.h"
#include "ledger.h"
#include "run_state.h"
#include "save_fields.h"
#include "save_point.h"
#include "selfcal.h"
#include "util.h"

namespace ts {

using save::Point;

namespace {

// Switches that name a file whose content acts: the file belongs to the value.
std::string valueOf(const env::SetVariable& v) {
    std::string value = v.registered && v.valid ? v.canonical : v.value;
    if (v.name == "TESSERACT_PLASMID_CLUSTERS") {
        save::InputFile f{v.name, v.value};
        value += save::fingerprint(f) ? " (" + std::to_string(f.size) + " bytes, checksum " + std::to_string(f.content) + ")" : " (no such file)";
    }
    return value;
}

save::Switch switchAt(const std::vector<env::SetVariable>& set, const std::string& name) {
    for (const env::SetVariable& v : set) if (v.name == name) return {name, true, valueOf(v)};
    return {name, false, ""};
}

std::string quoted(const std::string& text) {
    std::string out = "\"";
    for (const char c : util::validUtf8(text)) {
        char b[8];
        if (c == '"' || c == '\\') { out += '\\'; out += c; }
        else if (static_cast<unsigned char>(c) < 0x20) { std::snprintf(b, sizeof(b), "\\u%04x", c); out += b; }
        else out += c;
    }
    return out + "\"";
}
std::string number(double x) {
    char b[32];
    std::snprintf(b, sizeof(b), "%.1f", x);
    return b;
}
std::string joined(const std::vector<std::string>& all, const char* between) {
    std::string out;
    for (const std::string& s : all) out += (out.empty() ? "" : between) + s;
    return out;
}

// The options and the first point behind the place where each acts. Every option is counted; one that is not in the list below the count is
// free to differ: threads and memory (no result depends on them), what is said and where it is written, and what acts behind the last point.
std::vector<std::pair<std::string, std::string>> optionsBefore(const AssemblyOptions& o, Point p) {
    TS_COUNTED(o, (libraries)(outDir)(kValues)(threads)(forcedCutoff)(trustCutoff)(minMaskRun)(minContigLen)(verbose)(correctReads)(resolveRepeats)(scaffold)(gapFill)(polish)(emitGfa)(emitHtml)(emitUnitigs)(mode)(metagenome)(minLinkSupport)(linkSupportPerX)(tieRatio)(bubbleCoverageLimit)(simplifyRounds)(polishPasses)(maxMemoryBytes)(qtrim)(ladderUnion)(ladderUnionMaxPresent)(ladderUnionMinLen)(dedupContained)(trimTerminalOverlap)(commandLine)(organism)(organismModelPath)(isPanelPath)(isSitesPath)(qcPath)(layout)(mapPolisher)(mapperDir)(savePoints)(oneSavePoint)(continueFrom)(continueAt)(userSetK)(userSetMinLink)(userSetTie)(userSetLinkPerX)(userSetBubble)(userSetRounds)(userSetPolishPasses));
    std::vector<std::pair<std::string, std::string>> out;
    const auto text = [](double x) { char b[40]; std::snprintf(b, sizeof(b), "%.17g", x); return std::string(b); };
    const auto is = [&](Point behind, const char* name, const std::string& value) { if (p >= behind) out.emplace_back(name, value); };
    const auto on = [](bool x) { return std::string(x ? "on" : "off"); };
    std::string ks;
    for (const int k : o.kValues) ks += (ks.empty() ? "" : ",") + std::to_string(k);
    // Before the correction is done.
    is(Point::Corrected, "-k", ks.empty() ? "chosen from the reads" : ks);
    // Of the modes these two have a ladder of their own; what the others change is in the switches and in the options here.
    is(Point::Corrected, "--mode", o.mode == RunMode::Fast ? "fast" : o.mode == RunMode::Careful ? "careful" : "neither fast nor careful");
    is(Point::Corrected, "the quality trimming (--no-qtrim, --qtrim-quality, --qtrim-window)",
       o.qtrim.enabled ? "below Q" + std::to_string(o.qtrim.meanQuality) + " in " + std::to_string(o.qtrim.windowSize) + ", from " + std::to_string(o.qtrim.phredOffset) : "off");
    is(Point::Corrected, "the read correction (--no-correct)", on(o.correctReads));
    is(Point::Corrected, "--trust-cutoff", std::to_string(o.trustCutoff));
    is(Point::Corrected, "--mask-min-run", std::to_string(o.minMaskRun));
    is(Point::Corrected, "--bubble-coverage", text(o.bubbleCoverageLimit));       // the thinning of deep molecules asks it, too
    // Before the last graph is built.
    is(Point::Graph, "-c", std::to_string(o.forcedCutoff));
    is(Point::Graph, "--simplify-rounds", std::to_string(o.simplifyRounds));
    is(Point::Graph, "the contigs kept from smaller k (--ladder-union)", o.ladderUnion ? "from " + std::to_string(o.ladderUnionMinLen) + " bases" : "off");
    is(Point::Graph, "the repeat resolution (--no-resolve)", on(o.resolveRepeats));
    // Before the polishing is done.
    is(Point::Polished, "the share of a contig from smaller k that may be known (--ladder-union)", text(o.ladderUnionMaxPresent));
    is(Point::Polished, "--min-link", std::to_string(o.minLinkSupport));
    is(Point::Polished, "--link-per-x", text(o.linkSupportPerX));
    is(Point::Polished, "--tie-ratio", text(o.tieRatio));
    is(Point::Polished, "the scaffolding (--no-scaffold)", on(o.scaffold));
    is(Point::Polished, "the gap filling (--no-gapfill)", on(o.gapFill));
    is(Point::Polished, "the polishing (--no-polish, --polish-passes)", o.polish ? std::to_string(o.polishPasses) : "off");
    is(Point::Polished, "--min-contig", std::to_string(o.minContigLen));
    is(Point::Polished, "--organism", o.organism.empty() ? "none" : o.organism);
    is(Point::Polished, "the layout (--no-layout)", on(o.layout));
    is(Point::Polished, "--map-polish", std::to_string(static_cast<int>(o.mapPolisher)) + " " + o.mapperDir);
    return out;
}

std::vector<save::InputFile> inputs(const AssemblyOptions& o) {
    std::vector<save::InputFile> files;
    for (const Library& l : o.libraries) {
        files.push_back({l.interleaved ? "--12" : l.r2.empty() ? "-s" : "-1", l.r1});
        if (!l.r2.empty()) files.push_back({"-2", l.r2});
    }
    const std::pair<const char*, const std::string*> named[] = {{"--model", &o.organismModelPath}, {"--is-panel", &o.isPanelPath}, {"--is-sites", &o.isSitesPath}, {"--qc", &o.qcPath}};
    for (const auto& n : named) if (!n.second->empty()) files.push_back({n.first, *n.second});
    for (save::InputFile& f : files) if (!save::fingerprint(f)) throw save::Failed("cannot read " + f.path);
    return files;
}

}  // namespace

void Assembler::startNotes_() {
    atStart_ = env::setVariables();
    env::forgetAsked();
}

// What is in a file: a name for every section, and its parts; the same at every point (run_state.h). Everything goes through here, to be described, measured, written and read.
template <class Do>
void Assembler::sections_(Between& at, Do&& section) {
    section("reads", [&](auto& a) { a.part("reads", reads_); });
    section("graph", [&](auto& a) { TS_THINGS(a, at, (ladder)(inputAmbiguousReads)(reloadForTips)(thinnedPairs)(thinned)(deepHold)(ladderReserve)(graph)); });
    section("depths", [&](auto& a) { TS_THINGS(a, *this, (labelDepth_)(ownDepth_)); });
    section("assembler", [&](auto& a) { a.part("assembler", *this); });
    section("sequences", [&](auto& a) { TS_THINGS(a, at, (minLen)(finalK)(seqs)(covs)(gfaPaths)(layoutMembers)(gapNotes)(singleJunctions)(genomeJunctions)); });
    section("report", [&](auto& a) { a.part("report", report_); a.part("strands", selfcal::report()); });
    section("program", [&](auto& a) { a.part("program", at.program); });
}

save::Head Assembler::headNow_(Point p) {
    if (inputFiles_.empty()) inputFiles_ = inputs(opt_);            // once a run: every byte of the files is read
    save::Head h;
    h.point = save::pointName(p);
    h.metagenome = opt_.metagenome;
    for (const save::InputFile& f : inputFiles_)                    // the model and its tables are read behind the graph
        if (p >= Point::Polished || (f.role != "--model" && f.role != "--is-panel" && f.role != "--is-sites")) h.files.push_back(f);
    h.options = optionsBefore(opt_, p);
    return h;
}

// Half files are of no use to anybody. A whole point stays until this run has written the same one: it may hold the only good hour of a run that was
// cut off, and whoever gives the first command once more should not lose it. Whether it is right for a run is asked when one goes on from it.
void Assembler::dropHalves_() {
    for (size_t i = 0; i < static_cast<size_t>(Point::kPoints); ++i)
        if (std::remove((save::pointPath(opt_.outDir, static_cast<Point>(i)) + ".part").c_str()) == 0)
            std::fprintf(stderr, "[save-point] a half written %s of an earlier run is removed\n", save::pointName(static_cast<Point>(i)));
}

std::vector<std::string> Assembler::misfits_(save::FileReader& f, Point p, Between& at, save::Head& h) {
    save::read(f, "head", [&](auto& a) { a.part("head", h); });
    save::Head now = headNow_(p);
    for (const save::Switch& s : h.asked) now.asked.push_back(switchAt(atStart_, s.name));
    std::vector<std::string> not_ = save::misfits(h, now);
    if (h.point != save::pointName(p)) not_.insert(not_.begin(), "it holds the point '" + h.point + "'");
    if (h.stretches.empty()) not_.push_back("it does not say who wrote it");
    if (not_.empty()) sections_(at, [&](const char* section, auto&& content) { f.fits(section, save::shapeOf(content)); });
    return not_;
}

void Assembler::lookForOldPoints_(Between& at) {
    dropHalves_();
    if (ledger::enabled() || dmaudit::on() || env::isSet("TESSERACT_DEV_FORK_BATCH")) return;     // such a run neither writes points nor goes on from one
    for (size_t i = static_cast<size_t>(Point::kPoints); i-- > 0;) {
        const Point p = static_cast<Point>(i);
        const std::string path = save::pointPath(opt_.outDir, p);
        if (!util::fileExists(path)) continue;
        const char* stays = std::find(opt_.savePoints.begin(), opt_.savePoints.end(), p) != opt_.savePoints.end() ? "The file stays until this run has written its own" : "The file stays";
        save::Head h;
        std::vector<std::string> not_;
        try {
            save::FileReader f(path);
            not_ = misfits_(f, p, at, h);
        } catch (const save::Failed& e) {
            not_.push_back(e.what());
        }
        if (not_.empty()) {
            const save::Engine& by = h.stretches.back().engine;
            std::fprintf(stderr, "[save-point] %s of an earlier run is whole and fits this one: %.0f s of work, written by %s. This run begins anew; to go on from there instead, stop it and give the same command with "
                                 "--continue-from %s added. %s\n", save::pointName(p), h.seconds, save::same(by, save::thisEngine()) ? "this engine" : ("ANOTHER ENGINE, " + save::shown(by)).c_str(), opt_.outDir.c_str(), stays);
            return;                                           // an earlier point would be second choice; it stays, too
        }
        std::fprintf(stderr, "[save-point] %s of an earlier run does not fit this one (%s). %s\n", save::pointName(p), joined(not_, "; ").c_str(), stays);
    }
}

void Assembler::savePoint_(Point p, Between& at, double seconds) {
    if (std::find(opt_.savePoints.begin(), opt_.savePoints.end(), p) == opt_.savePoints.end()) return;
    const std::string name = std::string("save point ") + save::pointName(p);
    const std::string path = save::pointPath(opt_.outDir, p);
    const auto without = [&](const std::string& why) { util::leftOut(name, why + (util::fileExists(path) ? ". The one of an earlier run stays as it is" : "")); };
    if (env::isSet("TESSERACT_DEV_FORK_BATCH")) return without("not under TESSERACT_DEV_FORK_BATCH");
    if (ledger::enabled() || dmaudit::on()) return without("the decision ledger is on, and its rows up to here would be missing in a run that goes on");
    if (at.om2Ran()) return without("a stage of Organism Model 2.0 ran, and what it leaves is not kept");
    try {
        util::Timer t;
        reads_.originalsBack();                               // the ladder lays them out again
        at.program = save::programNow();
        save::Head h = headNow_(p);
        h.startedAt = before_.point.empty() ? report_.startedAt : before_.startedAt;
        h.command = before_.point.empty() ? opt_.commandLine : before_.command;
        h.stretches = before_.stretches;
        h.stretches.push_back({h.point, save::thisEngine(), seconds});
        h.seconds = before_.seconds + seconds;
        std::vector<std::string> asked = env::asked();
        for (const save::Switch& s : before_.asked) if (std::find(asked.begin(), asked.end(), s.name) == asked.end()) asked.push_back(s.name);
        for (const std::string& a : asked) h.asked.push_back(switchAt(atStart_, a));
        for (const env::SetVariable& v : atStart_) if (v.registered) h.set.push_back({v.name, true, valueOf(v)});
        for (const env::SetVariable& v : env::setVariables()) {
            const auto was = std::find_if(atStart_.begin(), atStart_.end(), [&](const env::SetVariable& w) { return w.name == v.name; });
            if (was == atStart_.end() || was->value != v.value) h.learned.push_back({v.name, true, v.value});
        }
        size_t rows = 0;
        const env::Spec* table = env::table(rows);
        for (size_t i = 0; i < rows; ++i) h.known.push_back(table[i].name);

        const auto head = [&](auto& a) { a.part("head", h); };
        uint64_t size = save::sizeOf(head);
        sections_(at, [&](const char*, auto&& content) { size += save::sizeOf(content); });
        // Asked now, with everything on the disk that is there now; an earlier point of this name is, and stays until the new one is whole.
        const long long free = save::freeOnDisk(opt_.outDir);
        const uint64_t bases = report_.inputBases + report_.qualityTrimmedBases;
        if (!save::roomFor(size, bases, free))
            return without("it needs " + util::humanBytes(static_cast<double>(size)) + ", the rest of the run up to " + util::humanBytes(static_cast<double>(save::roomToLeave(size, bases))) + ", and the disk has " +
                           util::humanBytes(static_cast<double>(free)) + " free");
        save::FileWriter f(path);
        save::write(f, "head", head);
        sections_(at, [&](const char* section, auto&& content) { save::write(f, section, content); });
        f.finish();
        std::fprintf(stderr, "[save-point] %s, %s: %s written in %.1f s, after %.0f s of the run: %s\n", save::pointName(p), save::pointPlace(p),
                     util::humanBytes(static_cast<double>(f.written())).c_str(), t.elapsed(), h.seconds, path.c_str());
        if (opt_.oneSavePoint)
            for (size_t i = 0; i < static_cast<size_t>(p); ++i) {
                const std::string old = save::pointPath(opt_.outDir, static_cast<Point>(i));
                if (std::remove(old.c_str()) == 0) std::fprintf(stderr, "[save-point] %s removed: the later one takes its place\n", save::pointName(static_cast<Point>(i)));
            }
    } catch (const save::Failed& e) {
        without(e.what());
    } catch (const std::bad_alloc&) {
        without("not enough memory");
    }
}

bool Assembler::resume_(Between& at, const std::function<void()>& removeOldOutputs, Point& from, std::string& error) {
    const std::string& dir = opt_.continueFrom;
    std::vector<Point> tries = opt_.continueAt;
    if (tries.empty()) for (size_t i = static_cast<size_t>(Point::kPoints); i-- > 0;) tries.push_back(static_cast<Point>(i));
    if (ledger::enabled() || dmaudit::on()) {
        error = "cannot continue with the decision ledger on: its rows up to the save point would be missing";
        return false;
    }
    if (env::isSet("TESSERACT_DEV_FORK_BATCH")) { error = "cannot continue under TESSERACT_DEV_FORK_BATCH"; return false; }
    std::vector<std::string> why;
    for (const Point p : tries) {
        const std::string path = save::pointPath(dir, p), name = std::string("save point ") + save::pointName(p);
        if (!util::fileExists(path)) {
            if (!opt_.continueAt.empty()) why.push_back(name + ": there is no file " + path);
            continue;
        }
        std::vector<std::string> not_;
        bool reading = false;                                // from then on this object is no longer as it was: no other point can be tried
        try {
            util::Timer t;
            save::FileReader f(path);
            save::Head h;
            not_ = misfits_(f, p, at, h);
            if (not_.empty()) {
                // Nothing of this run has been changed up to here, and what follows was checked to the last byte.
                AssemblyReport own = std::move(report_);
                reading = true;
                sections_(at, [&](const char* section, auto&& content) { save::read(f, section, content); });
                report_.version = own.version;
                report_.command = own.command;
                report_.startedAt = own.startedAt;
                report_.mode = own.mode;
                report_.metagenome = own.metagenome;
                report_.threads = own.threads;
                report_.inputFiles = own.inputFiles;
                save::Fields::setThreads(at.graph, opt_.threads);
                save::setProgram(at.program);
                for (const save::Switch& s : h.learned) ::setenv(s.name.c_str(), s.value.c_str(), 0);
                if (!opt_.organismModelPath.empty() && !organismModel_.load(opt_.organismModelPath, error)) return false;
                memoryNoted_ = false;                         // said again when this run, too, is above its limit
                removeOldOutputs();
                for (const std::string& line : util::linesKept()) std::fputs(line.c_str(), stderr);      // before the first line of [continue]: they are of the steps before
                std::fprintf(stderr, "[continue] from save point %s (%s) of %s: %s read in %.1f s, %.0f s of the run are behind it; that run was started %s\n", h.point.c_str(),
                             save::pointPlace(p), dir.c_str(), util::humanBytes(static_cast<double>(f.length())).c_str(), t.elapsed(), h.seconds, h.startedAt.c_str());
                const save::Engine me = save::thisEngine();
                bool other = false;
                std::string engines;
                for (const save::Stretch& s : h.stretches) {
                    const bool same = save::same(s.engine, me);
                    other = other || !same;
                    std::fprintf(stderr, "[continue] up to %s by %s: %s\n", s.upTo.c_str(), save::shown(s.engine).c_str(), same ? "this engine" : "ANOTHER ENGINE than this one");
                    engines += (engines.empty() ? "" : ", ") + ("{\"up_to\": " + quoted(s.upTo)) + ", \"version\": " + quoted(s.engine.version) + ", \"sources\": " + quoted(s.engine.sources) + ", \"commit\": " +
                               quoted(s.engine.commit) + ", \"seconds\": " + number(s.seconds) + ", \"this_engine\": " + (same ? "true" : "false") + "}";
                }
                std::string earlier;                              // of a run that was begun anew with this engine, maybe
                for (size_t i = 0; i < static_cast<size_t>(p); ++i)
                    if (util::fileExists(save::pointPath(dir, static_cast<Point>(i)))) earlier += (earlier.empty() ? "; earlier points in that folder (--continue-at): " : ", ") + std::string(save::pointName(static_cast<Point>(i)));
                if (other)
                    std::fprintf(stderr, "[continue] warning: this engine is %s. What has changed in the steps before %s has no effect in this run; tools/save_point_reach.py lists the changed files that act there%s\n",
                                 save::shown(me).c_str(), h.point.c_str(), earlier.c_str());
                for (const env::SetVariable& v : atStart_) {
                    if (!v.registered || std::find_if(h.set.begin(), h.set.end(), [&](const save::Switch& s) { return s.name == v.name && s.value == valueOf(v); }) != h.set.end()) continue;
                    const bool known = std::find(h.known.begin(), h.known.end(), v.name) != h.known.end();
                    std::fprintf(stderr, "[continue] %s=%s was not set so in the first run; %s\n", v.name.c_str(), v.value.c_str(),
                                 known ? "no step before the point asked it" : "the engine of that run did not know it: what it changes before the point has no effect here");
                }
                for (const save::Switch& s : h.set)
                    if (std::find_if(atStart_.begin(), atStart_.end(), [&](const env::SetVariable& v) { return v.name == s.name; }) == atStart_.end())
                        std::fprintf(stderr, "[continue] %s=%s of the first run is not set now; no step before the point asked it\n", s.name.c_str(), s.value.c_str());
                for (const Point q : opt_.savePoints)
                    if (q <= p) std::fprintf(stderr, "[save-point] %s is not written: this run starts behind it\n", save::pointName(q));
                report_.continuedJson = "{\"point\": " + quoted(h.point) + ", \"place\": " + quoted(save::pointPlace(p)) + ", \"from\": " + quoted(dir) + ", \"first_started\": " + quoted(h.startedAt) +
                                        ", \"first_command\": " + quoted(h.command) + ", \"seconds_before\": " + number(h.seconds) + ", \"other_engine\": " + (other ? "true" : "false") + ", \"engines\": [" + engines + "]}";
                report_.continuedHtml = "this run went on from a save point " + std::string(save::pointPlace(p)) + "; " + number(h.seconds) + " s of the time shown were spent before it, in the run started " + h.startedAt +
                                        (other ? ". <b>Another build of the engine</b> did the steps before it" : "");
                for (const auto& l : at.program.stepsLeftOut) std::fprintf(stderr, "      warning: step left out: %s: %s\n", l.first.c_str(), l.second.c_str());     // said once a log
                dropHalves_();
                before_ = std::move(h);
                from = p;
                return true;
            }
        } catch (const save::Failed& e) {
            not_.push_back(e.what());
            if (reading) { error = std::string("cannot continue: ") + e.what(); return false; }
        }
        why.push_back(name + ": " + joined(not_, "; "));
        std::fprintf(stderr, "[continue] %s cannot be used: %s\n", name.c_str(), joined(not_, "; ").c_str());
    }
    error = "cannot continue from " + dir + ": " + (why.empty() ? "there is no save point in it (written with --save-points)" : joined(why, ". "));
    return false;
}

}  // namespace ts
