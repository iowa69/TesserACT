#include "reads_place.h"

#include <algorithm>
#include <cstdio>
#include <set>

#include "envflags.h"
#include "p2_json.h"
#include "seqio.h"
#include "util.h"

namespace ts {
namespace readsplace {

namespace {

using memplan::Keep;
constexpr double kGB = 1073741824.0;
constexpr double kPacked = 0.9;            // bytes a letter of a read takes at most, for reads that are not packed yet (0.88 with forty different qualities)
constexpr double kSpare = 0.05;            // of what is free, never planned with

// All that is known of the places. There is one between folder() and none(), for --meta alone; without it nothing here moves a read or knows a folder.
struct Keeper {
    std::string where;
    memplan::Late sample;                  // of begin()
    double before = 0;                     // in use then, without the reads: what the steps come on top of
    double toWrite = 0;
    std::vector<std::string> said;
    std::set<std::string> short_;          // the steps of which it was said that they do not fit
    std::vector<std::weak_ptr<certainty::HeldPairs>> held;       // what begin() has kept, as long as somebody has it
};
std::unique_ptr<Keeper> keeper;

double bytes(const std::vector<certainty::Library>& libraries, bool inFile) {
    double n = 0;
    for (const auto& l : libraries) if (l.packed() && l.packed()->inFile() == inFile) n += static_cast<double>(l.packed()->bytes());
    return n;
}

// TESSERACT_READS_PLACE, for the tests: 1 in memory, 2 in a file, 3 the gz files again, whatever is free. 0: by the rule.
int forced() { return static_cast<int>(env::integer("TESSERACT_READS_PLACE", 0)); }

double freeNow() {
    const long long now = util::currentMemoryBytes(), free = util::freeMemoryBytes(), peak = util::peakMemoryBytes(), total = util::totalMemoryBytes();
    if (free <= 0) return std::max(0.0, static_cast<double>(std::max(peak, total / 2) - now));      // a system that does not say: half of the machine, or what the run has had before
    return (1 - kSpare) * static_cast<double>(free);
}

void tell(const memplan::Room& r, const memplan::Place& p, Keep done, const char* step, double held) {
    char text[640];
    int n = std::snprintf(text, sizeof(text), "[memory] reads for %s: %s", step, memplan::name(done));
    const auto add = [&](const char* form, auto... x) { if (n > 0 && n < static_cast<int>(sizeof(text))) n += std::snprintf(text + n, sizeof(text) - static_cast<size_t>(n), form, x...); };
    if (held > 0) add(" (%.2f GB)", held / kGB);
    add("; in use %.2f GB, free %.2f GB, the steps need %.2f GB and %.2f for all calls at once, disk %.1f GB", static_cast<double>(util::currentMemoryBytes()) / kGB, r.free / kGB, r.steps / kGB, r.calls / kGB, r.disk / kGB);
    const char* const names[3] = {"in memory", "in a file", "gz again"};
    const char* sign = "; expected:";
    for (size_t i = 0; i < 3; ++i) if (p.turns[i] > 0) { add("%s %s %.0f turn%s %.0f s", sign, names[i], p.turns[i], p.turns[i] == 1 ? "" : "s", p.seconds[i]); sign = ","; }
    std::fprintf(stderr, "%s%s\n", text, forced() ? " (TESSERACT_READS_PLACE)" : "");
    if (!p.fits) std::fprintf(stderr, "[memory] WARNING: for %s, %.1f GB more than is in use are needed, and %.1f are free (swap, not planned with: %.1f GB). The run goes on in more turns, and may be ended by the system\n",
                              step, p.needs / kGB, r.free / kGB, static_cast<double>(util::freeSwapBytes()) / kGB);
    p2::JsonObj j;
    j.str("step", step).str("reads", memplan::name(done)).u("packed_bytes", static_cast<unsigned long long>(held)).u("free_bytes", static_cast<unsigned long long>(r.free));
    j.u("needed_bytes", static_cast<unsigned long long>(r.steps)).u("call_bytes", static_cast<unsigned long long>(r.calls)).u("disk_bytes", static_cast<unsigned long long>(std::max(0.0, r.disk)));
    j.b("fits", p.fits);
    keeper->said.push_back(j.done());
}

double disk() { return keeper->where.empty() ? 0 : static_cast<double>(util::freeDiskBytes(keeper->where)) - keeper->toWrite; }

void holdInFile(std::vector<certainty::Library>& libraries, double room) {
    for (certainty::Library& lib : libraries) {
        if (lib.r2.empty() || lib.interleaved || lib.packed()) continue;
        try { lib.held = certainty::HeldPairs::readIntoFile(lib.r1, lib.r2, static_cast<size_t>(std::max(0.0, room)), keeper->where); } catch (const std::bad_alloc&) {}
        if (!lib.held) return;
        room -= static_cast<double>(lib.held->bytes());
    }
}

}  // namespace

void none() { keeper.reset(); }

void leave(double bytes) { if (keeper) keeper->toWrite = bytes; }

void folder(const std::string& path) {
    keeper.reset(new Keeper);
    keeper->where = path;
    if (path.empty()) return;
    std::vector<std::string> stay;
    if (const size_t n = certainty::removeLeftOver(path, stay)) std::fprintf(stderr, "[memory] %zu file%s of packed reads removed that a killed run had left in %s\n", n, n == 1 ? "" : "s", path.c_str());
    for (const std::string& name : stay) std::fprintf(stderr, "[memory] WARNING: %s was left by a killed run and cannot be removed: please delete it\n", name.c_str());
}

void begin(std::vector<certainty::Library>& libraries, const memplan::Late& s, const char* step) {
    if (!keeper) return;
    keeper->sample = s;
    keeper->before = static_cast<double>(util::currentMemoryBytes()) - bytes(libraries, false);
    memplan::Room r;
    r.bases = s.bases;
    r.packed = kPacked * s.bases;
    r.steps = memplan::lastSteps(s, 0);
    r.calls = memplan::calls(s);
    r.free = freeNow();
    r.disk = disk();
    if (bytes(libraries, true) > 0) r.now = Keep::File;       // from a step before
    memplan::Place p = memplan::place(r);
    if (const int f = forced(); f >= 1 && f <= 3) p.keep = static_cast<Keep>(f - 1);
    const auto took = [&] { return bytes(libraries, false) + bytes(libraries, true); };
    Keep done = Keep::Again;
    if (p.keep == Keep::Memory) {
        certainty::hold(libraries, static_cast<size_t>(std::max(0.0, forced() ? 1e18 : r.free - r.steps)));
        if (took() > 0) done = Keep::Memory;
    }
    if ((p.keep == Keep::File || (p.keep == Keep::Memory && done == Keep::Again && p.turns[1] > 0)) && !keeper->where.empty()) {      // or they need more than was thought
        holdInFile(libraries, r.disk);
        if (took() > 0) done = Keep::File;
    }
    for (const certainty::Library& l : libraries) if (l.packed()) keeper->held.push_back(l.held);
    tell(r, p, done, step, took());
}

void laySequenced(SequenceStore& reads) {
    constexpr double kWorth = 2.5e8;                          // bytes: less is not worth a file
    constexpr double kPlenty = 8;                             // bytes a letter of the reads: more than a run has ever taken, which was five
    const double held = static_cast<double>(reads.originalQualityBytes());
    if (!keeper || keeper->where.empty() || !reads.originalsHidden() || held == 0 || forced() == 1 || forced() == 3) return;
    if (!forced() && (held < kWorth || freeNow() > kPlenty * static_cast<double>(reads.totalBases()))) return;
    const double room = disk();
    const bool laid = room > 1.05 * held && reads.layOriginals(keeper->where);
    if (laid) util::giveBackMemory();
    std::fprintf(stderr, "[memory] the letters as sequenced, for the ladder alone: %s (%.2f GB); in use %.2f GB, disk %.1f GB\n", laid ? "in a file" : "in memory, for the disk has no room", held / kGB,
                 static_cast<double>(util::currentMemoryBytes()) / kGB, room / kGB);
}

double needed(const std::vector<certainty::Library>& libraries, memplan::Work kind) {
    if (!keeper || !(keeper->sample.letters > 0)) return 0;
    // A part of what the step needs may be there: what has been taken since begin() is in use now, and not free. It must not be counted twice.
    const double there = static_cast<double>(util::currentMemoryBytes()) - bytes(libraries, false) - keeper->before;
    return memplan::stillNeeded(keeper->sample, kind, there);
}

static double most = 0;
void atMost(double bytes) { most = bytes; }

bool possible(double bytes) {
    if (most > 0) return bytes <= most;
    const double free = static_cast<double>(util::availableMemoryBytes());
    if (free <= 0) return true;                               // the system does not say
    return bytes <= free + (util::leftInBox("/sys/fs/cgroup", "/proc/self/cgroup") > 0 ? 0 : static_cast<double>(util::freeSwapBytes()));
}

void again(const std::vector<certainty::Library>& libraries, memplan::Work kind, const char* step) {
    if (!keeper || !(keeper->sample.letters > 0)) return;
    again(libraries, needed(libraries, kind), memplan::judges(kind) ? memplan::calls(keeper->sample) : 0, step);
}

void again(const std::vector<certainty::Library>& libraries, double needs, double calls, const char* step) {
    if (!keeper) return;
    const double held = bytes(libraries, false);
    if (held == 0 || forced()) {                              // they do not stand in the way, or may not go
        memplan::Place p;
        memplan::Room r;
        r.steps = needs;
        r.calls = calls;
        r.free = freeNow();
        r.disk = disk();
        p.needs = needs + memplan::leastCalls(calls);
        p.fits = p.needs <= r.free;
        if (!p.fits && keeper->short_.insert(step).second)            // the same step comes many times
            tell(r, p, held > 0 ? Keep::Memory : bytes(libraries, true) > 0 ? Keep::File : Keep::Again, step, held + bytes(libraries, true));
        return;
    }
    memplan::Room r;
    r.packed = held;
    r.bases = held / kPacked;
    r.steps = needs;
    r.calls = calls;
    r.free = freeNow() + held;
    r.disk = disk();
    r.now = Keep::Memory;
    memplan::Place p = memplan::place(r);
    if (p.keep == Keep::Memory) return;
    Keep done = p.keep;
    for (const certainty::Library& l : libraries) {
        if (!l.packed() || l.packed()->inFile()) continue;
        if (done == Keep::File && l.held->intoFile(keeper->where)) continue;
        done = Keep::Again;                                   // the disk could not take them after all
        l.held->letGo();
    }
    util::giveBackMemory();
    tell(r, p, done, step, bytes(libraries, true));
}

bool letGo() {
    bool some = false;
    if (keeper) for (const auto& w : keeper->held)
        if (const auto h = w.lock(); h && !h->gone() && !h->inFile()) { h->letGo(); some = true; }
    if (!some) return false;
    util::giveBackMemory();
    std::fprintf(stderr, "[memory] WARNING: no memory is left for a list that has to come back: the reads that were kept have gone, and the gz files are read again\n");
    return true;
}

std::string json() {
    std::string all;
    if (keeper) for (const std::string& s : keeper->said) all += (all.empty() ? "" : ",") + s;
    return all.empty() ? "" : "[" + all + "]";
}

}  // namespace readsplace
}  // namespace ts
