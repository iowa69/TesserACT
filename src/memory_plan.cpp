#include "memory_plan.h"

#include "base_certainty.h"
#include "envflags.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace ts {
namespace memplan {

namespace {

constexpr double kGB = 1073741824.0;
constexpr double kOff = 1.25;            // a forecast may be too high by this much
constexpr double kThread = 5e6;          // what a thread holds in the last steps beside the 5 MB of the program: 2 to 12 threads were compared on the same data, 4 MB at most

}  // namespace

bool lean() { return env::on("TESSERACT_LEAN", false); }

Late late(double letters, double reads, double bases, double seenThrice, double threads) {
    Late s;
    s.threads = threads;
    s.letters = letters;
    s.reads = reads;
    s.bases = bases;
    // Words that two reads show are often errors, those of three hardly ever. Letters in doubt and letters to be asked, for each of them:
    // 0.6 and 1.1 in a small mixture, 0.9 and 3.3 in a sample of 1 GB, 1.9 and 4.3 in one of 5 GB.
    // Two strains at great depth leave few such words, and yet one letter in six was asked and one in twelve was in doubt at first.
    s.single = std::min(letters, std::max(0.1 * letters, 1.95 * seenThrice));
    s.asked = std::min(letters, std::max(0.2 * letters, 4.5 * seenThrice));
    return s;
}

double calls(const Late& s) { return std::min(0.45 * s.bases, 25 * s.asked); }       // a byte each, and twelve for a read on a stretch of letters

namespace {
double index(const Late& s) { return 11 * s.letters; }                                 // WordPlaces
double counts(const Late& s) { return 8.5 * s.letters + 16 * s.reads + 4.2 * s.asked; }      // base_certainty.cpp: of the calls; the place of every read; the letters that are asked
double some(const Late& s) { return reading(s.threads); }
}  // namespace

double reading(double threads) { return 1e8 + kThread * threads; }

double stillNeeded(const Late& s, Work w, double there) {
    return std::max(needs(s, w) - std::max(0.0, there), some(s) + index(s) + (judges(w) ? counts(s) : 0));
}

double needs(const Late& s, Work w) {
    constexpr double site = sizeof(certainty::Site), many = 1 << 20;                   // a letter in doubt in the list; lists of so many are packed while nobody looks at them
    const double away = 8.5 * s.single + (site - 8.5) * std::min(s.single, many);
    // The letters of records that nobody reads for a while are packed, three texts of them (texts_away.h): where they are fewer than 2^24 they stay as they are.
    const double unread = std::max(0.0, s.letters - (1 << 24) / 3.0);
    const double index = memplan::index(s), counts = memplan::counts(s), some = memplan::some(s);
    // Bytes a letter: counted for the indices, the tables and the list; for the records and their copies, which every step has more of, measured in a
    // run of the 1 GB sample (tests/test_memory_plan.cpp), the same in one of a hundredth of its size, and in one of 5 GB, by which the thin places and the ends were raised.
    switch (w) {
        case Work::FirstJudging: return some + counts + std::max(index, site * s.single + 4 * s.letters);       // the index goes before the list of letters comes
        case Work::Thin: return some + index + 7 * s.letters + site * s.single + 80 * s.reads;                  // thin_places.cpp: the list, what every letter is worth, the molecules
        case Work::Ends: return some + 26 * s.letters - 2.25 * unread + s.bases / 2 + 40 * s.reads + 2 * away;       // end_state.cpp, one_place.cpp: contigs and segments, the copy of the records, the molecules near an end
        case Work::Copies: return some + 19 * s.letters + 13 * s.reads + std::min(kLeastCalls, 4 * s.bases) + 2 * away;      // copy_bases.cpp: index, text and counts, the pairs over a letter, placements
        case Work::Judging: return some + counts + index + 13 * s.letters - 4.75 * unread + 2 * away;       // one_place.cpp
        case Work::Mosaic: return some + counts + index + 21 * s.letters - 7.5 * unread + 2 * away;         // mosaic_open.cpp
        case Work::OwnCopies: return some + 34 * s.letters + away;                                   // own_copy.cpp: the records as for Finish, the words of the copies and of the pieces' depths
        case Work::ShortPieces: return some + 20 * s.letters + away;                                 // short_pieces.h: the records as for Finish, a copy with the open letters, the words of the pieces
        case Work::Circles: return some + 31 * s.letters + 20 * s.reads + away;                      // p2_emit.cpp: two indices, the pieces, the place of every read
        case Work::Finish: return some + 30 * s.letters + away;                                      // p2_emitb.cpp: the records as they were at each step, the words of the contig ends, one in eight of all words
    }
    return 0;
}

bool judges(Work w) { return w == Work::FirstJudging || w == Work::Judging || w == Work::Mosaic; }

double lastSteps(const Late& s, double calls) {
    double most = 0;
    for (const Work w : {Work::FirstJudging, Work::Thin, Work::Circles, Work::Ends, Work::Copies, Work::Judging, Work::Mosaic, Work::OwnCopies, Work::ShortPieces, Work::Finish}) most = std::max(most, needs(s, w) + (judges(w) ? calls : 0));
    return most;
}

const char* name(Keep k) { return k == Keep::Memory ? "in memory" : k == Keep::File ? "in a file" : "gz again"; }

double leastCalls(double all) { return std::max(std::min(all, kLeastCalls), all / kMostTurns); }

double roomInTurns(double room, double all, double largest) { return room >= all ? room : std::max(room, all / kMostTurns + largest); }

std::string manyTurns(const char* step, size_t turns, size_t passes, double seconds, double all, double room, double free) {
    if (static_cast<double>(turns) <= kFewTurns) return "";
    char text[512];
    std::snprintf(text, sizeof(text), "[memory] WARNING: %s goes through all reads %zu times more, which takes about %.0f minutes (%.0f seconds each time): it would need %.0f MB to do it at once, "
                  "%.0f MB are free, and it takes %.0f MB at a time. The result is the same. A larger --max-memory, or closing other programs, makes it faster",
                  step, passes, std::ceil(static_cast<double>(passes) * seconds / 60), seconds, all / 1048576.0, free / 1048576.0, room / 1048576.0);
    return text;
}

Place place(const Room& r) {
    // Seconds: a pass over the reads, its work left out where it is the same; what unpacking the gz files adds to it (two threads can do that and no more);
    // a disk. Rough figures do, for the ways are far apart: a pass more costs as much as writing the file.
    constexpr double kPass = 1.8e8, kUnpack = 2.5e8, kWrite = 3e8, kCached = 5e9, kFromDisk = 5e8;       // letters, letters, bytes, bytes, bytes a second
    constexpr double kJudgements = 13, kOthers = 12;                                   // of an assembly with --meta: 13 judgements of two passes a turn
    Place out;
    double best = 0, least = 0;
    bool any = false;
    for (const Keep k : {Keep::Memory, Keep::File, Keep::Again}) {
        const size_t i = static_cast<size_t>(k);
        const double held = k == Keep::Memory ? r.packed : 0, left = r.free - r.steps - held, wanted = leastCalls(r.calls);
        if (k == Keep::File && r.now != Keep::File && r.disk < 1.05 * r.packed) continue;
        if (k == Keep::Memory && r.now == Keep::File) continue;                        // the system keeps the file in what is free
        const double turns = r.calls > 0 ? std::min(kMostTurns, std::ceil(r.calls / std::max(left, kLeastCalls / 16))) : 1, passes = kJudgements * 2 * turns + kOthers;
        double each = r.bases / kPass, once = 0;
        if (k == Keep::Again) each += r.bases / kUnpack;
        else if (r.now == Keep::Again) once += r.bases / (kPass / 2);                  // unpacked once
        if (k == Keep::File) {
            each += r.packed / (left - r.calls > r.packed ? kCached : kFromDisk);
            if (r.now != Keep::File) once += r.packed / kWrite;
        }
        out.turns[i] = turns;
        out.seconds[i] = passes * each + once;
        const double needs = r.steps + wanted + held;
        const bool fits = left >= wanted;
        if (fits ? !out.fits || out.seconds[i] < best : !out.fits && (!any || needs < least)) {
            out.keep = k;
            out.fits = fits;
            best = out.seconds[i];
            least = out.needs = needs;
        }
        any = true;
    }
    return out;
}

std::vector<Step> forecast(const Sample& s) {
    const Late l = late(s.letters, s.reads, s.bases, s.thrice, s.threads);
    const double program = 4e7 + 5e6 * s.threads;
    const double ladder = program + s.store + s.early;
    const double after = program + s.store - s.bases / 8;                              // the marks of the letters that the graph confirms are gone
    const double counting = std::min(1.2 * kGB, 1.8 * s.bases) + 8 * s.counted + 4 * s.twice;      // counter.cpp: runs that are being sorted, sealed shards
    const double correcting = 11.4 * s.counted + 21 * s.twice;                         // the table of all words, and those trusted with their neighbours
    // Two lists grow with what two or three reads show, faster than the reads do, and nobody knows them before they are made. Words seen three times stand for
    // them: by the most of seven samples, 10 records of a read word at a doubtful place or beside one for each of these words, of which three in four at the most
    // are of the places and kept (letter_rates.cpp: 8 bytes, and up to half as much again while a list grows), and an open end of the graph for forty (dropout_bridge.cpp:
    // for each of them the seeds of its first letters, and two tables of counters, one for 32 bases).
    const double sharedErrors = 20 * s.twice + 90 * s.thrice, corrected = std::max(counting, correcting);
    const double openEnds = 1.5e8 + 16 * s.words + 150 * s.thrice, repeats = 1e8 + 24 * s.words + 160 * s.reads;
    return {{"correction", ladder + std::max(corrected, sharedErrors), std::max(0.0, sharedErrors - corrected)},
            {"ladder", ladder + 42 * s.words},
            {"repeats", after + std::max(repeats, openEnds), std::max(0.0, openEnds - repeats)},
            {"last steps", after + 7 * s.letters + lastSteps(l, leastCalls(calls(l)))}};      // without the reads: they are kept in memory only where there is room
}

Step largest(const std::vector<Step>& steps) {
    return *std::max_element(steps.begin(), steps.end(), [](const Step& a, const Step& b) { return a.bytes < b.bytes; });
}

Verdict judge(const std::vector<Step>& steps, long long limit, bool asked, long long available, long long swap) {
    const Step most = largest(steps);
    Verdict v;
    v.tooMuch = (limit > 0 && most.bytes > static_cast<double>(limit)) || (available > 0 && most.bytes > static_cast<double>(available));
    double counted = 0;
    for (const Step& s : steps) counted = std::max(counted, s.bytes - s.estimated);
    const bool overLimit = asked && limit > 0 && counted > kOff * static_cast<double>(limit);
    // Nobody has given a limit, and the system would end the run. Who gives one that is enough has the run.
    const bool overAll = !asked && available > 0 && counted > kOff * static_cast<double>(available) + static_cast<double>(swap);
    v.stop = overLimit || overAll;
    char text[512];
    std::string each;
    for (const Step& s : steps) {
        std::snprintf(text, sizeof(text), "%s%s %.1f GB", each.empty() ? "" : ", ", s.name, s.bytes / kGB);
        each += text;
    }
    std::snprintf(text, sizeof(text), "[memory] %s: this run will need about %.1f GB at its largest (%s); allowed %.1f GB, free for it %.1f GB", v.tooMuch ? "WARNING" : "forecast",
                  most.bytes / kGB, each.c_str(), static_cast<double>(limit) / kGB, static_cast<double>(available) / kGB);
    v.line = text;
    if (swap > 0 && v.tooMuch) { std::snprintf(text, sizeof(text), ", and %.1f GB of swap that is not planned with", static_cast<double>(swap) / kGB); v.line += text; }
    if (v.tooMuch) v.line += ". It may be stopped or become very slow: close other programs, take a computer with more memory, or give fewer reads";
    if (overAll) { std::snprintf(text, sizeof(text), "; --max-memory %.0f runs it all the same", std::ceil(most.bytes / kGB)); v.line += text; }
    const auto over = [&](double bytes) { return (limit > 0 && bytes > static_cast<double>(limit)) || (available > 0 && bytes > static_cast<double>(available)); };
    for (const Step& s : steps) {
        if (s.estimated <= 0 || !over(s.bytes)) continue;
        std::snprintf(text, sizeof(text), ". Of the %s, %.1f GB are only an estimate: it can be much less, most of all with few reads over each letter", s.name, s.estimated / kGB);
        v.line += text;
    }
    return v;
}

}  // namespace memplan
}  // namespace ts
