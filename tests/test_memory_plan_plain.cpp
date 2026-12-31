// The forecast of the memory for one genome (memplan::plain, TESSERACT_LEAN = 0): the test of commit 1b3b65a, whose forecast it is. What was right for isolates then has to stay
// so. The forecast for --meta: test_memory_plan.cpp.
#include "memory_plan.h"
#include "util.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace ts;

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}
constexpr double kGB = 1073741824.0;
bool has(const std::string& s, const char* part) { return s.find(part) != std::string::npos; }
memplan::Sample sample(double reads, double bases, double words) {
    memplan::Sample s;
    s.reads = reads; s.bases = bases; s.words = s.letters = s.counted = s.twice = words;
    s.store = 0.5 * bases + 8 * reads;
    return s;
}
}  // namespace

int main() {
    {   // more of anything never needs less
        const memplan::Sample one = sample(2e6, 3e8, 1e7);
        const double base = memplan::largest(memplan::plain::forecast(one)).bytes;
        check(memplan::largest(memplan::plain::forecast(sample(4e6, 3e8, 1e7))).bytes >= base, "more reads");
        check(memplan::largest(memplan::plain::forecast(sample(2e6, 6e8, 1e7))).bytes >= base, "more letters in the reads");
        check(memplan::largest(memplan::plain::forecast(sample(2e6, 3e8, 3e7))).bytes > base, "more words");
        check(base > one.store, "a run needs more than its reads");
    }
    {   // recorded runs: the largest memory of the steps before the words of the last rung are joined, and after; bytes / 2^20
        struct Run { const char* name; double reads, bases, originals, counted, twice, single, threads, correction, ladder, repeats, last; };   // last: without the reads that are kept for these steps
        const std::vector<Run> runs{
            {"tiny", 133590, 20029993, 19, 5706689, 3966085, 0, 3, 182, 205, 257, 433},
            {"thin isolate", 499120, 74613405, 71, 7529231, 5689910, 0, 3, 288, 331, 388, 591},
            {"two strains", 2020690, 302981352, 289, 21195600, 6634109, 0, 3, 1000, 897, 839, 1399},
            {"metagenome", 7508956, 1125888453, 1074, 110849342, 51697342, 0, 10, 3992, 4044, 2993, 0},
            // engine 1.9.3, --meta: the letters that one molecule alone shows are listed
            {"tiny, small letters", 133590, 20029993, 19, 5706689, 3966085, 1040397, 3, 0, 0, 0, 609},
            {"metagenome, small letters", 7508956, 1125888453, 1074, 110849342, 51697342, 6078913, 24, 3666, 3656, 2632, 5088},
        };
        for (const Run& r : runs) {
            memplan::Sample s;
            s.reads = r.reads; s.bases = r.bases; s.counted = r.counted; s.twice = r.twice; s.thrice = r.single; s.threads = r.threads;
            s.store = 0.5 * r.bases + 8 * r.reads;
            s.early = r.originals * 1048576;
            s.words = 1.1 * r.twice;
            s.letters = 1.25 * r.twice;
            const std::vector<memplan::Step> steps = memplan::plain::forecast(s);
            const double measured[4] = {r.correction, r.ladder, r.repeats, r.last};
            for (size_t i = 0; i < 4; ++i) {
                if (measured[i] == 0) continue;
                const double by = steps[i].bytes / 1048576 / measured[i];
                char text[160];
                std::snprintf(text, sizeof(text), "%s, %s: foretold %.0f MB, measured %.0f MB", r.name, steps[i].name, steps[i].bytes / 1048576, measured[i]);
                check(by > (i == 3 ? 1.0 : 0.85) && by < 1.5, text);      // of the last steps, where the peak is, never less than there was
                std::printf("%s (%.2f)\n", text, by);
            }
        }
        check(memplan::plain::lastSteps(5e6, 1e6, 1.5e8, 1e6) > memplan::plain::lastSteps(5e6, 1e6, 1.5e8) && memplan::plain::roomForReads(3e8, 3.3e7, 5e9, 0, static_cast<long long>(16 * kGB), 0, 0, 1e7) <
              memplan::plain::roomForReads(3e8, 3.3e7, 5e9, 0, static_cast<long long>(16 * kGB), 0), "listed letters take room from the reads that are kept");
    }
    {   // the message
        const std::vector<memplan::Step> steps{{"counting words", 4 * kGB}, {"last steps", 10 * kGB}, {"repeats", 6 * kGB}};
        check(memplan::largest(steps).bytes == 10 * kGB, "the largest step counts");
        const auto fine = memplan::plain::judge(steps, static_cast<long long>(20 * kGB), false, static_cast<long long>(16 * kGB));
        check(!fine.tooMuch && !fine.stop && has(fine.line, "[memory] forecast") && has(fine.line, "10.0 GB"), "enough: one line, no warning: " + fine.line);
        const auto full = memplan::plain::judge(steps, static_cast<long long>(20 * kGB), false, static_cast<long long>(8 * kGB));
        check(full.tooMuch && !full.stop && has(full.line, "WARNING") && has(full.line, "last steps"), "other programs take the room: a warning, no end: " + full.line);
        const auto little = memplan::plain::judge(steps, static_cast<long long>(5 * kGB), false, static_cast<long long>(16 * kGB));
        check(little.tooMuch && !little.stop, "a limit nobody asked for never ends a run");
        const auto near = memplan::plain::judge(steps, static_cast<long long>(9 * kGB), true, static_cast<long long>(16 * kGB));
        check(near.tooMuch && !near.stop, "slightly above the limit asked for: a warning, the forecast may be off");
        const auto far = memplan::plain::judge(steps, static_cast<long long>(5 * kGB), true, static_cast<long long>(16 * kGB));
        check(far.tooMuch && far.stop, "twice the limit asked for: the run ends now and not after hours");
        const auto unknown = memplan::plain::judge(steps, 0, false, 0);
        check(!unknown.tooMuch && !unknown.stop, "a system that says nothing is not warned about");
    }
    {   // the room for the reads of the last steps: never above the peak so far or half of the machine
        const double letters = 5e6, reads = 1e6, bases = 1.5e8;
        const long long total = static_cast<long long>(32 * kGB), now = static_cast<long long>(1 * kGB), peak = static_cast<long long>(2 * kGB);
        const size_t room = memplan::plain::roomForReads(letters, reads, bases, now, peak, total);
        check(static_cast<double>(room) + static_cast<double>(now) + memplan::plain::lastSteps(letters, reads, bases) <= 16 * kGB + 1, "within half of the machine");
        check(room > static_cast<size_t>(reads) * 100, "an isolate keeps its reads");
        check(memplan::plain::roomForReads(letters, reads, bases, static_cast<long long>(16 * kGB), peak, total) == 0, "no room, no reads kept");
        check(memplan::plain::roomForReads(3e8, 3.3e7, 5e9, static_cast<long long>(5 * kGB), static_cast<long long>(18 * kGB), static_cast<long long>(29 * kGB)) < size_t{5} << 30,
              "a full sample on a small computer: only what is really left");
        // What is free now decides where it is less; where it is enough, or not known, nothing changes.
        const auto gb = [](double x) { return static_cast<long long>(x * kGB); };
        check(memplan::plain::roomForReads(letters, reads, bases, now, peak, total, 0) == room && memplan::plain::roomForReads(letters, reads, bases, now, peak, total, gb(30)) == room, "free enough or not known: as before");
        check(memplan::plain::roomForReads(5e6, 5.6e6, 8.4e8, gb(1), gb(2), gb(8), gb(3.5)) > size_t{1} << 30, "a deep isolate on a computer of 8 GB with 3.5 free keeps its reads");
        check(memplan::plain::roomForReads(letters, reads, bases, now, peak, total, gb(0.5)) == 0 && memplan::plain::roomForReads(letters, reads, bases, now, peak, total, 1) == 0, "hardly anything free: no reads kept");
        const double full = memplan::plain::lastSteps(2.76e8, 3.33e7, 5e9);
        const auto fullRoom = [&](double held, double free) { return static_cast<double>(memplan::plain::roomForReads(2.76e8, 3.33e7, 5e9, gb(4.5), gb(held), gb(30), gb(free))); };
        check(fullRoom(22, 24) > 4.5 * kGB, "the full sample keeps its reads where they fit");
        check(fullRoom(22, 15) < 4.2 * kGB && fullRoom(22, 15) <= std::max(0.0, 0.9 * 15 * kGB - memplan::plain::kAbove * full) + 1, "and not where other programs leave 15 GB");
        for (double free = 1; free < 24; free += 0.5) check(fullRoom(22, free) <= fullRoom(22, free + 0.5), "less free, never more room");
    }
    {   // the room of one turn: below the first peak, within what is free now, never under the least
        const auto gb = [](double x) { return static_cast<long long>(x * kGB); };
        const size_t least = size_t{1} << 29;
        const auto is = [](size_t room, double x) { return std::abs(static_cast<double>(room) - x * kGB) < 1e3; };
        check(is(util::roomBelow(gb(10), gb(4), 0, least, 0), 5.4) && is(util::roomBelow(gb(10), gb(4), gb(20), least, 0), 5.4), "free enough or not known: nine tenths of what is left below the peak");
        check(is(util::roomBelow(gb(10), gb(4), gb(2), least, 0), 1.8) && is(util::roomBelow(gb(10), gb(4), gb(2), least, 0.3 * kGB), 1.5), "less is free: nine tenths of that, without what else is needed");
        check(util::roomBelow(gb(10), gb(4), 1, least, 0) == least && util::roomBelow(gb(4), gb(5), gb(20), least, 0) == least, "never under the least");
    }
    std::printf("%s: %d checks, %d failures\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
