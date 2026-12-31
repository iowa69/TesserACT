// The forecast of the memory: its rules, and that it says loudly, and early, what the user has to know.
#include "memory_plan.h"
#include "util.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include <sys/stat.h>
#include <unistd.h>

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
    ::unsetenv("TESSERACT_LEAN");
    check(!memplan::lean(), "nobody asks for it: the way of one genome");
    ::setenv("TESSERACT_LEAN", "1", 1);
    check(memplan::lean(), "--meta asks for it");
    {   // more of anything never needs less
        const memplan::Sample one = sample(2e6, 3e8, 1e7);
        const double base = memplan::largest(memplan::forecast(one)).bytes;
        check(memplan::largest(memplan::forecast(sample(4e6, 3e8, 1e7))).bytes >= base, "more reads");
        check(memplan::largest(memplan::forecast(sample(2e6, 6e8, 1e7))).bytes >= base, "more letters in the reads");
        check(memplan::largest(memplan::forecast(sample(2e6, 3e8, 3e7))).bytes > base, "more words");
        check(base > one.store, "a run needs more than its reads");
    }
    {   // recorded runs: the largest memory of the steps before the words of the last rung are joined, and after; bytes / 2^20
        struct Run { const char* name; double reads, bases, originals, counted, twice, thrice, threads, correction, ladder, repeats, last; };   // last: without the reads that are kept for these steps
        const std::vector<Run> runs{
            {"tiny", 133590, 20029993, 19, 5706689, 3966085, 0, 3, 182, 205, 257, 0},
            {"thin isolate", 499120, 74613405, 71, 7529231, 5689910, 0, 3, 288, 331, 388, 0},
            {"two strains", 2020690, 302981352, 289, 21195600, 6634109, 0, 3, 1000, 897, 839, 0},
            {"metagenome", 7508956, 1125888453, 1074, 110849342, 51697342, 0, 10, 3992, 4044, 2993, 0},
            // Engine 1.9.3: the letters that one molecule alone shows are listed. The last steps of the runs above were those of an older engine, which
            // held the calls and the list of these letters in another way: 0, not compared.
            // The last steps of the three small ones were measured on 29 Dec 2026 with 5 threads and the code that became commit d855eef: a mixture of small
            // genomes and one of two strains with --meta, and an isolate thinned to 13 reads over each letter. For the two strains the 253 MB of the reads,
            // which were kept in memory, are taken off; the other two had them in a file.
            {"metagenome, small letters", 7508956, 1125888453, 1074, 110849342, 51697342, 6078913, 24, 3666, 3656, 2632, 0},
            // the run of a sample of 5 GB that the system ended in its first judgement, engine 1.9.3a0. From the steps of its open ends 6943 MB are taken off: they had
            // two tables of 4096 bytes each, and an end now has a counter for 32 bases of its unitig, 15 on the mean. From its last ones 2350 MB: see the judgement below.
            // Its correction went to 22998 MB for a list of 5476 MB and the sorted copy beside it (letter_rates.cpp); of that list less than half is kept now, without a copy,
            // and its largest step is the table of the words, by its trace.
            {"s5000, small letters", 33284474, 4990664524, 4759, 591306568, 250968039, 35544329, 24, 17084, 19023, 16824 - 6943, 19320 - 2350},
            // The same sample in a later run, by its trace: with the letters as sequenced in memory.
            {"s5000 again", 33215662, 4982285157, 3564, 648818655, 335570763, 44057535, 24, 18151, 21896, 0, 0},
            // Another sample of the same size, which nothing was fitted to: 594.9 million words, of which half stand in one read.
            {"another of 5 GB", 33277086, 4991498265, 3570, 594905163, 305454044, 42985535, 24, 19798, 20320, 0, 0},
            // The early steps of these two were measured on 29 Dec 2026 with 5 threads and commit 42bcd99.
            {"tiny, small letters", 133590, 20029993, 19, 5706689, 3966085, 1040397, 5, 185, 242, 254, 489},
            {"isolate of less depth, small letters", 499120, 74613405, 71, 7529231, 5689910, 74684, 5, 311, 355, 394, 488},
            {"two strains, small letters", 2020690, 302981352, 289, 21195600, 6634109, 17114, 5, 0, 0, 0, 857},
        };
        for (const Run& r : runs) {
            memplan::Sample s;
            s.reads = r.reads; s.bases = r.bases; s.counted = r.counted; s.twice = r.twice; s.thrice = r.thrice; s.threads = r.threads;
            s.store = 0.5 * r.bases + 8 * r.reads;
            s.early = r.originals * 1048576;
            s.words = 1.1 * r.twice;
            s.letters = 1.25 * r.twice;
            const std::vector<memplan::Step> steps = memplan::forecast(s);
            const double measured[4] = {r.correction, r.ladder, r.repeats, r.last};
            for (size_t i = 0; i < 4; ++i) {
                if (measured[i] == 0) continue;
                const double by = steps[i].bytes / 1048576 / measured[i], counted = (steps[i].bytes - steps[i].estimated) / 1048576 / measured[i];
                char text[160];
                std::snprintf(text, sizeof(text), "%s, %s: foretold %.0f MB, measured %.0f MB", r.name, steps[i].name, steps[i].bytes / 1048576, measured[i]);
                // Of the last steps, where the peak is, never less than there was. And as much as half a GB more in a small sample: the placements over the
                // copies are as many as a genome has repeats, which nobody knows then; the forecast takes the most, which is that (kLeastCalls). A small sample is told
                // to need half a GB too much, which no computer lacks; a large one, for which the forecast is made, is not off by more than half.
                // What is only estimated (Step::estimated) is 2.5 times too much in the small mixture, whose reads are few over each letter: there the bound
                // is for what is counted, and no run is refused for the rest.
                check(by > (i == 3 ? 1.0 : 0.85) && ((r.bases > 1e9 ? by : counted) < 1.5 || (i == 3 && steps[i].bytes / 1048576 - measured[i] < 512)), text);
                std::printf("%s (%.2f; what is counted %.2f)\n", text, by, counted);
            }
        }
    }
    {   // The steps one by one, in the run of a sample of 1 GB with 24 threads and --max-memory 5 (commit af88061): the largest memory of each without
        // the 911 MB that were in use before them and without the reads. In two of them the list of the letters in doubt still lay in memory as it is,
        // 209 MB more than packed: these are taken off. The letters of the records that a step does not read were not packed then, and texts that it had done with were still there: 2.25, 4.75
        // and 7.5 bytes for a letter are taken off for the ends, the joins and the opened contigs, by the count of the copies. The tables of the last checks take 589 MB less since: 708 and not 1297, that step alone on the contigs and reads of such a run.
        const memplan::Late l = memplan::late(57303556, 7508956, 1125888453, 6078913, 24);
        const struct { const char* name; memplan::Work work; double measured; } steps[] = {
            {"the first judgement", memplan::Work::FirstJudging, 1707}, {"the thin places", memplan::Work::Thin, 1798}, {"the circles", memplan::Work::Circles, 2261 - 209},
            {"the reads over two contigs", memplan::Work::Ends, 2404 - 123}, {"the letters of copies", memplan::Work::Copies, 1322}, {"a judgement of the joins", memplan::Work::Judging, 2479 - 260},
            {"a judgement of the opened contigs", memplan::Work::Mosaic, 2913 - 410}, {"the last checks", memplan::Work::Finish, 2741 - 209 - 589}};
        for (const auto& s : steps) {
            const double told = (memplan::needs(l, s.work) + (memplan::judges(s.work) ? memplan::calls(l) : 0)) / 1048576, by = told / s.measured;
            std::printf("sample of 1 GB, %s: foretold %.0f MB, measured %.0f MB (%.2f)\n", s.name, told, s.measured, by);
            check(by >= 1.0 && by < 1.7, std::string("sample of 1 GB, ") + s.name + ": " + std::to_string(by));
        }
    }
    {   // The same in the full run of the sample of 5 GB, 24 threads, --max-memory 26 (commit e5b93f5), the reads in a file: 4116 MB were in use when these steps
        // began. in: in use when the step began, by the trace; most: its largest memory; beside: a copy of the records lay there that is not of this step. What it is told to need still is never less than it took, and not much more: with
        // what is there counted twice, 15.3 GB were asked for the judgement of the opened contigs, which took 7.7, and it was said that they are not free.
        const memplan::Late l = memplan::late(328.5e6, 33284474, 4990664524, 35544329, 24);
        // Here, too, the letters that are packed since are taken off, by the same count: from what lay there when the step began and from its largest memory.
        const double before = 4116;
        const struct { const char* name; memplan::Work work; double in, most; bool beside = false; } steps[] = {
            {"the thin places", memplan::Work::Thin, 5032, 16767}, {"the letters of copies", memplan::Work::Copies, 4636, 10731}, {"the circles", memplan::Work::Circles, 5310, 13749},
            {"the contig ends", memplan::Work::Ends, 6376, 17076 - 705}, {"the letters of copies beside a copy", memplan::Work::Copies, 11468, 14468, true}, {"a judgement of the joins", memplan::Work::Judging, 11468 - 1488, 16638 - 1488},
            {"the places of the contigs", memplan::Work::Ends, 11457 - 705, 15014 - 705}, {"a judgement of the opened contigs", memplan::Work::Mosaic, 11469 - 2350, 19320 - 2350}};
        for (const auto& s : steps) {
            const double calls = memplan::judges(s.work) ? memplan::calls(l) : 0, all = (memplan::needs(l, s.work) + calls) / 1048576, still = (memplan::stillNeeded(l, s.work, (s.in - before) * 1048576) + calls) / 1048576;
            std::printf("sample of 5 GB, %s: %.0f MB in all, measured %.0f; still %.0f MB, measured %.0f\n", s.name, all, s.most - before, still, s.most - s.in);
            if (!s.beside) check(all >= s.most - before && all < 1.7 * (s.most - before), std::string("sample of 5 GB, ") + s.name + ": " + std::to_string(all));
            check(still >= s.most - s.in && still < 1.9 * (s.most - s.in), std::string("sample of 5 GB, still for ") + s.name + ": " + std::to_string(still));
        }
        // Behind them that run went from 13535 to 18177 MB for the own copies, as they were made then, to 15514 for the choice of the short pieces and to 13277 for the last checks. On
        // the graph and the reads of that run the own copies take 0.8 GB now, beside the 9842 MB that are left when the list of the letters in doubt is packed and freed memory has gone
        // back. The other two are reckoned from the words of that run: 47.5 million letters of short pieces, 18 bytes each, beside the 7012 MB that were in use with the list packed; and
        // for the last checks 1912 MB less, of the words of 99738 contigs, of the tables of 119318 ends and of 83362776 words of the self-check.
        const double own = memplan::needs(l, memplan::Work::OwnCopies) / 1048576, pieces = memplan::needs(l, memplan::Work::ShortPieces) / 1048576, last = memplan::needs(l, memplan::Work::Finish) / 1048576;
        const double piecesNow = 7012 + 300 + 47.5e6 * 18 / 1048576 - before, lastNow = 13277 - 1912 - before;
        std::printf("sample of 5 GB: the own copies %.0f MB, the short pieces %.0f of %.0f, the last checks %.0f of %.0f\n", own, pieces, piecesNow, last, lastNow);
        check(own >= 9842 + 800 - before, "sample of 5 GB, the own copies: " + std::to_string(own));
        check(pieces >= piecesNow && pieces < 2 * piecesNow, "sample of 5 GB, the short pieces: " + std::to_string(pieces));
        check(last >= lastNow && last < 1.7 * lastNow, "sample of 5 GB, the last checks: " + std::to_string(last));
        const double first = (memplan::needs(l, memplan::Work::FirstJudging) + memplan::calls(l)) / 1048576;
        check(first >= 16204 - before && first < 1.5 * (16204 - before), "sample of 5 GB, the first judgement: " + std::to_string(first));
        const double told = memplan::stillNeeded(l, memplan::Work::Mosaic, (11.42 - 4.02) * kGB) + memplan::leastCalls(memplan::calls(l));
        check(told < 13.72 * kGB, "the judgement of the opened contigs fitted, and that is what is told: " + std::to_string(told / kGB));
        check(memplan::stillNeeded(l, memplan::Work::Thin, 0) == memplan::needs(l, memplan::Work::Thin) && memplan::stillNeeded(l, memplan::Work::Thin, -5e9) == memplan::needs(l, memplan::Work::Thin),
              "nothing there yet: all of it");
    }
    {   // one judgement alone, of 64.5 Mb of contigs with all reads of a sample of 1 GB, the reads in a file: the largest memory was 2064 MB
        const memplan::Late l = memplan::late(64530433, 7508956, 1125888453, 6078913, 6);
        const double by = (memplan::needs(l, memplan::Work::FirstJudging) + memplan::calls(l)) / 1048576 / 2064;
        check(by > 1.0 && by < 1.5, "a judgement of the sample of 1 GB: foretold " + std::to_string(by) + " times what was measured");
    }
    {   // No run is refused with a limit under which it was run on 29 Dec 2026, 5 threads: the small mixture held --max-memory 0.4825 (494 MB), at most 491 MB, and gave the same files;
        // the thinned isolate held 0.63 (645 MB), at most 473 MB, and gave the same files. (With 0.5 it is refused, as ever: its last steps are told to need 0.7 GB, and that is counted.)
        const struct { const char* name; double reads, bases, originals, counted, twice, thrice, limit; } held[] = {
            {"tiny", 133590, 20029993, 19, 5706689, 3966085, 1040397, 0.4825}, {"isolate of less depth", 499120, 74613405, 71, 7529231, 5689910, 74684, 0.63}};
        for (const auto& r : held) {
            memplan::Sample s;
            s.reads = r.reads; s.bases = r.bases; s.counted = r.counted; s.twice = r.twice; s.thrice = r.thrice; s.threads = 5;
            s.store = 0.5 * r.bases + 8 * r.reads; s.early = r.originals * 1048576; s.words = 1.1 * r.twice; s.letters = 1.25 * r.twice;
            const auto v = memplan::judge(memplan::forecast(s), static_cast<long long>(r.limit * kGB), true, static_cast<long long>(16 * kGB));
            check(v.tooMuch && !v.stop, std::string(r.name) + ": warned, not refused, with a limit that it keeps: " + v.line);
        }
    }
    {   // the message
        const std::vector<memplan::Step> steps{{"counting words", 4 * kGB}, {"last steps", 10 * kGB}, {"repeats", 6 * kGB}};
        check(memplan::largest(steps).bytes == 10 * kGB, "the largest step counts");
        const auto fine = memplan::judge(steps, static_cast<long long>(20 * kGB), false, static_cast<long long>(16 * kGB));
        check(!fine.tooMuch && !fine.stop && has(fine.line, "[memory] forecast") && has(fine.line, "10.0 GB"), "enough: one line, no warning: " + fine.line);
        const auto full = memplan::judge(steps, static_cast<long long>(20 * kGB), false, static_cast<long long>(8 * kGB));
        check(full.tooMuch && !full.stop && has(full.line, "WARNING") && has(full.line, "last steps"), "other programs take the room: a warning, no end: " + full.line);
        const auto little = memplan::judge(steps, static_cast<long long>(5 * kGB), false, static_cast<long long>(16 * kGB));
        check(little.tooMuch && !little.stop, "a limit nobody asked for never ends a run");
        const auto near = memplan::judge(steps, static_cast<long long>(9 * kGB), true, static_cast<long long>(16 * kGB));
        check(near.tooMuch && !near.stop, "slightly above the limit asked for: a warning, the forecast may be off");
        const auto far = memplan::judge(steps, static_cast<long long>(5 * kGB), true, static_cast<long long>(16 * kGB));
        check(far.tooMuch && far.stop, "twice the limit asked for: the run ends now and not after hours");
        // A part that is only estimated warns and says what it is, but no run is refused for it.
        const std::vector<memplan::Step> guess{{"correction", 12 * kGB, 8 * kGB}, {"last steps", 5 * kGB}};
        const auto may = memplan::judge(guess, static_cast<long long>(5 * kGB), true, static_cast<long long>(16 * kGB)), none = memplan::judge(guess, static_cast<long long>(5 * kGB), false, static_cast<long long>(5 * kGB));
        check(may.tooMuch && !may.stop && has(may.line, "12.0 GB") && has(may.line, "Of the correction, 8.0 GB are only an estimate"), "an estimate far above the limit: a warning that says so, no end: " + may.line);
        check(none.tooMuch && !none.stop, "... nor where nobody gave a limit and the computer has no more");
        check(memplan::judge(guess, static_cast<long long>(3.9 * kGB), true, 0).stop, "what is counted ends it as before");
        check(!has(memplan::judge(guess, static_cast<long long>(13 * kGB), true, 0).line, "estimate"), "enough even for the estimate: not a word about it");
        const auto unknown = memplan::judge(steps, 0, false, 0);
        check(!unknown.tooMuch && !unknown.stop, "a system that says nothing is not warned about");
    }
    {   // the sample of 5 GB whose judgement, in 1.9.3a0, was ended by the system with 26 GB and 16 GB of swap in use
        memplan::Sample s;
        s.reads = 33284474; s.bases = 4990664524.0; s.counted = 591306568; s.twice = 250968039; s.thrice = 35544329; s.threads = 24;
        s.store = 0.5 * s.bases + 8 * s.reads; s.early = 4759 * 1048576.0;
        s.words = 1.1 * s.twice; s.letters = 1.25 * s.twice;
        const auto steps = memplan::forecast(s);
        for (const auto& x : steps) std::printf("5 GB sample, %s: %.1f GB\n", x.name, x.bytes / kGB);
        check(memplan::largest(steps).bytes < 26 * kGB && steps.back().bytes < 20 * kGB, "the sample of 5 GB fits into 26 GB, and its last steps into 20 without the reads");
        check(std::string(memplan::largest(steps).name) == "correction", "its largest step is the correction");
        for (const double limit : {18.0, 17.0, 16.0}) {
            const auto v = memplan::judge(steps, static_cast<long long>(limit * kGB), true, static_cast<long long>(26 * kGB));
            check(v.tooMuch && !v.stop && has(v.line, "correction 18.6 GB") && !has(v.line, "only an estimate"), "with less than its correction needs it is warned of, with the figure: " + v.line);
        }
        check(!memplan::judge(steps, static_cast<long long>(26 * kGB), true, static_cast<long long>(26 * kGB)).tooMuch, "with 26 GB there is no warning");
        const memplan::Late l = memplan::late(304708714, s.reads, s.bases, s.thrice, 24);       // as its log had them
        check(l.asked > 153676494 && l.asked < 1.2 * 153676494 && l.single > 52e6 && l.single < 70e6, "its letters that are asked, and those in doubt");
        // In use before these steps 4.02 GB. The reads, 4.07 GB, stay in memory with 26 GB, go into a file with less, and with no disk are unpacked each time.
        memplan::Room r;
        r.packed = 0.9 * s.bases; r.bases = s.bases; r.steps = memplan::lastSteps(l, 0); r.calls = memplan::calls(l); r.disk = 20 * kGB;
        const auto with = [&](double limit, double disk) { memplan::Room x = r; x.free = 0.95 * (limit * kGB - 4.02 * kGB); x.disk = disk * kGB; return memplan::place(x); };
        for (const double limit : {26.0, 24.0, 21.0, 16.0})
            for (const double disk : {20.0, 1.0}) {
                const memplan::Place p = with(limit, disk);
                std::printf("  --max-memory %.0f, disk %.0f GB: %s%s; turns %.0f/%.0f/%.0f, minutes %.0f/%.0f/%.0f\n", limit, disk, memplan::name(p.keep), p.fits ? "" : " (does not fit)", p.turns[0], p.turns[1], p.turns[2],
                            p.seconds[0] / 60, p.seconds[1] / 60, p.seconds[2] / 60);
            }
        check(with(26, 20).keep == memplan::Keep::Memory && with(26, 20).turns[0] == 1 && with(26, 20).fits, "with 26 GB the reads are kept in memory, and a judgement needs one turn");
        check(with(21, 20).keep == memplan::Keep::File && with(21, 20).fits, "with 21 GB they go into a file");
        check(with(21, 1).keep == memplan::Keep::Again && with(21, 1).fits, "... or are unpacked again where the disk is full");
        check(!with(12, 20).fits, "with 12 GB it does not fit, and that is said");
        for (double limit = 5; limit < 40; limit += 0.5) check(with(limit, 20).fits <= with(limit + 0.5, 20).fits, "more memory: what fitted fits");
    }
    {   // the rule for the reads
        using memplan::Keep;
        memplan::Room r;                                       // an isolate, 0.45 GB of reads
        r.packed = 0.45 * kGB; r.bases = 5e8; r.steps = 1 * kGB; r.calls = 5e6; r.free = 20 * kGB; r.disk = 50 * kGB;
        check(memplan::place(r).keep == Keep::Memory && memplan::place(r).fits, "an isolate keeps its reads in memory");
        r.free = 1.2 * kGB;
        check(memplan::place(r).keep == Keep::File, "where they do not fit they go into a file");
        r.disk = 0.4 * kGB;
        check(memplan::place(r).keep == Keep::Again, "and where the disk has no room the gz files are read again");
        r.free = 0.5 * kGB; r.disk = 50 * kGB;
        check(!memplan::place(r).fits && memplan::place(r).needs > 1 * kGB && memplan::place(r).keep != Keep::Memory, "nothing fits: the smallest way, and what it needs");
        r.free = 20 * kGB; r.now = Keep::File;
        check(memplan::place(r).keep == Keep::File, "a file that is there is used on");
        // calls that would need many turns beside the reads: what costs less time
        memplan::Room t;
        t.packed = 4 * kGB; t.bases = 5e9; t.steps = 10 * kGB; t.calls = 2 * kGB; t.free = 14.6 * kGB; t.disk = 50 * kGB; t.now = Keep::Memory;
        const memplan::Place p = memplan::place(t);
        check(p.turns[0] == 4 && p.turns[1] == 1 && p.keep == Keep::File && p.fits, "three passes more for every judgement cost more than a file");
        t.disk = 0;
        check(memplan::place(t).keep == Keep::Again && memplan::place(t).turns[2] == 1, "... and more than unpacking the reads each time");
        t.free = 17 * kGB;
        check(memplan::place(t).keep == Keep::Memory, "room for both: nothing is moved");
    }
    {   // a run that the system would end is not begun; swap is a reserve and no room
        const std::vector<memplan::Step> steps{{"last steps", 20 * kGB}};
        const auto gb = [](double x) { return static_cast<long long>(x * kGB); };
        const auto hopeless = memplan::judge(steps, gb(24), false, gb(8), gb(2));
        check(hopeless.stop && has(hopeless.line, "20.0 GB") && has(hopeless.line, "--max-memory 20"), "far more than there is: said before the work, with what it needs: " + hopeless.line);
        const auto swap = memplan::judge(steps, gb(24), false, gb(14), gb(16));
        check(!swap.stop && swap.tooMuch && has(swap.line, "not planned with"), "swap may carry a forecast that is off, but it is a warning: " + swap.line);
        check(!memplan::judge(steps, gb(20), true, gb(8), 0).stop, "who gives a limit that is enough has the run");
    }
    {   // the room of one turn: below the first peak, within what is free now, the least only where it is there
        const auto gb = [](double x) { return static_cast<long long>(x * kGB); };
        const size_t least = size_t{1} << 29;
        const auto is = [](size_t room, double x) { return std::abs(static_cast<double>(room) - x * kGB) < 1e3; };
        check(is(util::roomWithin(gb(10), gb(4), 0, least, 0), 5.4) && is(util::roomWithin(gb(10), gb(4), gb(20), least, 0), 5.4), "free enough or not known: nine tenths of what is left below the peak");
        check(is(util::roomWithin(gb(10), gb(4), gb(2), least, 0), 1.8) && is(util::roomWithin(gb(10), gb(4), gb(2), least, 0.3 * kGB), 1.5), "less is free: nine tenths of that, without what else is needed");
        check(util::roomWithin(gb(4), gb(5), gb(20), least, 0) == least && util::roomWithin(gb(4), gb(5), 0, least, 0) == least, "above the peak: the least");
        check(is(util::roomWithin(gb(10), gb(4), gb(0.4), least, 0), 0.36) && is(util::roomWithin(gb(10), gb(4), gb(0.4), least, 0.1 * kGB), 0.26), "not even the least is free: what there is, for --max-memory is a promise");
        // For one genome, as ever: never under the least. And nobody asks a memory box there.
        check(util::roomBelow(gb(10), gb(4), gb(0.4), least, 0) == least && util::roomBelow(gb(10), gb(4), gb(2), least, 0) == util::roomWithin(gb(10), gb(4), gb(2), least, 0), "without keepToRoom(): the least all the same");
        check(util::roomWithin(gb(10), gb(4), 1, least, 0) == least / 16 && util::roomWithin(gb(10), gb(4), gb(1), least, 2 * kGB) == least / 16, "nothing is free: a sixteenth, or the work would never end");
    }
    {   // a memory box or container: its limit, and those of the boxes it stands in
        const char* t = std::getenv("TMPDIR");
        std::string dir = std::string(t && *t ? t : "/tmp") + "/memory_plan_XXXXXX";
        check(mkdtemp(&dir[0]) != nullptr, "temporary directory");
        std::vector<std::string> made;
        const auto put = [&](const std::string& name, const std::string& text) { made.push_back(dir + "/" + name); std::FILE* f = std::fopen(made.back().c_str(), "w"); if (f) { std::fputs(text.c_str(), f); std::fclose(f); } };
        for (const char* d : {"/a", "/a/b", "/memory", "/memory/c"}) ::mkdir((dir + d).c_str(), 0700);
        put("groups", "0::/a/b\n");
        check(util::leftInBox(dir, dir + "/groups") == 0 && util::leftInBox(dir, dir + "/nothing") == 0, "no limit");
        put("a/b/memory.max", "max\n"); put("a/b/memory.current", "1000\n");
        put("a/memory.max", "5000000\n"); put("a/memory.current", "4000000\n"); put("a/memory.stat", "anon 1\ninactive_file 300000\nactive_file 200000\nfile 9\n");
        check(util::leftInBox(dir, dir + "/groups") == 1500000, "the box around it has one; pages of files count as free");
        put("a/b/memory.max", "900000\n");
        check(util::leftInBox(dir, dir + "/groups") == 899000, "the smaller of the two");
        put("memory.max", "100\n"); put("memory.current", "200\n");
        check(util::leftInBox(dir, dir + "/groups") == 1, "a box that is full");
        put("groups", "3:cpu:/x\n2:cpuset,memory:/c\n");
        put("memory/c/memory.limit_in_bytes", "7000\n"); put("memory/c/memory.usage_in_bytes", "5000\n"); put("memory/c/memory.stat", "total_inactive_file 500\n");
        check(util::leftInBox(dir, dir + "/groups") == 2500, "the older kind of box");
        put("memory/c/memory.limit_in_bytes", "9223372036854771712\n");
        check(util::leftInBox(dir, dir + "/groups") == 0, "... without a limit");
        check(util::freeDiskBytes(dir) > 0 && util::freeDiskBytes(dir + "/nothing/there") == 0, "the disk");
        for (const std::string& m : made) std::remove(m.c_str());
        for (const char* d : {"/a/b", "/a", "/memory/c", "/memory", ""}) ::rmdir((dir + d).c_str());
    }
    {   // never a silent crawl: hardly anything is free, and still no more than a few turns, which are said with their time
        const auto turnsOf = [](double room, const std::vector<double>& pieces) {
            size_t turns = 1;
            double held = 0;
            for (const double b : pieces) { if (held > 0 && held + b > room) { ++turns; held = 0; } held += b; }
            return turns;
        };
        for (const size_t n : {size_t{1}, size_t{7}, size_t{100}, size_t{5000}})
            for (const double free : {0.0, 32.0 * 1048576, 0.2 * kGB, 5 * kGB}) {
                std::vector<double> pieces;
                double all = 0, largest = 0;
                for (size_t i = 0; i < n; ++i) { pieces.push_back(2.2 * kGB / static_cast<double>(n) * (i % 3 ? 0.4 : 2.2)); all += pieces.back(); largest = std::max(largest, pieces.back()); }
                const double room = memplan::roomInTurns(free, all, largest);
                check(room >= free && turnsOf(room, pieces) <= static_cast<size_t>(memplan::kMostTurns), std::to_string(n) + " pieces: " + std::to_string(turnsOf(room, pieces)) + " turns");
                check(free < all || room == free, "where all fits nothing changes");
            }
        check(memplan::roomInTurns(32 * 1048576.0, 2.2 * kGB, 1e6) < 0.4 * kGB, "a sixth of the calls and not more is taken above what is free");
        check(memplan::leastCalls(1e6) == 1e6 && memplan::leastCalls(2 * kGB) == memplan::kLeastCalls && memplan::leastCalls(6 * kGB) == 1 * kGB, "what a judgement takes at least");
        memplan::Room r;
        r.bases = 5e9; r.packed = 4.4e9; r.steps = 10e9; r.calls = 2.2e9; r.free = 9e9; r.disk = 0;
        check(memplan::place(r).turns[2] == memplan::kMostTurns && !memplan::place(r).fits, "the plan knows it too");
        check(memplan::manyTurns("this judgement", 3, 5, 30, 2e9, 7e8, 6e8).empty(), "a few turns: nothing is said");
        const std::string slow = memplan::manyTurns("this judgement", 6, 11, 50, 2.2e9, 3.8e8, 1e8);
        check(has(slow, "WARNING") && has(slow, "11 times") && has(slow, "10 minutes") && has(slow, "50 seconds") && has(slow, "--max-memory"), "many: with the time that they take: " + slow);
    }
    std::printf("%s: %d checks, %d failures\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
