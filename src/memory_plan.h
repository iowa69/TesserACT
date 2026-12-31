// How much memory a run will need at its largest, told as soon as the words of its reads are counted and not when it runs out of it.
// The figures of every step follow from what it keeps for a read, a word and a letter of the result (measured: tests/test_memory_plan.cpp
// holds them against recorded runs). Nothing of the assembly depends on this file but where the reads of the last steps are kept, which no letter
// of the result depends on.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace memplan {

// TESSERACT_LEAN: the ways of keeping things that save memory, for --meta alone. One genome goes the way that was measured on many isolates, with the judge of
// judge_plain.h, the forecast of memplan::plain, its reads in memory or in the gz files, and its lists as they are. The results are the same either way.
bool lean();

struct Sample {
    double reads = 0, bases = 0;
    double store = 0;            // bytes of the reads as they lie in memory during the whole run
    double early = 0;            // bytes of what is kept of them until the last rung of the ladder only
    double counted = 0;          // distinct words of the reads as they come
    double twice = 0;            // of these, in two reads or more
    double words = 0;            // distinct words of a rung, which are all in its table
    double letters = 0;          // of the result: more than there are words where close genomes share words
    double thrice = 0;           // words that three reads show, where letters that one molecule alone shows are listed (--uncertain-letters): their measure
    double threads = 1;
};
struct Step {
    const char* name;
    double bytes;
    double estimated = 0;        // of these: only estimated, from other samples, and in some much too high. This part warns, but no run is refused for it.
};

// The steps that can hold the peak, in their order; bytes of the whole program.
std::vector<Step> forecast(const Sample& s);
Step largest(const std::vector<Step>& steps);

// What the steps on the finished records work on: its letters, those that one molecule alone shows where such letters are listed (0 where not), and
// those that a judgement has to ask for one by one.
struct Late { double letters = 0, reads = 0, bases = 0, single = 0, asked = 0, threads = 1; };
Late late(double letters, double reads, double bases, double seenThrice, double threads);      // seenThrice: words that three reads show, 0 where no letters are listed
double calls(const Late& s);                          // bytes of all calls that a judgement gathers
// What such a step needs on top of the graph, the records and the reads that are kept, without the calls. FirstJudging makes the list of the letters in
// doubt; for Judging, the later ones, it is laid away, and the records stand beside their copy. For Mosaic, a judgement too, there is a second copy.
// ShortPieces and Finish: the choice of the short pieces and the last checks of the contigs, when the reads are not kept any more.
// OwnCopies: the depths and the words of own_copy.cpp, as a forecast; the step itself counts them before it takes them, and asks for that much. So do the two behind it,
// and the self-check of the last one takes what is left: it counts fewer words where that is not enough for all.
enum class Work { FirstJudging, Thin, Circles, Ends, Copies, Judging, Mosaic, OwnCopies, ShortPieces, Finish };
double needs(const Late& s, Work w);
double reading(double threads);                       // what a step takes only for going through the reads
// What such a step still takes when `there` bytes of it are in use as it begins: copies of the records and packed lists that the steps before it have made.
// The indices and tables, which every step makes anew, are never among them.
double stillNeeded(const Late& s, Work w, double there);
bool judges(Work w);                                  // it gathers calls, which come on top
double lastSteps(const Late& s, double calls);        // the most of them, when a judgement holds so many bytes of calls at a time
constexpr double kLeastCalls = 536870912.0;           // a judgement wants that much at least, and goes through the reads in turns where all calls need more
// Every turn reads all reads twice. Where hardly anything is free a step takes more than there is rather than reading them dozens of times: a sixth of what all
// calls need, 0.4 GB for a sample of 5 Gb. More than three turns are said before they begin, with the time that they will take.
constexpr double kMostTurns = 6, kFewTurns = 3;
double leastCalls(double all);                        // the room that a judgement will take at least when all its calls need `all`
double roomInTurns(double room, double all, double largest);      // `room`, or the more that kMostTurns ask for; largest: a piece that is never parted
// The warning, or nothing. passes: how often all reads will be read from here on; seconds: what one time took; room: what a turn may hold.
std::string manyTurns(const char* step, size_t turns, size_t passes, double seconds, double all, double room, double free);

// Where the reads are kept that the last steps go through some forty times: packed in memory, packed in one file beside the results, or nowhere, and
// the gz files are unpacked every time. The letters of the assembly are the same whichever it is.
enum class Keep { Memory = 0, File = 1, Again = 2 };
struct Room {
    double packed = 0, bases = 0;      // of the reads: bytes when packed, and their letters
    double steps = 0;                  // what the steps from here on need beside them without any calls
    double calls = 0;                  // ... and for all calls of a judgement at once
    double free = 0;                   // what the program may still take, with what the reads take now if they are in memory
    double disk = 0;                   // free beside the results that are still to be written
    Keep now = Keep::Again;
};
struct Place {
    Keep keep = Keep::Again;
    bool fits = false;                 // false: not even this way, which needs the least, leaves room for the steps
    double turns[3] = {0, 0, 0};       // of a judgement, by Keep; 0: this way is not possible
    double seconds[3] = {0, 0, 0};     // what the way costs from here on
    double needs = 0;                  // bytes: the steps with the least calls, and the reads if they are in memory
};
Place place(const Room& r);
const char* name(Keep k);

struct Verdict {
    std::string line;            // for the log
    bool tooMuch = false;        // more than is allowed or there
    bool stop = false;           // more than the limit that the user has set, whatever the forecast is off by, and by what is counted alone
};
// limit: of --max-memory (asked: the user has given it); available: what other programs and the box or container leave, this one's own memory included;
// 0 = unknown. swap: free swap. It is never planned with: it is a reserve for a forecast that is off.
Verdict judge(const std::vector<Step>& steps, long long limit, bool asked, long long available, long long swap = 0);

namespace plain {                 // memory_plan_plain.cpp
std::vector<Step> forecast(const Sample& s);
// The most that a step on the finished records needs on top of the reads, the graph and the records. single: of these letters, those that one molecule alone shows.
double lastSteps(double letters, double reads, double bases, double single = 0);
// What is left for keeping the reads as text of those steps: with it the program stays below its own peak so far or half of the machine, and
// within what is free now (0 = unknown), from which the steps are taken with what they have been measured above their formula (kAbove).
constexpr double kAbove = 1.3;       // a simulated metagenome: 0.7 GB more than foretold for 2.8
size_t roomForReads(double letters, double reads, double bases, long long now, long long peak, long long total, long long free = 0, double single = 0);
Verdict judge(const std::vector<Step>& steps, long long limit, bool asked, long long available);
}  // namespace plain

}  // namespace memplan
}  // namespace ts
