// How much memory a run will need at its largest, told as soon as the words of its reads are counted and not when it runs out of it.
// The figures of every step follow from what it keeps for a read, a word and a letter of the result (measured: tests/test_memory_plan.cpp
// holds them against recorded runs). Nothing of the assembly depends on this file but where the reads of the last steps are kept.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace memplan {

struct Sample {
    double reads = 0, bases = 0;
    double store = 0;            // bytes of the reads as they lie in memory during the whole run
    double early = 0;            // bytes of what is kept of them until the last rung of the ladder only
    double counted = 0;          // distinct words of the reads as they come
    double twice = 0;            // of these, in two reads or more
    double words = 0;            // distinct words of a rung, which are all in its table
    double letters = 0;          // of the result: more than there are words where close genomes share words
    double single = 0;           // of these, those that one molecule alone shows, where such letters are listed (--uncertain-letters)
    double threads = 1;
};
struct Step { const char* name; double bytes; };

// The steps that can hold the peak, in their order; bytes of the whole program.
std::vector<Step> forecast(const Sample& s);
Step largest(const std::vector<Step>& steps);

// The most that a step on the finished records needs on top of the reads, the graph and the records.
double lastSteps(double letters, double reads, double bases, double single = 0);
// What is left for keeping the reads as text of those steps: with it the program stays below its own peak so far or half of the machine, and
// within what is free now (0 = unknown), from which the steps are taken with what they have been measured above their formula (kAbove).
constexpr double kAbove = 1.3;       // a simulated metagenome: 0.7 GB more than foretold for 2.8
size_t roomForReads(double letters, double reads, double bases, long long now, long long peak, long long total, long long free = 0, double single = 0);

struct Verdict {
    std::string line;            // for the log
    bool tooMuch = false;        // more than is allowed or there
    bool stop = false;           // more than the limit that the user has set, whatever the forecast is off by
};
// limit: of --max-memory (asked: the user has given it); available: what other programs leave, this one's own memory included; 0 = unknown.
Verdict judge(const std::vector<Step>& steps, long long limit, bool asked, long long available);

}  // namespace memplan
}  // namespace ts
