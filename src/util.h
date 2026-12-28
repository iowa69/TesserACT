// Small shared helpers.
#pragma once

#include <chrono>
#include <string>
#include <utility>
#include <vector>

namespace ts {
namespace util {

class Timer {
public:
    Timer() : start_(std::chrono::steady_clock::now()) {}
    void reset() { start_ = std::chrono::steady_clock::now(); }
    double elapsed() const {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    }
private:
    std::chrono::steady_clock::time_point start_;
};

std::string commify(long long v);
std::string humanBytes(double bytes);
bool makeDirs(const std::string& path);
// Holds a folder for as long as it lives, and never longer than the process does: refused() when somebody else holds it. Where the file system
// knows no locks nobody is refused.
class DirHold {
public:
    explicit DirHold(const std::string& path);
    ~DirHold();
    DirHold(const DirHold&) = delete;
    DirHold& operator=(const DirHold&) = delete;
    bool refused() const { return refused_; }
private:
    int fd_ = -1;              // the open file is the lock
    bool refused_ = false;
};
bool fileExists(const std::string& path);
std::vector<std::string> split(const std::string& s, char sep);
// The text with U+FFFD for every byte that is not part of valid UTF-8 (a file name can hold any byte, a report cannot).
std::string validUtf8(const std::string& s);
std::string dirname(const std::string& path);

// Peak resident set size in bytes, or 0 when unavailable.
long long peakMemoryBytes();

// Current resident set size in bytes, or 0 when unavailable.
long long currentMemoryBytes();

// Total physical RAM in bytes, or 0 when unavailable.
long long totalMemoryBytes();

// For the start of the program: a piece of 1 MB and more goes back to the system when it is freed. Left alone, the allocator
// learns from the first large pieces to keep all below 32 MB, for every thread its own: gigabytes in a large sample.
void keepLittleFreed();

// Bytes that a step may hold without raising the peak that the run had when this was first asked, or `least` where that is more. `besides`: what
// it will take for other things. The first peak and not the latest, or every step would go a little higher than the one before. Nor more than is
// free now (freeMemoryBytes), again but for `least`: other programs may have grown since the peak.
size_t roomBelowPeak(size_t least, double besides = 0);
size_t roomBelow(long long peak, long long now, long long free, size_t least, double besides);      // the same from given numbers; free 0 = unknown

// Gives what the program has freed, but the allocator still holds, back to the system. For the ends of large steps.
void giveBackMemory();

// What can still be had without pushing other programs out of the RAM, or 0 when the system does not say (Linux only).
long long availableMemoryBytes();

// What this program may still take: that, or what is left of `bytes` of allowMemory() (--max-memory, when the user has set it) where that is less.
// 0 when the system does not say and nothing was set.
void allowMemory(long long bytes);
long long freeMemoryBytes();

// A step that was asked for and could not be done (no memory, a read file that cannot be read). The assembly goes on without it: said once
// a step in the log, and in report.json ("steps_left_out"). Called by the thread that runs the steps.
void leftOut(const std::string& step, const std::string& why);
const std::vector<std::pair<std::string, std::string>>& stepsLeftOut();

}  // namespace util
}  // namespace ts
