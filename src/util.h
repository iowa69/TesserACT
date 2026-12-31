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

// Peak resident set size in bytes, or 0 when unavailable. Of a run that goes on from a save point: of all its parts, because the steps ask how much
// they may use without raising it.
long long peakMemoryBytes();
long long processPeakBytes();                  // of this process alone
struct MemoryPast { long long peak = 0, first = 0; };      // the peak so far; the one that roomBelowPeak() goes by, 0 before it was asked
MemoryPast memoryPast();
void setMemoryPast(const MemoryPast& past);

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
// For --meta (memplan::lean(), asked once at the start of a run): --max-memory is a promise, and so is the limit of a memory box or container that the
// program is in. roomBelowPeak() is roomWithin() then: where not even `least` is free it is what there is, and a sixteenth of it at the very least; a
// step that goes through the reads in turns takes more of them then. And availableMemoryBytes() asks the box.
void keepToRoom(bool strictly);
size_t roomWithin(long long peak, long long now, long long free, size_t least, double besides);
size_t roomFree(size_t least, double besides);          // roomWithin(), whatever the peak was; `least` where nobody knows what is free

// Gives what the program has freed, but the allocator still holds, back to the system. For the ends of large steps.
void giveBackMemory();

// What can still be had without pushing other programs out of the RAM, or 0 when the system does not say (Linux only).
// After keepToRoom(true) no more than what a memory box or a container with a limit leaves (Linux); pages of files count as free, the system takes them back.
long long availableMemoryBytes();
long long leftInBox(const std::string& root, const std::string& groups);       // that alone, from given files (/sys/fs/cgroup, /proc/self/cgroup); 0: no limit
long long freeSwapBytes();                              // 0 where the system does not say
long long freeDiskBytes(const std::string& folder);     // for this user; 0 where the system does not say

// What this program may still take: that, or what is left of `bytes` of allowMemory() (--max-memory, when the user has set it) where that is less.
// 0 when the system does not say and nothing was set.
void allowMemory(long long bytes);
long long freeMemoryBytes();

// A step that was asked for and could not be done (no memory, a read file that cannot be read). The assembly goes on without it: said once
// a step in the log, and in report.json ("steps_left_out"). Called by the thread that runs the steps.
void leftOut(const std::string& step, const std::string& why);
const std::vector<std::pair<std::string, std::string>>& stepsLeftOut();
// A line of the log that the runner looks for (tesseract). A run that goes on from a save point says it again, for the step that said it is not done there.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 1, 2)))
#endif
void sayAndKeep(const char* format, ...);
const std::vector<std::string>& linesKept();
void setLinesKept(std::vector<std::string> lines);
void setStepsLeftOut(std::vector<std::pair<std::string, std::string>> steps);        // of the run that is continued
// The file with the contigs as they are without the steps that still run. A run that ends in one of them, because there is no memory, names it. Empty: none yet.
void saved(const std::string& path);
const std::string& saved();

}  // namespace util
}  // namespace ts
