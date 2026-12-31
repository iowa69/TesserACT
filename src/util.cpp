#include "util.h"

#include <cstdarg>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <limits>
#include <fcntl.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#ifdef __APPLE__
#include <mach/mach.h>
#endif

namespace ts {
namespace util {

std::string commify(long long v) {
    bool neg = v < 0;
    unsigned long long x = neg ? static_cast<unsigned long long>(-(v + 1)) + 1
                               : static_cast<unsigned long long>(v);
    std::string digits = std::to_string(x);
    std::string out;
    int count = 0;
    for (int i = static_cast<int>(digits.size()) - 1; i >= 0; --i) {
        out += digits[static_cast<size_t>(i)];
        if (++count % 3 == 0 && i > 0) out += ',';
    }
    if (neg) out += '-';
    std::reverse(out.begin(), out.end());
    return out;
}

std::string humanBytes(double bytes) {
    static const char* units[] = {"B", "KB", "MB", "GB", "TB"};
    int u = 0;
    while (bytes >= 1024.0 && u < 4) { bytes /= 1024.0; ++u; }
    char buf[64];
    std::snprintf(buf, sizeof(buf), u == 0 ? "%.0f %s" : "%.2f %s", bytes, units[u]);
    return buf;
}

bool fileExists(const std::string& path) {
    struct stat st;
    return ::stat(path.c_str(), &st) == 0;
}

bool makeDirs(const std::string& path) {
    if (path.empty() || path == ".") return true;
    if (fileExists(path)) return true;
    std::string acc;
    for (size_t i = 0; i < path.size(); ++i) {
        acc += path[i];
        if (path[i] == '/' || i + 1 == path.size()) {
            if (acc == "/" || acc.empty()) continue;
            if (!fileExists(acc) && ::mkdir(acc.c_str(), 0755) != 0 && errno != EEXIST) return false;   // another run may make it just now
        }
    }
    return fileExists(path);
}

DirHold::DirHold(const std::string& path) : fd_(::open(path.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC)) {
    refused_ = fd_ >= 0 && ::flock(fd_, LOCK_EX | LOCK_NB) != 0 && errno == EWOULDBLOCK;
}
DirHold::~DirHold() { if (fd_ >= 0) ::close(fd_); }

std::string validUtf8(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    const auto byte = [&](size_t i) { return i < s.size() ? static_cast<unsigned char>(s[i]) : 0u; };
    for (size_t i = 0; i < s.size();) {
        const unsigned a = byte(i), b = byte(i + 1);
        size_t n = a < 0x80 ? 1 : a >= 0xC2 && a <= 0xDF ? 2 : (a & 0xF0) == 0xE0 ? 3 : a >= 0xF0 && a <= 0xF4 ? 4 : 0;
        for (size_t j = 1; j < n; ++j) if ((byte(i + j) & 0xC0) != 0x80) n = 0;
        // Too long a form, one half of a UTF-16 pair, beyond the last character.
        if ((a == 0xE0 && b < 0xA0) || (a == 0xED && b >= 0xA0) || (a == 0xF0 && b < 0x90) || (a == 0xF4 && b >= 0x90)) n = 0;
        if (n) out.append(s, i, n);
        else out += "\xEF\xBF\xBD";
        i += n ? n : 1;
    }
    return out;
}

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t start = 0;
    while (true) {
        size_t pos = s.find(sep, start);
        if (pos == std::string::npos) { out.push_back(s.substr(start)); break; }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

std::string dirname(const std::string& path) {
    size_t pos = path.find_last_of('/');
    return pos == std::string::npos ? "." : path.substr(0, pos);
}

namespace { std::vector<std::pair<std::string, std::string>> left; }

void leftOut(const std::string& step, const std::string& why) {
    for (const auto& l : left) if (l.first == step) return;
    left.emplace_back(step, why);
    std::fprintf(stderr, "      warning: step left out: %s: %s\n", step.c_str(), why.c_str());
}

const std::vector<std::pair<std::string, std::string>>& stepsLeftOut() { return left; }
void setStepsLeftOut(std::vector<std::pair<std::string, std::string>> steps) { left = std::move(steps); }

static std::vector<std::string> linesSaid;
void sayAndKeep(const char* format, ...) {
    va_list args, again;
    va_start(args, format);
    va_copy(again, args);
    const int n = std::vsnprintf(nullptr, 0, format, args);
    va_end(args);
    std::string line(n > 0 ? static_cast<size_t>(n) + 1 : 1, '\0');
    if (n > 0) std::vsnprintf(&line[0], line.size(), format, again);
    va_end(again);
    line.pop_back();
    std::fputs(line.c_str(), stderr);
    linesSaid.push_back(std::move(line));
}
const std::vector<std::string>& linesKept() { return linesSaid; }
void setLinesKept(std::vector<std::string> lines) { linesSaid = std::move(lines); }

namespace { std::string savedIn; }
void saved(const std::string& path) { savedIn = path; }
const std::string& saved() { return savedIn; }

long long currentMemoryBytes() {
#ifdef __APPLE__
    mach_task_basic_info info;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, reinterpret_cast<task_info_t>(&info), &count) != KERN_SUCCESS) return 0;
    return static_cast<long long>(info.resident_size);
#else
    // statm reports pages; field 2 is resident set size.
    std::FILE* f = std::fopen("/proc/self/statm", "r");
    if (!f) return 0;
    long long total = 0, rss = 0;
    const int n = std::fscanf(f, "%lld %lld", &total, &rss);
    std::fclose(f);
    if (n != 2) return 0;
    return rss * static_cast<long long>(::sysconf(_SC_PAGESIZE));
#endif
}

long long totalMemoryBytes() {
    const long long pages = ::sysconf(_SC_PHYS_PAGES);
    const long long pageSize = ::sysconf(_SC_PAGESIZE);
    if (pages <= 0 || pageSize <= 0) return 0;
    return pages * pageSize;
}

void keepLittleFreed() {
#ifdef __GLIBC__
    ::mallopt(M_MMAP_THRESHOLD, 1 << 20);
    ::mallopt(M_TRIM_THRESHOLD, 8 << 20);
#endif
}

static bool strictRoom = false;
void keepToRoom(bool strictly) { strictRoom = strictly; }

size_t roomBelow(long long peak, long long now, long long free, size_t least, double besides) {
    const long long most = free > 0 ? std::min(peak - now, free) : peak - now;
    const double left = 0.9 * static_cast<double>(most) - besides;
    return left > static_cast<double>(least) ? static_cast<size_t>(left) : least;
}

size_t roomWithin(long long peak, long long now, long long free, size_t least, double besides) {
    const long long most = free > 0 ? std::min(peak - now, free) : peak - now;
    const double least_ = static_cast<double>(least), left = 0.9 * static_cast<double>(most) - besides;
    if (left > least_) return static_cast<size_t>(left);
    if (free <= 0) return least;
    return static_cast<size_t>(std::max(least_ / 16, std::min(least_, 0.9 * static_cast<double>(free) - besides)));
}

static std::atomic<long long> firstPeak{0}, pastPeak{0};
MemoryPast memoryPast() { return {peakMemoryBytes(), firstPeak}; }
void setMemoryPast(const MemoryPast& past) { pastPeak = past.peak; firstPeak = past.first; }

size_t roomBelowPeak(size_t least, double besides) {
    long long none = 0;
    firstPeak.compare_exchange_strong(none, peakMemoryBytes());
    const long long peak = firstPeak;
    return (strictRoom ? roomWithin : roomBelow)(peak, currentMemoryBytes(), freeMemoryBytes(), least, besides);
}

size_t roomFree(size_t least, double besides) {
    const long long free = freeMemoryBytes();
    return free > 0 ? roomWithin(std::numeric_limits<long long>::max(), 0, free, least, besides) : least;
}

void giveBackMemory() {
#ifdef __GLIBC__
    ::malloc_trim(0);
#endif
}

namespace {
// The number behind this name at the beginning of a line; the first number of the file for an empty name. -1: none.
long long numberIn(const std::string& path, const std::string& name) {
    std::FILE* f = std::fopen(path.c_str(), "r");
    if (!f) return -1;
    char line[4096];
    long long value = -1;
    while (value < 0 && std::fgets(line, sizeof(line), f))
        if (std::strncmp(line, name.c_str(), name.size()) == 0 && std::sscanf(line + name.size(), "%lld", &value) != 1) value = -1;
    std::fclose(f);
    return value;
}
}  // namespace

long long leftInBox(const std::string& root, const std::string& groups) {
    std::FILE* f = std::fopen(groups.c_str(), "r");
    if (!f) return 0;
    long long left = 0;
    char line[4096];
    while (std::fgets(line, sizeof(line), f)) {
        std::string row(line);
        while (!row.empty() && (row.back() == '\n' || row.back() == '\r')) row.pop_back();
        const size_t a = row.find(':'), b = a == std::string::npos ? a : row.find(':', a + 1);
        if (b == std::string::npos) continue;
        const std::string kinds = row.substr(a + 1, b - a - 1);
        const bool second = kinds.empty();                                    // cgroup v2: one tree for everything
        if (!second && ("," + kinds + ",").find(",memory,") == std::string::npos) continue;
        const std::string top = second ? root : root + "/memory";
        // The box itself and all that it stands in: each may have a limit. In a container the path is that of the host, and the root is the box.
        for (std::string path = row.substr(b + 1);;) {
            while (!path.empty() && path.back() == '/') path.pop_back();
            const std::string at = top + path + "/";
            const long long limit = numberIn(at + (second ? "memory.max" : "memory.limit_in_bytes"), ""), now = numberIn(at + (second ? "memory.current" : "memory.usage_in_bytes"), "");
            if (limit > 0 && limit < (1LL << 60) && now >= 0) {
                const std::string stat = at + "memory.stat";
                const char* const files[2] = {second ? "inactive_file " : "total_inactive_file ", second ? "active_file " : "total_active_file "};
                const long long here = std::max(1LL, limit - now + std::max(0LL, numberIn(stat, files[0])) + std::max(0LL, numberIn(stat, files[1])));
                left = left == 0 ? here : std::min(left, here);
            }
            if (path.empty()) break;
            path.erase(std::min(path.size(), path.find_last_of('/')));
            if (path.find('/') == std::string::npos) path.clear();
        }
    }
    std::fclose(f);
    return left;
}

long long availableMemoryBytes() {
    const long long kb = std::max(0LL, numberIn("/proc/meminfo", "MemAvailable:"));
    if (kb == 0 || !strictRoom) return kb * 1024;
    const long long box = leftInBox("/sys/fs/cgroup", "/proc/self/cgroup");
    return box > 0 ? std::min(box, kb * 1024) : kb * 1024;
}

long long freeSwapBytes() { return std::max(0LL, numberIn("/proc/meminfo", "SwapFree:")) * 1024; }

long long freeDiskBytes(const std::string& folder) {
    struct statvfs s;
    if (::statvfs(folder.empty() ? "." : folder.c_str(), &s) != 0) return 0;
    return static_cast<long long>(s.f_bavail) * static_cast<long long>(s.f_frsize);
}

static long long allowedMemory = 0;
void allowMemory(long long bytes) { allowedMemory = bytes; }

long long freeMemoryBytes() {
    const long long system = availableMemoryBytes();
    if (allowedMemory <= 0) return system;
    const long long left = std::max(1LL, allowedMemory - currentMemoryBytes());
    return system > 0 ? std::min(system, left) : left;
}

long long peakMemoryBytes() { return std::max(processPeakBytes(), pastPeak.load()); }

long long processPeakBytes() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0) return 0;
#ifdef __APPLE__
    return static_cast<long long>(ru.ru_maxrss);          // bytes on macOS
#else
    return static_cast<long long>(ru.ru_maxrss) * 1024;   // kilobytes on Linux
#endif
}

}  // namespace util
}  // namespace ts
