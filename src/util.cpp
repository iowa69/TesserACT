#include "util.h"

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <fcntl.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <unistd.h>
#include <sys/stat.h>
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

size_t roomBelow(long long peak, long long now, long long free, size_t least, double besides) {
    const long long most = free > 0 ? std::min(peak - now, free) : peak - now;
    const double left = 0.9 * static_cast<double>(most) - besides;
    return left > static_cast<double>(least) ? static_cast<size_t>(left) : least;
}

size_t roomBelowPeak(size_t least, double besides) {
    static const long long peak = peakMemoryBytes();
    return roomBelow(peak, currentMemoryBytes(), freeMemoryBytes(), least, besides);
}

void giveBackMemory() {
#ifdef __GLIBC__
    ::malloc_trim(0);
#endif
}

long long availableMemoryBytes() {
    std::FILE* f = std::fopen("/proc/meminfo", "r");
    if (!f) return 0;
    char line[256];
    long long kb = 0;
    while (kb == 0 && std::fgets(line, sizeof(line), f)) if (std::sscanf(line, "MemAvailable: %lld", &kb) != 1) kb = 0;
    std::fclose(f);
    return kb * 1024;
}

static long long allowedMemory = 0;
void allowMemory(long long bytes) { allowedMemory = bytes; }

long long freeMemoryBytes() {
    const long long system = availableMemoryBytes();
    if (allowedMemory <= 0) return system;
    const long long left = std::max(1LL, allowedMemory - currentMemoryBytes());
    return system > 0 ? std::min(system, left) : left;
}

long long peakMemoryBytes() {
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
