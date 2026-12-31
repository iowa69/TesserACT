// A file beside the results that only this program uses. It has no name as soon as it is made: the system takes it away with the program, however that ends. Where the
// disk cannot do that, removeLeftOver() of held_pairs.h finds it at the next start. Counted in words of 64 bits.
#pragma once

#include <algorithm>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>

#include <fcntl.h>
#include <sys/types.h>
#include <unistd.h>

namespace ts {

class NamelessFile {
    static_assert(sizeof(off_t) == 8, "a place in a file of many gigabytes");
public:
    static constexpr const char* kName = ".packed_reads_";      // and six letters
    NamelessFile() = default;
    ~NamelessFile() { close(); }
    NamelessFile(const NamelessFile&) = delete;
    NamelessFile& operator=(const NamelessFile&) = delete;

    bool isOpen() const { return file_ >= 0; }
    bool open(const std::string& folder) {
        std::string name = (folder.empty() ? std::string(".") : folder) + "/" + kName + "XXXXXX";
        file_ = ::mkstemp(&name[0]);
        if (file_ < 0) return false;
        ::fcntl(file_, F_SETFD, FD_CLOEXEC);
        if (::unlink(name.c_str()) != 0) name_ = name;
        return true;
    }
    void close() {
        if (file_ >= 0) ::close(file_);
        file_ = -1;
        forgetName();
        name_.clear();
    }
    // For who ends the program with std::_Exit(): nothing is left behind.
    void forgetName() const { if (!name_.empty()) ::unlink(name_.c_str()); }

    // From any thread.
    bool write(const uint64_t* words, size_t n, uint64_t at) const {
        const char* from = reinterpret_cast<const char*>(words);
        for (size_t left = n * sizeof(uint64_t), done = 0; left > 0;) {
            const ssize_t k = ::pwrite(file_, from + done, std::min(left, size_t{1} << 30), static_cast<off_t>(at * sizeof(uint64_t) + done));
            if (k < 0 && errno == EINTR) continue;
            if (k <= 0) return false;
            left -= static_cast<size_t>(k);
            done += static_cast<size_t>(k);
        }
        return true;
    }
    // Null, or why they could not be read.
    const char* read(uint64_t* words, size_t n, uint64_t at) const {
        char* to = reinterpret_cast<char*>(words);
        for (size_t left = n * sizeof(uint64_t), done = 0; left > 0;) {
            const ssize_t k = ::pread(file_, to + done, std::min(left, size_t{1} << 30), static_cast<off_t>(at * sizeof(uint64_t) + done));
            if (k < 0 && errno == EINTR) continue;
            if (k <= 0) return k < 0 ? std::strerror(errno) : "the file is shorter than it was";
            left -= static_cast<size_t>(k);
            done += static_cast<size_t>(k);
        }
        return nullptr;
    }
    static uint64_t sumOf(const uint64_t* words, size_t n) {
        uint64_t h = n;
        for (size_t i = 0; i < n; ++i) { h = (h ^ words[i]) * 0x9E3779B97F4A7C15ULL; h ^= h >> 29; }
        return h;
    }

private:
    int file_ = -1;
    std::string name_;                            // empty where it has none any more
};

}  // namespace ts
