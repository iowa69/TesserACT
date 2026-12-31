// See save_point.h.
#include "save_point.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <mutex>
#include <set>

#include <fcntl.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <unistd.h>

#include "p2_provenance.h"
#include "rule_count.h"
#include "util.h"
#include "version.h"

namespace ts { namespace save {

namespace {
constexpr char kMark[8] = {'T', 'S', 'S', 'A', 'V', 'E', '\n', '\x1a'};
constexpr uint64_t kOrder = 0x0102030405060708ull;          // read in another order of bytes it is another number
constexpr size_t kFrame = size_t{1} << 22;                   // bytes that are summed, written and read at a time
constexpr size_t kName = 24;                                 // letters of a section's name
constexpr size_t kPreamble = sizeof(kMark) + 4 * 8;          // the mark; order, format, length of the file, sections
constexpr size_t kSectionHead = kName + 3 * 8;               // its name, length, shape, checksum

struct Place { const char* name; const char* words; };
constexpr Place kPlaces[] = {
    {"corrected", "after the read correction, before the first graph"},
    {"graph", "after the last graph, before the repeats are solved"},
    {"polished", "after the polishing, before the last steps"},
};
static_assert(sizeof(kPlaces) / sizeof(kPlaces[0]) == static_cast<size_t>(Point::kPoints), "every point has a name");

uint64_t turned(uint64_t x, int by) { return x << by | x >> (64 - by); }

std::string why(const std::string& what, const std::string& path) { return what + " " + path + ": " + std::strerror(errno); }

// To the disk itself, and not only to its own memory where the system tells the two apart.
bool toDisk(int fd) {
#ifdef F_FULLFSYNC
    if (::fcntl(fd, F_FULLFSYNC) == 0) return true;
#endif
    return ::fsync(fd) == 0;
}

uint64_t textSum(const std::string& s) { return checksum(s.data(), s.size(), 0); }

// The head of a section as it stands in the file, but for its last number: the checksum, of the content and then of these bytes.
std::array<unsigned char, kSectionHead> sectionHead(const std::string& name, uint64_t length, uint64_t shape) {
    std::array<unsigned char, kSectionHead> h{};
    std::memcpy(h.data(), name.data(), name.size());
    std::memcpy(h.data() + kName, &length, 8);
    std::memcpy(h.data() + kName + 8, &shape, 8);
    return h;
}
}  // namespace

const char* literal(const std::string& text) {
    static std::mutex m;
    static std::set<std::string> kept;                       // its members never move
    std::lock_guard<std::mutex> lock(m);
    return kept.insert(text).first->c_str();
}

const char* pointName(Point p) { return p < Point::kPoints ? kPlaces[static_cast<size_t>(p)].name : "?"; }
const char* pointPlace(Point p) { return p < Point::kPoints ? kPlaces[static_cast<size_t>(p)].words : "?"; }
bool parsePoint(const std::string& name, Point& out) {
    for (size_t i = 0; i < static_cast<size_t>(Point::kPoints); ++i) if (name == kPlaces[i].name) { out = static_cast<Point>(i); return true; }
    return false;
}
std::string pointNames() {
    std::string all;
    for (const Place& p : kPlaces) all += (all.empty() ? "" : ", ") + std::string(p.name);
    return all;
}
bool parsePoints(const std::string& list, std::vector<Point>& out, std::string& wrong) {
    out.clear();
    for (const std::string& w : util::split(list, ',')) {
        Point p;
        if (w == "all") for (size_t i = 0; i < static_cast<size_t>(Point::kPoints); ++i) out.push_back(static_cast<Point>(i));
        else if (parsePoint(w, p)) out.push_back(p);
        else { wrong = w; return false; }
    }
    return true;
}
std::string pointPath(const std::string& dir, Point p) { return dir + "/save_point." + pointName(p); }

uint64_t checksum(const void* data, size_t n, uint64_t before) {
    const unsigned char* p = static_cast<const unsigned char*>(data);
    constexpr uint64_t kOdd = 0x9E3779B97F4A7C15ull;
    uint64_t lane[4] = {before ^ 0x243F6A8885A308D3ull, before ^ 0x13198A2E03707344ull, before ^ 0xA4093822299F31D0ull, before ^ 0x082EFA98EC4E6C89ull};
    const auto step = [&](uint64_t& h, const unsigned char* at) { uint64_t w; std::memcpy(&w, at, 8); h = turned((h ^ w) * kOdd, 29); };
    size_t i = 0;
    for (; i + 32 <= n; i += 32) for (size_t j = 0; j < 4; ++j) step(lane[j], p + i + 8 * j);
    unsigned char rest[32] = {};
    if (i < n) { std::memcpy(rest, p + i, n - i); for (size_t j = 0; j < 4; ++j) step(lane[j], rest + 8 * j); }
    uint64_t h = before ^ n;
    for (const uint64_t x : lane) { h = (h ^ x) * kOdd; h ^= h >> 32; }
    return h;
}

bool fingerprint(InputFile& f) {
    struct stat st;
    if (::stat(f.path.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) return false;       // opening a pipe would wait for a writer
    std::FILE* in = std::fopen(f.path.c_str(), "rb");
    if (!in) return false;
    std::setvbuf(in, nullptr, _IONBF, 0);
    std::vector<unsigned char> piece(kFrame);
    f.size = f.content = 0;
    for (size_t n; (n = std::fread(piece.data(), 1, piece.size(), in)) > 0; f.size += n) f.content = checksum(piece.data(), n, f.content);
    const bool fine = !std::ferror(in);
    std::fclose(in);
    return fine;
}

bool same(const Engine& a, const Engine& b) { return a.sources != "unknown" && a.sources == b.sources; }
std::string shown(const Engine& e) { return "TesserACT " + e.version + " (sources " + e.sources + ", commit " + e.commit + ")"; }

std::vector<std::string> misfits(const Head& head, const Head& now) {
    std::vector<std::string> out;
    if (head.metagenome != now.metagenome)
        out.push_back(std::string("it was written by ") + commandFor(head.metagenome) + ", and this is " + commandFor(now.metagenome) + ": go on with the program that began");
    const auto of = [](const InputFile& f) { return f.role + " " + f.path + " (" + std::to_string(f.size) + " bytes)"; };
    if (head.files.size() != now.files.size()) out.push_back("it was written from " + std::to_string(head.files.size()) + " input files, and this run has " + std::to_string(now.files.size()));
    else for (size_t i = 0; i < head.files.size(); ++i) {
        const InputFile &a = head.files[i], &b = now.files[i];
        if (a.role != b.role || a.size != b.size || a.content != b.content) out.push_back("it was written from other reads: " + of(a) + " and now " + of(b));
    }
    const auto names = [](const Head& h) { std::vector<std::string> n; for (const auto& o : h.options) n.push_back(o.first); return n; };
    if (names(head) != names(now)) out.push_back("the engine that wrote it compares other options than this one");
    else for (size_t i = 0; i < head.options.size(); ++i)
        if (head.options[i].second != now.options[i].second) out.push_back(head.options[i].first + " acts before this point; it was " + head.options[i].second + " and is now " + now.options[i].second);
    const auto is = [](const Switch& s) { return s.set ? "=" + s.value : std::string(" not set"); };
    for (const Switch& a : head.asked)
        for (const Switch& b : now.asked)
            if (a.name == b.name && (a.set != b.set || a.value != b.value)) out.push_back(a.name + " was asked before this point; it was" + is(a) + " and is now" + is(b));
    return out;
}

// ---- writing ----
FileWriter::FileWriter(const std::string& path) : path_(path), part_(path + ".part"), frame_(kFrame) {
    f_ = std::fopen(part_.c_str(), "wb");
    if (!f_) throw Failed(why("cannot write", part_));
    std::setvbuf(f_, nullptr, _IONBF, 0);
    const unsigned char empty[kPreamble] = {};              // filled in by finish(): until then the mark is missing
    if (std::fwrite(empty, 1, kPreamble, f_) != kPreamble) { const std::string e = why("cannot write", part_); std::fclose(f_); f_ = nullptr; std::remove(part_.c_str()); throw Failed(e); }
    at_ = kPreamble;
}
FileWriter::~FileWriter() {
    if (!f_) return;
    std::fclose(f_);
    std::remove(part_.c_str());
}
void FileWriter::begin(const std::string& section, const std::string& shape) {
    if (section.empty() || section.size() >= kName) throw Failed("a section needs a short name");
    name_ = section;
    shape_ = textSum(shape);
    head_ = at_;
    sum_ = length_ = 0;
    const unsigned char empty[kSectionHead] = {};
    if (std::fwrite(empty, 1, kSectionHead, f_) != kSectionHead) throw Failed(why("cannot write", part_));
    at_ += kSectionHead;
}
void FileWriter::put(const void* p, size_t n) {
    const unsigned char* from = static_cast<const unsigned char*>(p);
    while (n) {
        const size_t take = std::min(n, kFrame - used_);
        std::memcpy(frame_.data() + used_, from, take);
        used_ += take; from += take; n -= take;
        if (used_ == kFrame) flush();
    }
}
void FileWriter::flush() {
    if (!used_) return;
    sum_ = checksum(frame_.data(), used_, sum_);
    if (std::fwrite(frame_.data(), 1, used_, f_) != used_) throw Failed(why("cannot write", part_));
    at_ += used_;
    length_ += used_;
    used_ = 0;
}
void FileWriter::end() {
    flush();
    std::array<unsigned char, kSectionHead> head = sectionHead(name_, length_, shape_);
    const uint64_t sum = checksum(head.data(), kSectionHead - 8, sum_);
    std::memcpy(head.data() + kSectionHead - 8, &sum, 8);
    if (::fseeko(f_, static_cast<off_t>(head_), SEEK_SET) != 0 || std::fwrite(head.data(), 1, kSectionHead, f_) != kSectionHead || ::fseeko(f_, static_cast<off_t>(at_), SEEK_SET) != 0)
        throw Failed(why("cannot write", part_));
    ++sections_;
}
void FileWriter::finish() {
    unsigned char head[kPreamble];
    std::memcpy(head, kMark, sizeof(kMark));
    const uint64_t numbers[4] = {kOrder, kFormat, at_, sections_};
    std::memcpy(head + sizeof(kMark), numbers, sizeof(numbers));
    // What the mark promises is on the disk before the mark is, and the mark before the name.
    bool fine = std::fflush(f_) == 0 && toDisk(::fileno(f_)) && ::fseeko(f_, 0, SEEK_SET) == 0 && std::fwrite(head, 1, kPreamble, f_) == kPreamble &&
                std::fflush(f_) == 0 && toDisk(::fileno(f_));
    const std::string e = fine ? "" : why("cannot write", part_);
    if (std::fclose(f_) != 0 && fine) fine = false;
    f_ = nullptr;
    if (!fine || std::rename(part_.c_str(), path_.c_str()) != 0) {
        const std::string r = e.empty() ? why("cannot write", path_) : e;
        std::remove(part_.c_str());
        throw Failed(r);
    }
    if (const int d = ::open(util::dirname(path_).c_str(), O_RDONLY); d >= 0) { (void)toDisk(d); ::close(d); }       // the new name, too
}

// ---- reading ----
FileReader::FileReader(const std::string& path) : path_(path), frame_(kFrame) {
    f_ = std::fopen(path.c_str(), "rb");
    if (!f_) throw Failed(why("cannot read", path));
    std::setvbuf(f_, nullptr, _IONBF, 0);
    struct Close { std::FILE*& f; bool keep = false; ~Close() { if (!keep && f) { std::fclose(f); f = nullptr; } } } close{f_};
    unsigned char head[kPreamble];
    uint64_t n[4];
    if (std::fread(head, 1, kPreamble, f_) != kPreamble || std::memcmp(head, kMark, sizeof(kMark)) != 0) throw Failed(path + " is no save point, or was not finished");
    std::memcpy(n, head + sizeof(kMark), sizeof(n));
    if (n[0] != kOrder) throw Failed(path + " was written on another kind of machine");
    if (n[1] != kFormat) throw Failed(path + " has format " + std::to_string(n[1]) + ", and this engine reads format " + std::to_string(kFormat));
    if (::fseeko(f_, 0, SEEK_END) != 0) throw Failed(why("cannot read", path));
    length_ = static_cast<uint64_t>(::ftello(f_));
    if (n[2] != length_) throw Failed(path + " is not whole: it has " + std::to_string(length_) + " bytes of " + std::to_string(n[2]));
    uint64_t at = kPreamble;
    for (uint64_t i = 0; i < n[3]; ++i) {
        unsigned char h[kSectionHead];
        if (at + kSectionHead > length_ || ::fseeko(f_, static_cast<off_t>(at), SEEK_SET) != 0 || std::fread(h, 1, kSectionHead, f_) != kSectionHead) throw Failed(path + " is damaged: section " + std::to_string(i + 1) + " is missing");
        Section s;
        s.name.assign(reinterpret_cast<const char*>(h), strnlen(reinterpret_cast<const char*>(h), kName));
        uint64_t x[3];
        std::memcpy(x, h + kName, sizeof(x));
        s.length = x[0]; s.shape = x[1]; s.sum = x[2];
        s.from = at + kSectionHead;
        if (s.length > length_ - s.from) throw Failed(path + " is damaged: section '" + s.name + "' is longer than the file");
        uint64_t sum = 0;
        for (uint64_t done = 0; done < s.length;) {
            const size_t take = static_cast<size_t>(std::min<uint64_t>(kFrame, s.length - done));
            if (std::fread(frame_.data(), 1, take, f_) != take) throw Failed(why("cannot read", path));
            sum = checksum(frame_.data(), take, sum);
            done += take;
        }
        if (checksum(h, kSectionHead - 8, sum) != s.sum) throw Failed(path + " is damaged: the checksum of section '" + s.name + "' does not fit");
        at = s.from + s.length;
        sections_.push_back(std::move(s));
    }
    if (at != length_) throw Failed(path + " is damaged: something stands behind its last section");
    close.keep = true;
}
FileReader::~FileReader() { if (f_) std::fclose(f_); }
const Section& FileReader::find(const std::string& section, const std::string& shape) const {
    const auto it = std::find_if(sections_.begin(), sections_.end(), [&](const Section& s) { return s.name == section; });
    if (it == sections_.end()) throw Failed(path_ + " has no section '" + section + "': an engine that keeps other things wrote it");
    if (it->shape != textSum(shape)) throw Failed(path_ + ": what section '" + section + "' holds is built otherwise in this engine, so the file cannot be used");
    return *it;
}
void FileReader::fits(const std::string& section, const std::string& shape) const { find(section, shape); }
void FileReader::begin(const std::string& section, const std::string& shape) {
    now_ = &find(section, shape);
    if (::fseeko(f_, static_cast<off_t>(now_->from), SEEK_SET) != 0) throw Failed(why("cannot read", path_));
    left_ = unread_ = now_->length;
    used_ = have_ = 0;
    sum_ = 0;
}
void FileReader::fill() {
    have_ = static_cast<size_t>(std::min<uint64_t>(kFrame, unread_));
    used_ = 0;
    if (!have_ || std::fread(frame_.data(), 1, have_, f_) != have_) throw Failed(path_ + ": section '" + (now_ ? now_->name : "") + "' ends too early");
    unread_ -= have_;
    sum_ = checksum(frame_.data(), have_, sum_);             // the first reading does not vouch for the second
}
void FileReader::get(void* p, size_t n) {
    unsigned char* to = static_cast<unsigned char*>(p);
    if (n > left_) throw Failed(path_ + ": section '" + (now_ ? now_->name : "") + "' ends too early");
    left_ -= n;
    while (n) {
        if (used_ == have_) fill();
        const size_t take = std::min(n, have_ - used_);
        std::memcpy(to, frame_.data() + used_, take);
        used_ += take; to += take; n -= take;
    }
}
void FileReader::end() {
    if (left_ != 0) throw Failed(path_ + ": section '" + (now_ ? now_->name : "") + "' holds more than this engine reads");
    if (!now_ || checksum(sectionHead(now_->name, now_->length, now_->shape).data(), kSectionHead - 8, sum_) != now_->sum)
        throw Failed(path_ + ": section '" + (now_ ? now_->name : "") + "' was read otherwise the second time: the disk or the memory is not sound");
    now_ = nullptr;
}

long long freeOnDisk(const std::string& dir) {
    struct statvfs s;
    if (::statvfs(dir.c_str(), &s) != 0) return -1;
    return static_cast<long long>(s.f_bavail) * static_cast<long long>(s.f_frsize);
}
uint64_t roomToLeave(uint64_t size, uint64_t bases) {
    constexpr uint64_t kLeast = 256ull << 20;
    return kLeast + size / 2 + bases / 100 * 95;            // the results of a large sample are half as large as its save point; a packed letter and its quality take 0.9 bytes at most, and a twentieth more is asked for
}
bool roomFor(uint64_t size, uint64_t bases, long long free) {
    return free < 0 || static_cast<uint64_t>(free) >= size + roomToLeave(size, bases);
}

Program programNow() {
    const util::MemoryPast m = util::memoryPast();
    return {fired::kept(), util::stepsLeftOut(), m.peak, m.first, util::linesKept()};
}
void setProgram(const Program& p) {
    fired::restore(p.fired);
    util::setStepsLeftOut(p.stepsLeftOut);
    util::setMemoryPast({p.peakMemory, p.firstPeak});
    util::setLinesKept(p.said);
}

}}  // namespace ts::save
