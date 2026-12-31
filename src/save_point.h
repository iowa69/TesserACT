// Save points: what a run knows at a named place, in one file, so that a later run can go on from there (options --save-points, --continue-from).
//
// A long run that is lost near its end, or steps near the end that are to be tried again and again, need not repeat what comes before. A run that goes
// on writes the same files as one that went through, byte for byte, but for times, paths, memory and what says that it was continued.
//
// The file: a mark, a format number and the length of the whole; then sections, each with a name, a length, the shape of what it holds
// (save_archive.h) and a checksum. The first section is the head: who wrote it, from which reads, with which options and switches.
// It is written under another name, brought to the disk and renamed, so that what has the right name is whole. What is not whole is refused:
// every section is checked before the first byte of it is used.
//
// What has to be the same when a run goes on:
//   the read files     their size and a checksum of samples of their content; not their names
//   the kind of run    --meta or not
//   the options        those that act before the point (Assembler::optionsBefore_)
//   the switches       every TESSERACT_ switch that was asked before the point: env:: notes them as they are asked, so this list cannot be too
//                      short. What the steps before the point never asked cannot have changed them, and may differ.
//   the shapes         of all sections
// The engine may be another one: that is what the points are for in development. If a step BEFORE the point has changed since, though, the
// result is not that of the new engine. So the head holds the version and a checksum of the sources, and log and report say it when they differ;
// tools/save_point_reach.py tells which changed files act before a point.
#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "save_archive.h"

namespace ts { namespace save {

// Of the file, and of what the parts mean. The shapes notice new, lost and renamed parts by themselves; raise this when a part keeps its name
// and kind and means something else.
constexpr uint32_t kFormat = 1;

// The places, in the order in which a run comes by.
enum class Point { Corrected, Graph, Polished, kPoints };
const char* pointName(Point p);
const char* pointPlace(Point p);                          // in words: "before the last steps"
bool parsePoint(const std::string& name, Point& out);
std::string pointNames();                                 // all, with commas
// "all" or names with commas. False: a word that is none.
bool parsePoints(const std::string& list, std::vector<Point>& out, std::string& wrong);
std::string pointPath(const std::string& dir, Point p);   // dir/save_point.NAME

// One checksum for blocks of any size: 8 bytes at a time in four lanes, each step of which can be undone, so that no single changed byte goes unnoticed.
uint64_t checksum(const void* data, size_t n, uint64_t before);

struct InputFile {
    std::string role, path;                               // "-1", "-2", "--12", "-s", "model", ...
    uint64_t size = 0, content = 0;                       // the checksum of all of it
};
bool fingerprint(InputFile& f);                           // false: cannot be read

struct Switch { std::string name; bool set = false; std::string value; };

struct Engine { std::string version, sources, commit; };  // sources: checksum of src/ and the Makefile, made when it was built
Engine thisEngine();
bool same(const Engine& a, const Engine& b);              // the same sources
std::string shown(const Engine& e);

// Which engine did the steps up to which point.
struct Stretch { std::string upTo; Engine engine; double seconds = 0; };

struct Head {
    std::string point, startedAt, command;
    std::vector<Stretch> stretches;                       // the last one ends at this point
    double seconds = 0;                                   // from the start of the first run to the point
    bool metagenome = false;
    std::vector<InputFile> files;
    std::vector<std::pair<std::string, std::string>> options;
    std::vector<Switch> asked;                            // the switches that the steps before asked, as they were at the start
    std::vector<Switch> learned;                          // those that these steps set themselves (depth_flow.h)
    std::vector<Switch> set;                              // all that were set at the start, asked or not
    std::vector<std::string> known;                       // all that the engine knew
};

// What the program keeps outside of any object and changes before a point: how often each rule has acted, the steps left out, the memory of the run
// so far. No other static object is written before a point and read behind it (tests/check_statics.py).
struct Program {
    std::vector<std::pair<std::string, uint64_t>> fired;
    std::vector<std::pair<std::string, std::string>> stepsLeftOut;
    long long peakMemory = 0, firstPeak = 0;
    std::vector<std::string> said;                        // lines of the log that the runner looks for (util.h: sayAndKeep)
};
Program programNow();
void setProgram(const Program& p);

// Why a run with these files, options and switches cannot go on from this head; empty: it can. `asked` as they stand now, for the names in head.asked.
std::vector<std::string> misfits(const Head& head, const Head& now);

// ---- the file ----
class FileWriter : public Bytes {
public:
    explicit FileWriter(const std::string& path);         // throws Failed
    ~FileWriter() override;                               // removes what was not finished
    void begin(const std::string& section, const std::string& shape);
    void put(const void* p, size_t n) override;
    void end();
    void finish();                                        // length, to the disk, right name, folder to the disk
    uint64_t written() const { return at_; }
private:
    void flush();
    std::string path_, part_;
    std::FILE* f_ = nullptr;
    std::vector<unsigned char> frame_;
    size_t used_ = 0;
    uint64_t at_ = 0, head_ = 0, sum_ = 0, length_ = 0, sections_ = 0;
    std::string name_;
    uint64_t shape_ = 0;
};

struct Section { std::string name; uint64_t from = 0, length = 0, shape = 0, sum = 0; };

class FileReader : public Bytes {
public:
    // Reads all of it once and checks every section; throws Failed with the reason when it is not whole.
    explicit FileReader(const std::string& path);
    ~FileReader() override;
    void fits(const std::string& section, const std::string& shape) const;      // throws unless the section is there and built as in this engine
    void begin(const std::string& section, const std::string& shape);
    void get(void* p, size_t n) override;
    uint64_t left() const override { return left_; }
    void end();                                           // throws unless the section was read to its end
    uint64_t length() const { return length_; }
private:
    const Section& find(const std::string& section, const std::string& shape) const;
    void fill();
    std::string path_;
    std::FILE* f_ = nullptr;
    std::vector<Section> sections_;
    std::vector<unsigned char> frame_;
    size_t used_ = 0, have_ = 0;
    uint64_t length_ = 0, left_ = 0, unread_ = 0, sum_ = 0;
    const Section* now_ = nullptr;
};

// `content` names the parts of a section to any archive: [&](auto& a) { a(x, y); }
template <class F> std::string shapeOf(F&& content) { Archive<Does::Describe> a; content(a); return a.shape; }
template <class F> uint64_t sizeOf(F&& content) { Archive<Does::Measure> a; content(a); return a.size; }
template <class F> void write(FileWriter& f, const std::string& section, F&& content) {
    f.begin(section, shapeOf(content));
    Archive<Does::Write> a(&f);
    content(a);
    f.end();
}
template <class F> void read(FileReader& f, const std::string& section, F&& content) {
    f.begin(section, shapeOf(content));
    Archive<Does::Read> a(&f);
    content(a);
    f.end();
}

// Room on the disk of a folder in bytes, or -1 when the system does not say.
long long freeOnDisk(const std::string& dir);
// What has to stay free beside a point of this size: room for the results, and for the reads, which the last steps of a large sample put into a file
// beside the results when the memory cannot hold them (bases: the letters in the read files). That file is not part of a save point.
uint64_t roomToLeave(uint64_t size, uint64_t bases);
bool roomFor(uint64_t size, uint64_t bases, long long free);              // free < 0: not known, and it is tried

}}  // namespace ts::save
