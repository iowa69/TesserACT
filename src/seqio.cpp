#include "seqio.h"
#include "worker_pool.h"
#include "util.h"
#include "polish_quality.h"
#include "defaults.h"
#include "steady_sort.h"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <thread>

#include <sys/stat.h>

namespace ts {
namespace {

// Large block reads with an in-buffer newline scan. gzgets() is roughly an
// order of magnitude slower because it copies byte by byte through the zlib
// state machine.
constexpr size_t kIoBuffer = 1u << 22;    // 4 MiB
constexpr size_t kZlibBuffer = 1u << 20;  // 1 MiB internal inflate buffer
constexpr size_t kWriteBuffer = 1u << 20;

// Table form of baseCode(), so the packing loop is a load instead of a switch.
struct BaseLut {
    int8_t v[256];
    BaseLut() {
        for (int i = 0; i < 256; ++i) v[i] = static_cast<int8_t>(baseCode(static_cast<char>(i)));
    }
};
const BaseLut kLut;

// Pairing key of a read name: its first whitespace-delimited token, less the mate
// suffix, hashed. The low 62 bits hash the stem; the top 2 bits hold a trailing
// '.1' / '.2' that was set aside (0 when there was none), so a key still costs 8
// bytes per read, as the plain hash did.
constexpr uint64_t kStemBits = (1ULL << 62) - 1;

uint64_t nameKeyOf(const char* s, size_t n) {
    size_t e = 0;
    while (e < n && s[e] != ' ' && s[e] != '\t') ++e;
    // Mate suffixes differ between the two files of a pair by design.
    if (e >= 2 && s[e - 2] == '/' && (s[e - 1] == '1' || s[e - 1] == '2')) e -= 2;
    // fastq-dump --readids writes the mate as a '.1' / '.2' suffix instead
    // (SRR1.7.1 and SRR1.7.2), which failed as "out of sync at record 1". The digit
    // is kept apart rather than dropped, so that matesAgree() can still demand an
    // exact match whenever the two names do not both carry one.
    uint64_t dot = 0;
    if (e >= 3 && s[e - 2] == '.' && (s[e - 1] == '1' || s[e - 1] == '2')) {
        dot = static_cast<uint64_t>(s[e - 1] - '0');
        e -= 2;
    }
    uint64_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < e; ++i) {
        h ^= static_cast<unsigned char>(s[i]);
        h *= 1099511628211ULL;
    }
    return (h & kStemBits) | (dot << 62);
}

// Whether two names can be mates. Accepts every pair the '/1' '/2' rule accepted
// (same stem and the same '.d' suffix, or none on either: identical keys), and in
// addition '.1' against '.2' on one stem, which sets `viaDot`. 'X' against 'X.1'
// is still refused.
bool matesAgree(uint64_t a, uint64_t b, bool& viaDot) {
    viaDot = false;
    if (a == b) return true;
    if ((a & kStemBits) != (b & kStemBits)) return false;
    if ((a >> 62) != 0 && (b >> 62) != 0) {
        viaDot = true;
        return true;
    }
    return false;
}

std::string trimName(const std::string& s) {
    size_t e = s.find_first_of(" \t");
    return e == std::string::npos ? s : s.substr(0, e);
}

// The members of a gzip file are walked here and not by gzread(): that takes everything
// behind a member that does not start like another one for padding and reports a clean
// end. A damaged header of a later member, or plain text joined to a gzip file, then
// cost the rest of the reads without a word. Only zero bytes are padding, as for gzip -t.
class GzReader {
public:
    GzReader() = default;
    ~GzReader() { close(); }
    GzReader(const GzReader&) = delete;
    GzReader& operator=(const GzReader&) = delete;

    bool open(const std::string& path, std::string& error) {
        close();
        file_ = std::fopen(path.c_str(), "rb");
        if (!file_) {
            error = "cannot open '" + path + "': " + std::strerror(errno);
            return false;
        }
        in_.resize(kZlibBuffer);
        buf_.resize(kIoBuffer);
        pos_ = end_ = 0;
        padding_ = 0;
        eof_ = failed_ = truncated_ = inMember_ = packed_ = false;
        message_.clear();
        z_ = z_stream();
        refill();
        if (z_.avail_in >= 2 && in_[0] == 0x1f && in_[1] == 0x8b) {
            if (inflateInit2(&z_, 15 + 16) != Z_OK) {
                error = "cannot read '" + path + "': not enough memory";
                return false;
            }
            packed_ = inMember_ = true;
        }
        return true;
    }

    void close() {
        if (packed_) inflateEnd(&z_);
        packed_ = false;
        if (file_) std::fclose(file_);
        file_ = nullptr;
    }

    bool failed() const { return failed_; }

    // Zero bytes behind the last member, once the end is reached.
    uint64_t padding() const { return padding_; }

    std::string ioMessage() const {
        std::string msg = message_.empty() ? std::string("read error") : message_;
        if (truncated_) {
            msg += " (the gzip stream stops before its end-of-member trailer: the file is "
                   "truncated or incomplete; 'gzip -t' confirms it)";
        }
        return msg;
    }

    // `out` points into the internal buffer and is invalidated by the next call.
    bool nextLine(const char*& out, size_t& len) {
        for (;;) {
            if (pos_ < end_) {
                char* base = buf_.data();
                const void* nl = std::memchr(base + pos_, '\n', end_ - pos_);
                if (nl) {
                    size_t idx = static_cast<size_t>(static_cast<const char*>(nl) - base);
                    out = base + pos_;
                    len = idx - pos_;
                    if (len && out[len - 1] == '\r') --len;
                    pos_ = idx + 1;
                    return true;
                }
            }
            if (eof_) {
                if (pos_ < end_) {
                    out = buf_.data() + pos_;
                    len = end_ - pos_;
                    if (len && out[len - 1] == '\r') --len;
                    pos_ = end_;
                    return true;
                }
                return false;
            }
            if (pos_ > 0) {
                std::memmove(buf_.data(), buf_.data() + pos_, end_ - pos_);
                end_ -= pos_;
                pos_ = 0;
            }
            if (end_ == buf_.size()) buf_.resize(buf_.size() * 2);  // single very long FASTA line
            const size_t got = readText(buf_.data() + end_, buf_.size() - end_);
            if (got == 0) eof_ = true;   // the end, or an error (failed_)
            end_ += got;
        }
    }

private:
    bool refill() {
        const size_t got = std::fread(in_.data(), 1, in_.size(), file_);
        z_.next_in = in_.data();
        z_.avail_in = static_cast<uInt>(got);
        if (got == 0 && std::ferror(file_)) fail(std::strerror(errno));
        return got > 0;
    }

    size_t fail(const char* why) {
        if (!failed_) message_ = why;
        failed_ = true;
        return 0;
    }

    // Up to n bytes of text; 0 at its end and after an error.
    size_t readText(char* out, size_t n) {
        n = std::min(n, size_t{1} << 30);
        for (;;) {
            if (z_.avail_in == 0 && !refill()) {
                // The input ended inside a member, with no final block or CRC/ISIZE
                // trailer. Taken as a clean end, a partial download was assembled from
                // the records it happened to hold, with exit 0.
                if (inMember_ && !failed_) {
                    truncated_ = true;
                    fail("unexpected end of file");
                }
                return 0;
            }
            if (!packed_) {
                const size_t k = std::min<size_t>(n, z_.avail_in);
                std::memcpy(out, z_.next_in, k);
                z_.next_in += k;
                z_.avail_in -= static_cast<uInt>(k);
                return k;
            }
            if (!inMember_) {
                if (padding_ > 0 || *z_.next_in == 0) {
                    for (; z_.avail_in > 0; --z_.avail_in, ++padding_) {
                        if (*z_.next_in++ != 0) return fail("damaged gzip data behind a complete member");
                    }
                    continue;
                }
                inflateReset(&z_);
                inMember_ = true;
            }
            z_.next_out = reinterpret_cast<Bytef*>(out);
            z_.avail_out = static_cast<uInt>(n);
            const int rc = inflate(&z_, Z_NO_FLUSH);
            if (rc == Z_STREAM_END) inMember_ = false;
            else if (rc != Z_OK && rc != Z_BUF_ERROR) return fail(z_.msg ? z_.msg : "damaged gzip data");
            if (const size_t made = n - z_.avail_out) return made;
        }
    }

    std::FILE* file_ = nullptr;
    z_stream z_ = z_stream();
    std::vector<unsigned char> in_;
    bool packed_ = false;     // gzip, by its first two bytes
    bool inMember_ = false;   // inside a gzip member
    uint64_t padding_ = 0;
    std::string message_;
    std::vector<char> buf_;
    size_t pos_ = 0;
    size_t end_ = 0;
    bool eof_ = false;
    bool failed_ = false;
    bool truncated_ = false;
};

// Walks a FASTA or FASTQ stream (format detected from the first record) and
// calls fn(name, seq, seqLen, qual) once per record. `seq` and `qual` are only
// valid inside the callback, and `qual` is null for FASTA. fn returns false to
// abort, having already filled `error`. When `blankLines` is given, it is
// incremented once per empty line skipped where a FASTQ header was due.
template <typename Fn>
bool forEachRecord(GzReader& r, const std::string& path, std::string& error, Fn&& fn,
                   size_t* blankLines = nullptr) {
    const char* line = nullptr;
    size_t len = 0;
    std::string name;
    std::string seqBuf;
    name.reserve(128);
    seqBuf.reserve(1024);

    auto readError = [&]() {
        error = "read error in '" + path + "': " + r.ioMessage();
        return false;
    };
    // A record cut short by the end of the input. When the input itself failed
    // (a truncated gzip stream) that is the cause worth reporting.
    auto truncatedRecord = [&]() {
        if (r.failed()) return readError();
        error = "truncated FASTQ record '" + trimName(name) + "' in '" + path + "'";
        return false;
    };

    do {
        if (!r.nextLine(line, len)) {
            if (r.failed()) return readError();
            return true;  // empty file
        }
    } while (len == 0);

    if (line[0] == '@') {
        for (;;) {
            if (len == 0 || line[0] != '@') {
                if (r.failed()) return readError();
                error = "malformed FASTQ in '" + path + "': expected a '@' header line";
                return false;
            }
            name.assign(line + 1, len - 1);
            if (!r.nextLine(line, len)) return truncatedRecord();
            // Copied because reading the quality line invalidates `line`.
            seqBuf.assign(line, len);
            const size_t seqLen = seqBuf.size();
            if (!r.nextLine(line, len)) return truncatedRecord();
            if (len == 0 || line[0] != '+') {
                if (r.failed()) return readError();
                error = "malformed FASTQ record '" + trimName(name) + "' in '" + path +
                        "': expected a '+' separator";
                return false;
            }
            if (!r.nextLine(line, len)) return truncatedRecord();
            if (len != seqLen) {
                if (r.failed()) return readError();
                error = "malformed FASTQ record '" + trimName(name) + "' in '" + path +
                        "': quality length differs from sequence length";
                return false;
            }
            if (!fn(name, seqBuf.data(), seqLen, line)) return false;
            // Empty lines where the next header is due -- a trailing blank line, or
            // one between records -- are skipped, as kseq and Biopython skip them; a
            // file ending in "\n\n" used to fail as "expected a '@' header line". The
            // sequence and quality lines above are still read verbatim, so a
            // zero-length record is unaffected.
            bool more;
            while ((more = r.nextLine(line, len)) && len == 0) {
                if (blankLines) ++*blankLines;
            }
            if (!more) break;
        }
    } else if (line[0] == '>') {
        bool more = true;
        while (more) {
            name.assign(line + 1, len - 1);
            seqBuf.clear();
            for (;;) {
                more = r.nextLine(line, len);
                if (!more || (len > 0 && line[0] == '>')) break;
                seqBuf.append(line, len);
            }
            if (!fn(name, seqBuf.data(), seqBuf.size(), nullptr)) return false;
        }
    } else {
        if (r.failed()) return readError();
        error = "unrecognised format in '" + path + "': expected FASTA ('>') or FASTQ ('@')";
        return false;
    }

    if (r.failed()) return readError();
    return true;
}

}  // namespace

// Length of the read once its 3' end has been cut back to where quality holds
// up. Illumina reads decay towards the 3' end, and on 2x250/2x300 MiSeq runs
// the last stretch can fall to Q3 -- a ~50% error rate, i.e. noise. Those bases
// are worse than useless: the corrector will happily rewrite them into
// plausible genomic sequence, and the fabrication enters the graph as trusted
// evidence. Cutting them before anything is counted is the only place the fix
// is cheap, because the trusted k-mer set is built from this same pass.
//
// The window is walked from the 3' end, the same rule fastp's --cut_tail uses,
// so the two tools agree on where a read stops being trustworthy.
uint32_t qualityTrimmedLength(const char* qual, size_t len, const QualityTrim& qt) {
    if (!qt.enabled || qual == nullptr || len == 0) return static_cast<uint32_t>(len);
    const int w = qt.windowSize;
    if (w <= 0 || static_cast<size_t>(w) > len) return static_cast<uint32_t>(len);

    const int threshold = qt.meanQuality;
    size_t end = len;
    int sum = 0;
    for (size_t i = end - static_cast<size_t>(w); i < end; ++i) {
        sum += qual[i] - qt.phredOffset;
    }
    // Shrink one base at a time; the window slides with the end, so the sum is
    // maintained rather than recomputed.
    while (end > static_cast<size_t>(w)) {
        if (sum >= threshold * w) break;
        sum -= qual[end - 1] - qt.phredOffset;
        sum += qual[end - 1 - static_cast<size_t>(w)] - qt.phredOffset;
        --end;
    }
    if (end == static_cast<size_t>(w) && sum < threshold * w) end = 0;
    return static_cast<uint32_t>(end);
}

namespace {

// Error path only: recovers a record's name so the message can point at it.
std::string recordNameAt(const std::string& path, size_t index) {
    GzReader r;
    std::string err;
    if (!r.open(path, err)) return "<unreadable>";
    std::string found = "<missing>";
    size_t i = 0;
    forEachRecord(r, path, err, [&](const std::string& name, const char*, size_t, const char*) {
        if (i++ == index) {
            found = trimName(name);
            return false;
        }
        return true;
    });
    return found;
}

// Writes one read into the shared 2-bit buffer. Reads are packed back to back,
// so the first and last word of a read can be shared with a neighbouring read
// that another thread owns; those two get an atomic OR while the fully owned
// interior words get plain stores. Everything starts zeroed, so OR is enough.
void packSequence(uint64_t* data, uint64_t* amb, uint64_t startBit, const char* seq, uint32_t len) {
    uint32_t p = 0;
    while (p < len) {
        const uint64_t bit = startBit + p;
        const size_t w = static_cast<size_t>(bit >> 5);
        const unsigned off = static_cast<unsigned>(bit & 31);
        unsigned take = 32 - off;
        if (take > len - p) take = len - p;
        uint64_t acc = 0;
        for (unsigned t = 0; t < take; ++t) {
            int c = kLut.v[static_cast<unsigned char>(seq[p + t])];
            if (c < 0) {
                const uint64_t ab = bit + t;
                __atomic_fetch_or(&amb[ab >> 6], 1ULL << (ab & 63), __ATOMIC_RELAXED);
                c = 0;
            }
            acc |= static_cast<uint64_t>(c) << ((off + t) * 2);
        }
        if (off == 0 && take == 32) {
            data[w] = acc;
        } else {
            __atomic_fetch_or(&data[w], acc, __ATOMIC_RELAXED);
        }
        p += take;
    }
}

template <typename Fn>
void runParallel(size_t nTasks, int threads, Fn&& fn) {
    if (nTasks == 0) return;
    size_t nt = threads > 0 ? static_cast<size_t>(threads) : 1;
    if (nt > nTasks) nt = nTasks;
    if (nt <= 1) {
        for (size_t i = 0; i < nTasks; ++i) fn(i);
        return;
    }
    std::atomic<size_t> next{0};
    WorkerPool pool;
    pool.reserve(nt);
    for (size_t t = 0; t < nt; ++t) {
        pool.emplace_back([&] {
            for (;;) {
                size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= nTasks) break;
                fn(i);
            }
        });
    }
    for (auto& th : pool) th.join();
}

// One input file. Records of a file always land on an arithmetic progression of
// global read indices, which is what lets the second pass run file-parallel:
// stride 2 for the two members of a pair, stride 1 otherwise.
struct FileSlot {
    std::string path;
    bool needNames = false;
    size_t base = 0;
    size_t stride = 1;
    size_t count = 0;
    uint64_t bases = 0;
    uint64_t trimmedBases = 0;
    uint32_t maxLen = 0;
    size_t blankLines = 0;
    uint64_t padding = 0;
    unsigned char lowQual = 255, highQual = 0;   // quality characters as written
    std::vector<uint32_t> lengths;
    std::vector<uint64_t> nameKeys;
    std::array<uint8_t, 256> quality{};     // 1: this letter stands for a quality somewhere (asked for the originals only)
    bool without = false;                   // a base without a quality
};

enum LibMode { kSingle, kPaired, kInterleaved };

struct LibPlan {
    size_t slotA = 0;
    size_t slotB = 0;
    LibMode mode = kSingle;
};

}  // namespace

bool SequenceStore::load(const std::vector<Library>& libs, int threads, std::string& error) {
    error.clear();
    data_.clear();
    ambiguous_.clear();
    offsets_.clear();
    totalBases_ = 0;
    maxLen_ = 0;
    paired_ = false;
    pairedReads_ = 0;
    trimmedBases_ = 0;
    laid_.reset();
    std::vector<uint64_t>().swap(originalData_);
    std::vector<uint64_t>().swap(originalAmbiguous_);
    std::vector<uint64_t>().swap(originalQualities_);
    originalQualitiesRetained_ = false;
    originalsHidden_ = false;
    std::vector<uint64_t>().swap(confident_);
    const bool wantConfidence = !originalsOnly_ && env::integer("TESSERACT_WEAK_KMER", 0) > 0;
    std::atomic<bool> qualitiesSeen{false};
    loadStats_ = LoadStats();
    // TESSERACT_GAPFILL_ORIGINAL: the gap filler's floor-1 checks read the bases as sequenced.
    // Retaining them does not change polishing, which uses them only under its own flag.
    const bool sharedOriginals = quality_consensus::enabled() || defaults::gapfillOriginal();
    const bool retainOriginalQuality = sharedOriginals || env::integer("TESSERACT_TIPS", 0) != 0 ||
                                       env::integer("TESSERACT_LADDER_LEARN", 0) != 0 || env::integer("TESSERACT_MATE_JOIN", 0) != 0;   // these alone: kept for them only

    const bool keepsQuality = originalsOnly_ || retainOriginalQuality;

    std::vector<FileSlot> slots;
    std::vector<LibPlan> plans;
    slots.reserve(libs.size() * 2);
    plans.reserve(libs.size());

    for (const Library& lib : libs) {
        if (lib.r1.empty()) {
            error = "library has no r1 file";
            return false;
        }
        // Paired mode used to win silently over the interleaved flag, so the
        // interleaved reading of r1 was dropped without a word.
        if (lib.interleaved && !lib.r2.empty()) {
            error = "library gives both an interleaved file ('" + lib.r1 + "') and an r2 file ('" +
                    lib.r2 + "')";
            return false;
        }
        LibPlan plan;
        plan.slotA = slots.size();
        if (!lib.r2.empty()) {
            plan.mode = kPaired;
            slots.emplace_back();
            slots.back().path = lib.r1;
            slots.back().needNames = true;
            plan.slotB = slots.size();
            slots.emplace_back();
            slots.back().path = lib.r2;
            slots.back().needNames = true;
        } else if (lib.interleaved) {
            plan.mode = kInterleaved;
            plan.slotB = plan.slotA;
            slots.emplace_back();
            slots.back().path = lib.r1;
            slots.back().needNames = true;
        } else {
            plan.mode = kSingle;
            plan.slotB = plan.slotA;
            slots.emplace_back();
            slots.back().path = lib.r1;
        }
        plans.push_back(plan);
    }

    // The same file named twice -- as both mates of a pair, or in two libraries --
    // loads every read in it twice. As mates, the names agree, so the pairing check
    // passed: R2 was never read and each R1 read counted double, which makes every
    // error k-mer solid. Compared by device and inode, so a symlink or another
    // spelling of the path is caught too. A path that cannot be stat()ed is left
    // for open() to report.
    for (size_t a = 0; a < slots.size(); ++a) {
        struct stat sa;
        if (::stat(slots[a].path.c_str(), &sa) != 0) continue;
        for (size_t b = a + 1; b < slots.size(); ++b) {
            struct stat sb;
            if (::stat(slots[b].path.c_str(), &sb) != 0) continue;
            if (sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino) {
                error = "the same input file is given twice ('" + slots[a].path + "' and '" +
                        slots[b].path + "'): its reads would be loaded twice";
                return false;
            }
        }
    }

    // Pass 1: count records and bases so every buffer is allocated exactly once.
    std::vector<std::string> slotErr(slots.size());
    runParallel(slots.size(), threads, [&](size_t s) {
        FileSlot& slot = slots[s];
        GzReader r;
        if (!r.open(slot.path, slotErr[s])) return;
        forEachRecord(r, slot.path, slotErr[s],
                      [&](const std::string& name, const char*, size_t rawLen, const char* qual) {
                          if (rawLen > 0xFFFFFFFFull) {
                              slotErr[s] = "record '" + trimName(name) + "' in '" + slot.path +
                                           "' is longer than 4 Gbp";
                              return false;
                          }
                          // Must match pass 2 exactly or the buffers mis-size.
                          const uint32_t len = qualityTrimmedLength(qual, rawLen, qtrim_);
                          if (qual) {
                              for (size_t i = 0; i < rawLen; ++i) {
                                  const unsigned char q = static_cast<unsigned char>(qual[i]);
                                  slot.lowQual = std::min(slot.lowQual, q);
                                  slot.highQual = std::max(slot.highQual, q);
                              }
                          }
                          slot.trimmedBases += rawLen - len;
                          slot.lengths.push_back(len);
                          slot.bases += len;
                          if (len > slot.maxLen) slot.maxLen = len;
                          if (keepsQuality && qual) for (uint32_t p = 0; p < len; ++p) slot.quality[static_cast<unsigned char>(qual[p])] = 1;
                          else if (len > 0) slot.without = true;
                          if (slot.needNames) slot.nameKeys.push_back(nameKeyOf(name.data(), name.size()));
                          return true;
                      },
                      &slot.blankLines);
        slot.padding = r.padding();
    });
    for (const std::string& e : slotErr) {
        if (!e.empty()) {
            error = e;
            return false;
        }
    }

    size_t blankLines = 0;
    size_t dotSuffixPairs = 0;
    for (FileSlot& slot : slots) {
        slot.count = slot.lengths.size();
        trimmedBases_ += slot.trimmedBases;
        blankLines += slot.blankLines;
        // The rule of the runner's read check. A warning only: a Phred+33 file without a
        // base below Q31 and with one above Q41 looks the same.
        if (slot.lowQual >= 64 && slot.highQual > 74) {
            std::fprintf(stderr, "      warning: '%s': the qualities look like Phred+64 (codes %d-%d) and are read as Phred+33: "
                                 "each counts as 31 better than it is, so bad ends are not trimmed and read errors count as "
                                 "good bases. Convert the file first (e.g. seqtk seq -VQ64)\n",
                         slot.path.c_str(), slot.lowQual, slot.highQual);
        }
        if (slot.padding > 0) {
            util::sayAndKeep("      warning: '%s' goes on with %llu zero bytes behind its last gzip member: padding, or the "
                                 "end of a file that was never written. The %zu reads before them are used\n",
                         slot.path.c_str(), static_cast<unsigned long long>(slot.padding), slot.count);
        }
    }

    // Pairing sanity checks, then the global read index layout.
    //
    // Paired libraries are laid out first, so every read below `pairedReads_`
    // has its mate at i^1 and everything above is unpaired. That lets one run
    // mix the two -- which is exactly what merging overlapping mates produces:
    // a pile of single-end fragments plus the pairs that did not merge.
    size_t nextRead = 0;
    for (int phase = 0; phase < 2; ++phase) {
    for (size_t li = 0; li < plans.size(); ++li) {
        LibPlan& plan = plans[li];
        const bool isSingle = plan.mode == kSingle;
        if ((phase == 0) == isSingle) continue;
        FileSlot& a = slots[plan.slotA];
        if (plan.mode == kPaired) {
            FileSlot& b = slots[plan.slotB];
            if (a.count != b.count) {
                error = "paired files are out of sync: '" + a.path + "' has " +
                        std::to_string(a.count) + " records but '" + b.path + "' has " +
                        std::to_string(b.count);
                return false;
            }
            for (size_t j = 0; j < a.count; ++j) {
                bool viaDot = false;
                if (matesAgree(a.nameKeys[j], b.nameKeys[j], viaDot)) {
                    dotSuffixPairs += viaDot;
                } else {
                    error = "paired files are out of sync at record " + std::to_string(j + 1) +
                            ": '" + a.path + "' has '" + recordNameAt(a.path, j) + "' but '" +
                            b.path + "' has '" + recordNameAt(b.path, j) + "'";
                    return false;
                }
            }
            a.base = nextRead;
            a.stride = 2;
            b.base = nextRead + 1;
            b.stride = 2;
            nextRead += a.count * 2;
        } else if (plan.mode == kInterleaved) {
            if (a.count % 2 != 0) {
                error = "interleaved file '" + a.path + "' has an odd number of records (" +
                        std::to_string(a.count) + "); its last read has no mate";
                return false;
            }
            for (size_t j = 0; j + 1 < a.count; j += 2) {
                bool viaDot = false;
                if (matesAgree(a.nameKeys[j], a.nameKeys[j + 1], viaDot)) {
                    dotSuffixPairs += viaDot;
                } else {
                    error = "interleaved file '" + a.path + "' is out of sync at record " +
                            std::to_string(j + 1) + ": '" + recordNameAt(a.path, j) +
                            "' is not mated with '" + recordNameAt(a.path, j + 1) + "'";
                    return false;
                }
            }
            a.base = nextRead;
            a.stride = 1;
            nextRead += a.count;
        } else {
            a.base = nextRead;
            a.stride = 1;
            nextRead += a.count;
        }
    }

    // The boundary between paired and single reads: every paired library is laid
    // out, also when it holds no read. Without a paired library, or with empty
    // ones only, it is 0: set later, single reads would count as paired and read i
    // would be the mate of read i^1 -- two unrelated reads, taken as spanning
    // evidence, or a read past the end of the arrays.
    if (phase == 0) pairedReads_ = nextRead;
    }
    const size_t nReads = nextRead;
    uint64_t total = 0;
    for (const FileSlot& slot : slots) {
        total += slot.bases;
        if (slot.maxLen > maxLen_) maxLen_ = slot.maxLen;
    }
    totalBases_ = total;
    paired_ = pairedReads_ > 0;

    offsets_.assign(nReads + 1, 0);
    for (const FileSlot& slot : slots) {
        for (size_t j = 0; j < slot.count; ++j) {
            offsets_[slot.base + j * slot.stride + 1] = slot.lengths[j];
        }
    }
    for (size_t i = 0; i < nReads; ++i) offsets_[i + 1] += offsets_[i];

    for (FileSlot& slot : slots) {
        slot.lengths.clear();
        slot.lengths.shrink_to_fit();
        slot.nameKeys.clear();
        slot.nameKeys.shrink_to_fit();
    }

    data_.assign(static_cast<size_t>((totalBases_ + 31) / 32), 0);
    ambiguous_.assign(static_cast<size_t>((totalBases_ + 63) / 64), 0);
    std::array<uint8_t, 256> packedAs{};             // by the letter in the file: which of qualityValues_
    uint8_t packedNone = 0;                          // that of a base without a quality
    if (keepsQuality) {
        const auto valueOf = [&](size_t letter) {
            const int q = static_cast<int>(letter) - qtrim_.phredOffset;
            return static_cast<int8_t>(q < 0 || q > 93 ? -1 : originalsOnly_ ? std::min(q, 62) : q);
        };
        qualityValues_.clear();
        for (const FileSlot& slot : slots) {
            if (slot.without) qualityValues_.push_back(-1);
            for (size_t c = 0; c < slot.quality.size(); ++c) if (slot.quality[c]) qualityValues_.push_back(valueOf(c));
        }
        ::steady::sort(qualityValues_.begin(), qualityValues_.end());
        qualityValues_.erase(std::unique(qualityValues_.begin(), qualityValues_.end()), qualityValues_.end());
        if (qualityValues_.empty()) qualityValues_.push_back(-1);
        const auto indexOf = [&](int8_t v) { return static_cast<uint8_t>(std::min<std::ptrdiff_t>(std::lower_bound(qualityValues_.begin(), qualityValues_.end(), v) - qualityValues_.begin(), static_cast<std::ptrdiff_t>(qualityValues_.size()) - 1)); };
        for (size_t c = 0; c < packedAs.size(); ++c) packedAs[c] = indexOf(valueOf(c));
        packedNone = indexOf(-1);
        for (qualityBits_ = 1; (size_t{1} << qualityBits_) < qualityValues_.size();) ++qualityBits_;
        qualityValues_.resize(size_t{1} << qualityBits_, -1);
        originalQualities_.assign(static_cast<size_t>((totalBases_ * qualityBits_ + 63) / 64), 0);
    }

    // Files share boundary words of the bitmap, so its bits are set atomically.
    std::vector<std::atomic<uint64_t>> confident(wantConfidence ? static_cast<size_t>((totalBases_ + 63) / 64) : 0);
    for (auto& w : confident) w.store(0, std::memory_order_relaxed);

    // Pass 2: file-parallel packing into offsets that are already known.
    uint64_t* data = data_.data();
    uint64_t* amb = ambiguous_.data();
    runParallel(slots.size(), threads, [&](size_t s) {
        FileSlot& slot = slots[s];
        GzReader r;
        if (!r.open(slot.path, slotErr[s])) return;
        size_t j = 0;
        forEachRecord(r, slot.path, slotErr[s],
                      [&](const std::string& name, const char* seq, size_t rawLen, const char* qual) {
                          if (j >= slot.count) {
                              slotErr[s] = "'" + slot.path + "' changed while it was being read";
                              return false;
                          }
                          const size_t len = qualityTrimmedLength(qual, rawLen, qtrim_);
                          const size_t read = slot.base + j * slot.stride;
                          const uint64_t start = offsets_[read];
                          if (offsets_[read + 1] - start != len) {
                              slotErr[s] = "'" + slot.path + "' changed while it was being read (" +
                                           "record '" + trimName(name) + "')";
                              return false;
                          }
                          packSequence(data, amb, start, seq, static_cast<uint32_t>(len));
                          if (keepsQuality) {
                              uint64_t bit = start * qualityBits_, word = 0;      // files share the words at their boundaries
                              const auto write = [&](uint64_t at) { if (word) __atomic_fetch_or(&originalQualities_[at], word, __ATOMIC_RELAXED); };
                              for (size_t p = 0; p < len; ++p, bit += qualityBits_) {
                                  const uint64_t v = qual ? packedAs[static_cast<unsigned char>(qual[p])] : packedNone;
                                  word |= v << (bit & 63);
                                  if ((bit & 63) + qualityBits_ < 64) continue;
                                  write(bit >> 6);
                                  word = (bit & 63) + qualityBits_ > 64 ? v >> (64 - (bit & 63)) : 0;
                              }
                              write(bit >> 6);
                          }
                          if (wantConfidence && qual) {
                              qualitiesSeen.store(true, std::memory_order_relaxed);
                              for (size_t p = 0; p < len;) {
                                  const uint64_t bit = start + p;
                                  const size_t n = std::min<size_t>(len - p, 64 - (bit & 63));
                                  uint64_t word = 0;
                                  for (size_t i = 0; i < n; ++i) {
                                      const int q = static_cast<unsigned char>(qual[p + i]) - qtrim_.phredOffset;
                                      if (q >= kConfidentQ) word |= uint64_t{1} << ((bit & 63) + i);
                                  }
                                  confident[bit >> 6].fetch_or(word, std::memory_order_relaxed);
                                  p += n;
                              }
                          }
                          ++j;
                          return true;
                      });
        if (slotErr[s].empty() && j != slot.count) {
            slotErr[s] = "'" + slot.path + "' changed while it was being read";
        }
    });
    for (const std::string& e : slotErr) {
        if (!e.empty()) {
            error = e;
            data_.clear();
            ambiguous_.clear();
            offsets_.clear();
            totalBases_ = 0;
            maxLen_ = 0;
            paired_ = false;
            pairedReads_ = 0;
            std::vector<uint64_t>().swap(originalQualities_);
            return false;
        }
    }
    if (qualitiesSeen.load()) {
        confident_.resize(confident.size());
        for (size_t i = 0; i < confident.size(); ++i) confident_[i] = confident[i].load(std::memory_order_relaxed);
    }
    if (originalsOnly_) {
        originalData_ = std::move(data_);
        originalAmbiguous_ = std::move(ambiguous_);
        originalQualitiesRetained_ = true;
        return true;
    }
    if (retainOriginalQuality) {
        originalData_ = data_;
        originalAmbiguous_ = ambiguous_;
        originalQualitiesRetained_ = true;
        if (!sharedOriginals) hideOriginals();
        std::fprintf(stderr, "[qualitypolish] retained_original=1 reads=%zu bases=%zu bytes=%zu phred_offset=%d missing_quality=255\n",
                     size(), totalBases(), originalQualityBytes(), qtrim_.phredOffset);
    }
    loadStats_.files = slots.size();
    loadStats_.records = nReads;
    loadStats_.interRecordBlankLines = blankLines;
    loadStats_.dotSuffixMatePairs = dotSuffixPairs;
    // Printed on every run, zeros included: the loader's two tolerances (blank lines
    // between FASTQ records, '.1'/'.2' mate names) never change the reads of a file the
    // release accepted, and this line is how a run log shows whether either was used.
    std::fprintf(stderr, "[seqio] files=%zu records=%zu interrecord_blank_lines=%zu dot_suffix_mate_pairs=%zu\n",
                 loadStats_.files, loadStats_.records, loadStats_.interRecordBlankLines,
                 loadStats_.dotSuffixMatePairs);
    return true;
}

void SequenceStore::makeRoom(const std::vector<uint32_t>& lengths) {
    offsets_.assign(lengths.size() + 1, 0);
    maxLen_ = 0;
    for (size_t i = 0; i < lengths.size(); ++i) {
        offsets_[i + 1] = offsets_[i] + lengths[i];
        maxLen_ = std::max(maxLen_, lengths[i]);
    }
    totalBases_ = offsets_.back();
    data_.assign(static_cast<size_t>((totalBases_ + 31) / 32), 0);
    ambiguous_.clear();
    paired_ = false;
    pairedReads_ = 0;
}

void SequenceStore::put(size_t read, const std::vector<int8_t>& text) {
    uint64_t at = offsets_[read], word = 0;
    for (size_t p = 0; p < text.size(); ++p, ++at) {
        word |= static_cast<uint64_t>(text[p] & 3) << ((at & 31) * 2);
        if ((at & 31) == 31 || p + 1 == text.size()) {      // neighbours share the word at their border
            __atomic_fetch_or(&data_[at >> 5], word, __ATOMIC_RELAXED);
            word = 0;
        }
    }
}

void SequenceStore::decode(size_t read, std::string& out) const {
    const uint32_t len = length(read);
    out.resize(len);
    const uint64_t start = offsets_[read];
    const bool hasAmb = !ambiguous_.empty();
    for (uint32_t p = 0; p < len; ++p) {
        const uint64_t bit = start + p;
        if (hasAmb && ((ambiguous_[bit >> 6] >> (bit & 63)) & 1ULL)) {
            out[p] = 'N';
            continue;
        }
        out[p] = codeBase(static_cast<int>((data_[bit >> 5] >> ((bit & 31) * 2)) & 3));
    }
}

bool SequenceStore::layOriginals(const std::string& folder) {
    if (laid_) return true;
    if (!originalsHidden_) return false;
    laid_ = LaidWords::lay({&originalData_, &originalAmbiguous_, &originalQualities_}, folder);
    if (!laid_) return false;
    for (std::vector<uint64_t>* v : {&originalData_, &originalAmbiguous_, &originalQualities_}) std::vector<uint64_t>().swap(*v);
    return true;
}

void SequenceStore::originalsBack() {
    if (!laid_) return;
    std::vector<uint64_t> letters = laid_->all(kLetters), ambiguous = laid_->all(kAmbiguous), qualities = laid_->all(kQualities);
    originalData_.swap(letters);
    originalAmbiguous_.swap(ambiguous);
    originalQualities_.swap(qualities);
    laid_.reset();
}

void SequenceStore::dropOriginals() {
    laid_.reset();
    std::vector<uint64_t>().swap(originalData_);
    std::vector<uint64_t>().swap(originalAmbiguous_);
    std::vector<uint64_t>().swap(originalQualities_);
    originalQualitiesRetained_ = false;
    originalsHidden_ = false;
}

bool SequenceStore::reloadOriginals(const std::vector<Library>& libs, int threads) {
    dropOriginals();
    SequenceStore again;
    again.qtrim_ = qtrim_;
    again.originalsOnly_ = true;
    std::string why;
    const bool loaded = again.load(libs, threads, why);
    if (!loaded || again.offsets_ != offsets_) {
        std::fprintf(stderr, "[originals] warning: not reloaded: %s\n", loaded ? "the files hold other reads than before" : why.c_str());
        return false;
    }
    originalData_ = std::move(again.originalData_);
    originalAmbiguous_ = std::move(again.originalAmbiguous_);
    originalQualities_ = std::move(again.originalQualities_);
    qualityValues_ = std::move(again.qualityValues_);
    qualityBits_ = again.qualityBits_;
    originalQualitiesRetained_ = true;
    hideOriginals();
    std::fprintf(stderr, "[originals] reloaded reads=%zu bases=%zu bytes=%zu\n", size(), totalBases(), originalQualityBytes());
    return true;
}

void SequenceStore::setBase(size_t read, uint32_t pos, int code) {
    const uint64_t bit = offsets_[read] + pos;
    const unsigned shift = static_cast<unsigned>(bit & 31) * 2;
    uint64_t& word = data_[bit >> 5];
    if (rememberInput_) replacedBases_.push_back({bit, (static_cast<uint64_t>(replacedBases_.size()) << 2) | ((word >> shift) & 3)});
    word = (word & ~(static_cast<uint64_t>(3) << shift)) |
           (static_cast<uint64_t>(code & 3) << shift);
    if (!ambiguous_.empty()) ambiguous_[bit >> 6] &= ~(1ULL << (bit & 63));
}

void SequenceStore::rememberInput() {
    rememberInput_ = true;
    inputAmbiguous_.clear();
    replacedBases_.clear();
    for (size_t w = 0; w < ambiguous_.size(); ++w)
        for (uint64_t bits = ambiguous_[w]; bits; bits &= bits - 1)
            inputAmbiguous_.push_back((static_cast<uint64_t>(w) << 6) + static_cast<uint64_t>(__builtin_ctzll(bits)));
}

void SequenceStore::sortReplaced() {
    // In place: the order of change is part of the key. Only the first change of a position is kept.
    ::steady::sort(replacedBases_.begin(), replacedBases_.end(), [](const Replaced& a, const Replaced& b) {
        return a.at != b.at ? a.at < b.at : a.change < b.change; });
    replacedBases_.erase(std::unique(replacedBases_.begin(), replacedBases_.end(),
                                     [](const Replaced& a, const Replaced& b) { return a.at == b.at; }), replacedBases_.end());
}

void SequenceStore::forgetInput() {
    rememberInput_ = false;
    std::vector<uint64_t>().swap(inputAmbiguous_);
    std::vector<Replaced>().swap(replacedBases_);
}

void SequenceStore::asSequenced(size_t read, std::vector<int8_t>& out) const {
    const uint32_t len = length(read);
    const uint64_t start = offsets_[read];
    out.resize(len);
    for (uint32_t p = 0; p < len; ++p)
        out[p] = static_cast<int8_t>(rememberInput_ ? rawBaseAt(read, p) : baseAt(read, p));
    if (!rememberInput_) return;
    for (auto e = std::lower_bound(replacedBases_.begin(), replacedBases_.end(), start,
                                   [](const Replaced& x, uint64_t v) { return x.at < v; });
         e != replacedBases_.end() && e->at < start + len; ++e)
        out[static_cast<size_t>(e->at - start)] = static_cast<int8_t>(e->change & 3);
    for (auto a = std::lower_bound(inputAmbiguous_.begin(), inputAmbiguous_.end(), start);
         a != inputAmbiguous_.end() && *a < start + len; ++a)
        out[static_cast<size_t>(*a - start)] = -1;
}

void SequenceStore::maskRange(size_t read, uint32_t from, uint32_t to) {
    const uint32_t len = length(read);
    if (from >= to || from >= len) return;
    if (to > len) to = len;
    // load() always sizes the bitmap, so this only fires for an empty store,
    // where the range guard above has already returned. Kept as a cheap
    // guarantee that the indexing below is in bounds.
    if (ambiguous_.empty()) {
        ambiguous_.assign(static_cast<size_t>((totalBases_ + 63) / 64), 0);
    }
    const uint64_t base = offsets_[read];
    for (uint32_t p = from; p < to; ++p) {
        const uint64_t bit = base + p;
        ambiguous_[bit >> 6] |= 1ULL << (bit & 63);
    }
}

void SequenceStore::unmaskRange(size_t read, uint32_t from, uint32_t to) {
    to = std::min(to, length(read));
    if (ambiguous_.empty()) return;
    for (uint64_t bit = offsets_[read] + from; bit < offsets_[read] + to; ++bit) {
        ambiguous_[bit >> 6] &= ~(1ULL << (bit & 63));
    }
}

namespace {

// Use nonrepeating seeds from both unmasked read portions. A seed repeated
// within either read cannot establish the fragment's offset.
using MateSeed = std::pair<uint64_t, int>;
std::vector<MateSeed> uniqueMateSeeds(const std::vector<int>& codes) {
    constexpr int seedLength = 19;
    constexpr uint64_t seedMask = (1ULL << (2 * seedLength)) - 1;
    std::vector<MateSeed> seeds;
    uint64_t word = 0;
    int valid = 0;
    for (int i = 0; i < static_cast<int>(codes.size()); ++i) {
        if (codes[i] < 0) { valid = 0; word = 0; continue; }
        word = ((word << 2) | static_cast<uint64_t>(codes[i])) & seedMask;
        if (++valid >= seedLength) seeds.emplace_back(word, i + 1 - seedLength);
    }
    ::steady::sort(seeds.begin(), seeds.end());
    size_t kept = 0;
    for (size_t i = 0; i < seeds.size();) {
        size_t j = i + 1;
        while (j < seeds.size() && seeds[j].first == seeds[i].first) ++j;
        if (j == i + 1) seeds[kept++] = seeds[i];
        i = j;
    }
    seeds.resize(kept);
    return seeds;
}

}  // namespace

MateRescueStats rescueMateOverlaps(SequenceStore& reads,
                                  const std::vector<uint32_t>& maskedReadIds) {
    MateRescueStats stats;
    if (!reads.paired() || maskedReadIds.empty()) return stats;
    std::vector<uint32_t> eligible = maskedReadIds;
    ::steady::sort(eligible.begin(), eligible.end());
    eligible.erase(std::unique(eligible.begin(), eligible.end()), eligible.end());
    std::vector<int> a, b;
    size_t previousPair = SIZE_MAX;
    for (uint32_t rid : eligible) {
        if (!reads.hasMate(rid)) continue;
        const size_t r1 = static_cast<size_t>(rid) & ~size_t(1), r2 = r1 + 1;
        if (r1 == previousPair) continue;
        previousPair = r1;
        ++stats.pairsExamined;
        const uint32_t n1 = reads.length(r1), n2 = reads.length(r2);
        // Bounded short-read experiment: neither tiny overlaps nor unexpectedly
        // long inputs may create an unbounded alignment search.
        if (n1 < 60 || n2 < 60 || n1 > 4096 || n2 > 4096) continue;
        a.resize(n1);
        b.resize(n2);
        for (uint32_t p = 0; p < n1; ++p) a[p] = reads.baseAt(r1, p);
        for (uint32_t p = 0; p < n2; ++p) {
            const int c = reads.baseAt(r2, n2 - 1 - p);
            b[p] = c < 0 ? -1 : 3 - c;
        }
        const auto sa = uniqueMateSeeds(a), sb = uniqueMateSeeds(b);
        std::vector<int> offsets;
        size_t ia = 0, ib = 0;
        while (ia < sa.size() && ib < sb.size()) {
            if (sa[ia].first < sb[ib].first) { ++ia; continue; }
            if (sb[ib].first < sa[ia].first) { ++ib; continue; }
            const int offset = sa[ia].second - sb[ib].second;
            // Normal inward-facing mates: R2's reverse complement starts
            // within R1 and reaches its right boundary. Adapter read-through
            // and containments are deliberately outside this experiment.
            if (offset >= 0 && offset + static_cast<int>(n2) >= static_cast<int>(n1) &&
                offset <= static_cast<int>(n1) - 60) offsets.push_back(offset);
            ++ia;
            ++ib;
        }
        ::steady::sort(offsets.begin(), offsets.end());
        offsets.erase(std::unique(offsets.begin(), offsets.end()), offsets.end());
        if (offsets.size() > 32) { ++stats.ambiguousOverlaps; continue; }
        int chosen = -1, plausible = 0;
        for (int offset : offsets) {
            int compared = 0, mismatches = 0;
            for (int p = offset; p < static_cast<int>(n1); ++p) {
                if (a[p] < 0 || b[p - offset] < 0) continue;
                ++compared;
                mismatches += a[p] != b[p - offset];
            }
            // At least 40 jointly unmasked bases, with 99% identity for the
            // accepted offset. A competing 98% offset makes it ambiguous.
            if (compared < 40 || mismatches * 100 > compared * 2) continue;
            ++plausible;
            if (mismatches * 100 <= compared) chosen = offset;
        }
        if (plausible > 1) { ++stats.ambiguousOverlaps; continue; }
        if (chosen < 0 || plausible != 1) continue;
        ++stats.overlapsAccepted;
        const bool rescue1 = std::binary_search(eligible.begin(), eligible.end(),
                                               static_cast<uint32_t>(r1));
        const bool rescue2 = std::binary_search(eligible.begin(), eligible.end(),
                                               static_cast<uint32_t>(r2));
        bool changed1 = false, changed2 = false;
        for (int p = chosen; p < static_cast<int>(n1); ++p) {
            const uint32_t p2 = n2 - 1 - static_cast<uint32_t>(p - chosen);
            // a and b are immutable snapshots: a newly rescued base cannot
            // recursively vouch for another masked base in its mate.
            if (rescue1 && a[p] < 0 && b[p - chosen] >= 0 &&
                reads.rawBaseAt(r1, static_cast<uint32_t>(p)) == b[p - chosen]) {
                reads.setBase(r1, static_cast<uint32_t>(p), b[p - chosen]);
                ++stats.basesRescued;
                changed1 = true;
            }
            if (rescue2 && b[p - chosen] < 0 && a[p] >= 0 &&
                reads.rawBaseAt(r2, p2) == 3 - a[p]) {
                reads.setBase(r2, p2, 3 - a[p]);
                ++stats.basesRescued;
                changed2 = true;
            }
        }
        stats.readsRescued += changed1 + changed2;
    }
    return stats;
}

bool writeFasta(const std::string& path, const std::vector<std::string>& seqs,
                const std::vector<std::string>& names, int lineWidth, std::string& error) {
    error.clear();
    if (!names.empty() && names.size() != seqs.size()) {
        error = "writeFasta: " + std::to_string(seqs.size()) + " sequences but " +
                std::to_string(names.size()) + " names";
        return false;
    }
    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) {
        error = "cannot open '" + path + "' for writing: " + std::strerror(errno);
        return false;
    }

    std::string buf;
    buf.reserve(kWriteBuffer + (1u << 16));
    auto flush = [&]() {
        if (buf.empty()) return true;
        bool ok = std::fwrite(buf.data(), 1, buf.size(), f) == buf.size();
        buf.clear();
        return ok;
    };

    const size_t width = lineWidth > 0 ? static_cast<size_t>(lineWidth) : 0;
    for (size_t i = 0; i < seqs.size(); ++i) {
        buf += '>';
        if (names.empty()) {
            buf += "contig_";
            buf += std::to_string(i + 1);
        } else {
            buf += names[i];
        }
        buf += '\n';
        const std::string& s = seqs[i];
        if (width == 0 || s.size() <= width) {
            buf += s;
            buf += '\n';
        } else {
            for (size_t p = 0; p < s.size(); p += width) {
                buf.append(s, p, std::min(width, s.size() - p));
                buf += '\n';
            }
        }
        if (buf.size() >= kWriteBuffer && !flush()) {
            error = "write error on '" + path + "': " + std::strerror(errno);
            std::fclose(f);
            return false;
        }
    }
    if (!flush()) {
        error = "write error on '" + path + "': " + std::strerror(errno);
        std::fclose(f);
        return false;
    }
    if (std::fclose(f) != 0) {
        error = "write error on '" + path + "': " + std::strerror(errno);
        return false;
    }
    return true;
}

}  // namespace ts
