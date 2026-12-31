#include "mappolish.h"
#include "envflags.h"

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#include <unordered_map>

#include "util.h"

extern char** environ;   // macOS does not declare it

namespace ts {

const char* mapperName(Mapper m) {
    switch (m) {
        case Mapper::Bowtie2: return "bowtie2";
        case Mapper::BwaMem:  return "bwa";
        case Mapper::Minimap2: return "minimap2";
        case Mapper::None:    return "none";
    }
    return "none";
}

bool parseMapper(const std::string& s, Mapper& out) {
    if (s == "none" || s.empty()) { out = Mapper::None; return true; }
    if (s == "bowtie2") { out = Mapper::Bowtie2; return true; }
    if (s == "bwa" || s == "bwa-mem" || s == "bwamem") { out = Mapper::BwaMem; return true; }
    return false;
}

namespace {

// Per-position evidence. Counts are capped well below overflow at any depth a
// bacterial library reaches.
struct Column {
    uint32_t base[4] = {0, 0, 0, 0};
    uint32_t deletion = 0;
    uint32_t depth = 0;
};

inline int codeOf(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

std::string shellQuote(const std::string& s) {
    std::string out = "'";
    for (char c : s) {
        if (c == '\'') out += "'\\''";
        else out.push_back(c);
    }
    out.push_back('\'');
    return out;
}

// Quoting stops the shell splitting a path, but a leading '-' still reaches
// the mapper's own option parser, so it is made relative instead.
std::string safePath(const std::string& p) {
    return (!p.empty() && p[0] == '-') ? "./" + p : p;
}

std::string joinList(const std::vector<std::string>& v) {
    std::string out;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) out.push_back(',');
        out += shellQuote(safePath(v[i]));
    }
    return out;
}

std::string binary(const std::string& dir, const char* name) {
    if (dir.empty()) return name;
    std::string p = dir;
    if (!p.empty() && p.back() != '/') p.push_back('/');
    return shellQuote(p + name);
}

bool writeFasta(const std::string& path, const std::vector<std::string>& contigs) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) return false;
    for (size_t i = 0; i < contigs.size(); ++i) {
        std::fprintf(f, ">c%zu\n", i);
        const std::string& s = contigs[i];
        for (size_t p = 0; p < s.size(); p += 80) {
            std::fwrite(s.data() + p, 1, std::min<size_t>(80, s.size() - p), f);
            std::fputc('\n', f);
        }
    }
    std::fclose(f);
    return true;
}

}  // namespace

// ---- v1.8: the SAM stream --------------------------------------------------------------------

Mapper mapperOfProgram(const std::string& program) {
    const size_t slash = program.find_last_of('/');
    const std::string base = slash == std::string::npos ? program : program.substr(slash + 1);
    if (base.compare(0, 8, "minimap2") == 0) return Mapper::Minimap2;
    if (base.compare(0, 7, "bowtie2") == 0) return Mapper::Bowtie2;
    if (base.compare(0, 3, "bwa") == 0) return Mapper::BwaMem;
    return Mapper::None;
}

std::string mapperStreamCommand(Mapper mapper, const std::string& program, const std::string& refFasta,
                                int threads, bool interleavedPairs, const std::string& stderrPath) {
    const std::string prog = shellQuote(safePath(program));
    const std::string qref = shellQuote(safePath(refFasta));
    const std::string t = std::to_string(threads > 0 ? threads : 1);
    const std::string err = stderrPath.empty() ? std::string("/dev/null") : shellQuote(safePath(stderrPath));
    if (mapper == Mapper::Minimap2) {
        // -ax sr pairs adjacent reads of one name by itself, so the same command serves paired
        // and single-end input. --secondary=no: one placement per read; -Y: a supplementary
        // alignment keeps its clipped bases.
        return prog + " -ax sr --secondary=no -Y -t " + t + " " + qref + " - 2>" + err;
    }
    if (mapper == Mapper::BwaMem) {
        return prog + " index " + qref + " >/dev/null 2>" + err + " && " + prog + " mem -Y " +
               (interleavedPairs ? "-p " : "") + "-t " + t + " " + qref + " - 2>>" + err;
    }
    return std::string();
}

SamLineKind parseSamLine(char* line, SamRecord& out) {
    if (line[0] == '@') return SamLineKind::Header;
    // qname flag rname pos mapq cigar rnext pnext tlen seq qual: all eleven are mandatory.
    char* f[11] = {nullptr};
    int nf = 0;
    for (char* p = line; p != nullptr && nf < 11;) {
        f[nf++] = p;
        char* tab = std::strchr(p, '\t');
        if (tab) { *tab = '\0'; p = tab + 1; }
        else {
            size_t L = std::strlen(p);
            while (L > 0 && (p[L - 1] == '\n' || p[L - 1] == '\r')) p[--L] = '\0';
            p = nullptr;
        }
    }
    if (nf < 11) return SamLineKind::Malformed;
    out.qname = f[0];
    out.flag = std::atoi(f[1]);
    out.rname = f[2];
    out.pos = std::atol(f[3]);
    out.mapq = std::atoi(f[4]);
    out.cigar = f[5];
    out.rnext = f[6];
    out.pnext = std::atol(f[7]);
    out.tlen = std::atol(f[8]);
    out.seq = f[9];
    out.qual = f[10];
    out.seqLen = std::strlen(f[9]);
    return SamLineKind::Record;
}

bool samCigarConsistent(const char* cigar, size_t seqLen) {
    uint64_t qlen = 0;
    for (const char* c = cigar; *c;) {
        if (*c < '0' || *c > '9') return false;
        uint64_t len = 0;
        while (*c >= '0' && *c <= '9') {
            len = len * 10 + static_cast<uint64_t>(*c++ - '0');
            if (len > (1ull << 32)) return false;
        }
        if (!*c) return false;   // a length with no operator
        switch (*c++) {
            case 'M': case 'I': case 'S': case '=': case 'X': qlen += len; break;
            case 'D': case 'N': case 'H': case 'P': break;
            default: return false;
        }
    }
    return qlen == seqLen;
}

MapperStream::~MapperStream() {
    std::string ignored;
    if (pid_ > 0 || out_ || inFd_ >= 0) finish(ignored);
    std::free(line_);
}

bool MapperStream::start(const std::string& command, bool feedStdin, std::string& error) {
    int toChild[2] = {-1, -1}, fromChild[2] = {-1, -1};
    auto closeAll = [&]() {
        for (int fd : {toChild[0], toChild[1], fromChild[0], fromChild[1]}) if (fd >= 0) ::close(fd);
    };
    // Close-on-exec on every end: the child keeps only the two that are dup2'ed onto 0 and 1,
    // so it sees end of input as soon as the parent closes its write end.
    if (::pipe(fromChild) != 0 || (feedStdin && ::pipe(toChild) != 0)) {
        error = std::string("cannot create a pipe: ") + std::strerror(errno);
        closeAll();
        return false;
    }
    for (int fd : {toChild[0], toChild[1], fromChild[0], fromChild[1]}) {
        if (fd >= 0) ::fcntl(fd, F_SETFD, FD_CLOEXEC);
    }
#ifdef F_SETNOSIGPIPE
    // macOS sends the SIGPIPE of a failed write to the whole program, not to the thread that wrote (and blocks it):
    // a mapper that ends early would end the run. EPIPE says the same.
    if (feedStdin) ::fcntl(toChild[1], F_SETNOSIGPIPE, 1);
#endif
    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    if (feedStdin) posix_spawn_file_actions_adddup2(&fa, toChild[0], 0);
    else posix_spawn_file_actions_addopen(&fa, 0, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_adddup2(&fa, fromChild[1], 1);
    const char* argv[] = {"sh", "-c", command.c_str(), nullptr};
    pid_t pid = -1;
    const int rc = ::posix_spawn(&pid, "/bin/sh", &fa, nullptr, const_cast<char* const*>(argv), ::environ);
    posix_spawn_file_actions_destroy(&fa);
    if (rc != 0) {
        error = std::string("cannot start the mapper: ") + std::strerror(rc);
        closeAll();
        return false;
    }
    pid_ = pid;
    ::close(fromChild[1]);
    if (feedStdin) {
        ::close(toChild[0]);
        inFd_ = toChild[1];
    }
    out_ = ::fdopen(fromChild[0], "r");
    if (!out_) {
        error = "cannot read the mapper's output";
        ::close(fromChild[0]);
        std::string ignored;
        finish(ignored);
        return false;
    }
    return true;
}

void MapperStream::closeStdin() {
    if (inFd_ >= 0) { ::close(inFd_); inFd_ = -1; }
}

char* MapperStream::readLine() {
    if (!out_) return nullptr;
    return ::getline(&line_, &lineCap_, out_) > 0 ? line_ : nullptr;
}

bool MapperStream::finish(std::string& error) {
    closeStdin();
    if (out_) { std::fclose(out_); out_ = nullptr; }
    if (pid_ <= 0) { if (error.empty()) error = "the mapper was not started"; return false; }
    int status = 0;
    pid_t w;
    do { w = ::waitpid(static_cast<pid_t>(pid_), &status, 0); } while (w < 0 && errno == EINTR);
    pid_ = -1;
    if (w < 0) { error = "cannot wait for the mapper"; return false; }
    if (WIFEXITED(status) && WEXITSTATUS(status) == 0) return true;
    if (WIFEXITED(status)) {
        const int code = WEXITSTATUS(status);
        error = code == 127 ? "the mapper was not found" : "the mapper exited with status " + std::to_string(code);
    } else if (WIFSIGNALED(status)) {
        error = "the mapper was killed by signal " + std::to_string(WTERMSIG(status));
    } else {
        error = "the mapper failed";
    }
    return false;
}

MapPolishStats mapPolish(std::vector<std::string>& contigs, const MapPolishOptions& opt) {
    MapPolishStats st;
    st.mapper = mapperName(opt.mapper);
    const size_t libraries = opt.reads1.size() + opt.single.size() + opt.interleaved.size();
    if (opt.mapper == Mapper::None || contigs.empty() || libraries == 0) return st;

    util::Timer timer;
    // The same lesson the k-mer polisher learned, for the same reason: inside a
    // repeat the pileup is fed by several copies at once, and a simple majority
    // belongs to whichever copy is commonest rather than to the locus being
    // polished. Only near-unanimity distinguishes a real error from a copy that
    // outvoted its neighbour. Tunable for experiments.
    const double minFraction = env::real("TESSERACT_MAPPOLISH_FRACTION", opt.minFraction);
    const int minDepth = static_cast<int>(env::integer("TESSERACT_MAPPOLISH_DEPTH", opt.minDepth));
    // bowtie2 takes its mates as a comma-separated list, so a comma inside a
    // read path cannot be told from a separator no matter how it is quoted.
    if (opt.mapper == Mapper::Bowtie2) {
        for (const std::vector<std::string>* list : {&opt.reads1, &opt.reads2, &opt.single, &opt.interleaved}) {
            for (const std::string& p : *list) {
                if (p.find(',') != std::string::npos) {
                    st.error = "bowtie2 cannot take a read file whose path contains a comma: " + p;
                    return st;
                }
            }
        }
    }

    const std::string ref = opt.workDir + "/mappolish_ref.fasta";
    if (!writeFasta(ref, contigs)) {
        st.error = "cannot write " + ref;
        return st;
    }

    // Build the index and stream SAM back through a pipe: the alignment is
    // consumed a record at a time and never lands on disk.
    std::string cmd;
    const std::string qref = shellQuote(safePath(ref));
    const std::string t = std::to_string(opt.threads > 0 ? opt.threads : 1);
    std::string files;   // of the one library that bwa and minimap2 take
    for (const std::vector<std::string>* list : {&opt.reads1, &opt.reads2, &opt.single, &opt.interleaved}) {
        if (!list->empty()) files += " " + joinList(*list);
    }
    if (opt.mapper == Mapper::Bowtie2) {
        cmd = binary(opt.mapperDir, "bowtie2-build") + " --threads " + t + " -q " + qref + " " +
              qref + " >/dev/null 2>&1 && " + binary(opt.mapperDir, "bowtie2") +
              " -p " + t + " -x " + qref;
        if (!opt.reads1.empty()) cmd += " -1 " + joinList(opt.reads1) + " -2 " + joinList(opt.reads2);
        if (!opt.single.empty()) cmd += " -U " + joinList(opt.single);
        if (!opt.interleaved.empty()) cmd += " --interleaved " + joinList(opt.interleaved);
        // Local alignment keeps a read whose tail runs off a contig end, which
        // is exactly where the assembly is least certain.
        cmd += " --local --no-unal 2>/dev/null";
    } else if (opt.mapper == Mapper::Minimap2) {
        // Not reachable from --map-polish (parseMapper does not return it); here so that a
        // caller that sets the option directly gets minimap2 and not the bwa command line.
        cmd = binary(opt.mapperDir, "minimap2") + " -ax sr -t " + t + " " + qref + files;
        cmd += " 2>/dev/null";
    } else {
        cmd = binary(opt.mapperDir, "bwa") + " index " + qref + " >/dev/null 2>&1 && " +
              binary(opt.mapperDir, "bwa") + " mem -t " + t + (opt.interleaved.empty() ? " " : " -p ") + qref + files;
        cmd += " 2>/dev/null";
    }
    // bwa takes its mates as two file arguments rather than a comma list.
    if (opt.mapper == Mapper::BwaMem && libraries > 1) {
        st.error = "bwa polishing takes a single library";
        return st;
    }
    if (opt.mapper == Mapper::Minimap2 && libraries > 1) {
        st.error = "minimap2 polishing takes a single library";
        return st;
    }

    std::FILE* pipe = popen(cmd.c_str(), "r");
    if (!pipe) {
        st.error = std::string("cannot run ") + mapperName(opt.mapper);
        return st;
    }

    std::vector<std::vector<Column>> cols(contigs.size());
    for (size_t i = 0; i < contigs.size(); ++i) cols[i].resize(contigs[i].size());
    // Insertions are sparse, so they are kept per (contig, position, sequence)
    // rather than costing a slot at every base.
    std::unordered_map<uint64_t, std::unordered_map<std::string, uint32_t>> insertions;

    // getline rather than a fixed buffer: a SAM record longer than the buffer
    // was split, and its remainder parsed as a fresh alignment.
    char* buf = nullptr;
    size_t bufCap = 0;
    ssize_t lineLen = 0;
    while ((lineLen = getline(&buf, &bufCap, pipe)) > 0) {
        if (buf[0] == '@') continue;
        ++st.reads;

        // qname flag rname pos mapq cigar rnext pnext tlen seq qual.
        // All eleven are mandatory. A record with fewer is rejected rather than
        // parsed with empty strings standing in for what is missing.
        char* f[11] = {nullptr};
        int nf = 0;
        for (char* p = buf; p != nullptr && nf < 11;) {
            f[nf++] = p;
            char* tab = std::strchr(p, '\t');
            if (tab) { *tab = '\0'; p = tab + 1; }
            else {
                size_t L = std::strlen(p);
                while (L > 0 && (p[L - 1] == '\n' || p[L - 1] == '\r')) p[--L] = '\0';
                p = nullptr;
            }
        }
        if (nf < 11) { ++st.malformed; continue; }

        const int flag = std::atoi(f[1]);
        const char* rname = f[2];
        const long pos = std::atol(f[3]);     // 1-based
        const int mapq = std::atoi(f[4]);
        const char* cigar = f[5];
        const char* seq = f[9];
        const size_t seqLen = std::strlen(seq);

        if (flag & 0x4) continue;             // unmapped
        if (flag & 0x100 || flag & 0x800) continue;   // secondary or supplementary
        // A read that could sit in several places says nothing about which
        // base belongs here.
        if (mapq < 10) continue;
        if (rname[0] != 'c') continue;
        const size_t ci = static_cast<size_t>(std::atoll(rname + 1));
        if (ci >= contigs.size() || pos < 1) continue;
        ++st.alignedReads;

        // Validate the CIGAR before walking it. This single check is what makes
        // every seq[qpos] below in bounds: the loop that follows advances qpos
        // only through the same operators counted here, so if the total agrees
        // with SEQ it can never run off the end. The reference cursor alone is
        // not enough: I and S advance only the query, and the insertion case
        // copies what it reads straight into the contig.
        {
            uint64_t qlen = 0;
            bool wellFormed = true;
            for (const char* c = cigar; *c && wellFormed;) {
                if (*c < '0' || *c > '9') { wellFormed = false; break; }
                uint64_t len = 0;
                while (*c >= '0' && *c <= '9') {
                    len = len * 10 + static_cast<uint64_t>(*c++ - '0');
                    if (len > (1ull << 32)) { wellFormed = false; break; }
                }
                if (!wellFormed) break;
                if (!*c) { wellFormed = false; break; }   // length with no operator
                switch (*c++) {
                    case 'M': case 'I': case 'S': case '=': case 'X': qlen += len; break;
                    case 'D': case 'N': case 'H': case 'P': break;
                    default: wellFormed = false; break;
                }
            }
            if (!wellFormed || qlen != seqLen) { ++st.malformed; continue; }
        }

        size_t rpos = static_cast<size_t>(pos - 1);   // reference cursor
        size_t qpos = 0;                              // query cursor
        std::vector<Column>& col = cols[ci];

        for (const char* c = cigar; *c;) {
            long len = 0;
            while (*c >= '0' && *c <= '9') len = len * 10 + (*c++ - '0');
            const char op = *c++;
            switch (op) {
                case 'M': case '=': case 'X':
                    for (long i = 0; i < len && rpos < col.size(); ++i, ++rpos, ++qpos) {
                        const int b = codeOf(seq[qpos]);
                        if (b >= 0) ++col[rpos].base[b];
                        ++col[rpos].depth;
                    }
                    break;
                case 'D': case 'N':
                    for (long i = 0; i < len && rpos < col.size(); ++i, ++rpos) {
                        ++col[rpos].deletion;
                        ++col[rpos].depth;
                    }
                    break;
                case 'I': {
                    if (rpos > 0 && rpos <= col.size()) {
                        const uint64_t key = (static_cast<uint64_t>(ci) << 32) |
                                             static_cast<uint64_t>(rpos);
                        insertions[key][std::string(seq + qpos, static_cast<size_t>(len))] += 1;
                    }
                    qpos += static_cast<size_t>(len);
                    break;
                }
                case 'S': qpos += static_cast<size_t>(len); break;
                case 'H': case 'P': break;
                default: break;
            }
        }
    }
    std::free(buf);
    const int rc = pclose(pipe);
    // A mapper that aligns some reads and then dies -- out of memory, truncated
    // input, full disk -- leaves a partial pileup that is indistinguishable from
    // a complete one. Its stderr goes to /dev/null, so the exit status is the
    // only signal there is and is checked whether or not anything aligned.
    const bool mapperOk = rc != -1 && WIFEXITED(rc) && WEXITSTATUS(rc) == 0;
    if (!mapperOk || st.alignedReads == 0) {
        st.error = !mapperOk ? "mapper failed" : "no reads aligned";
        st.seconds = timer.elapsed();
        return st;
    }

    // ---- apply the pileup --------------------------------------------------
    // Rebuilt rather than edited in place, because insertions and deletions
    // change the coordinates of everything after them.
    unsigned long long depthSum = 0;
    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        const std::vector<Column>& col = cols[ci];
        std::string out;
        out.reserve(contigs[ci].size() + 64);

        for (size_t i = 0; i < contigs[ci].size(); ++i) {
            const Column& c = col[i];
            if (c.depth) { ++st.positions; depthSum += c.depth; }

            char keep = contigs[ci][i];
            if (static_cast<int>(c.depth) >= minDepth) {
                // Ns are what the gap filler could not close; the aligner may
                // still have placed reads across them, and any call there is
                // an improvement on nothing.
                int bestB = -1;
                uint32_t bestN = 0;
                for (int b = 0; b < 4; ++b) {
                    if (c.base[b] > bestN) { bestN = c.base[b]; bestB = b; }
                }
                const double frac = static_cast<double>(bestN) / static_cast<double>(c.depth);
                const double delFrac = static_cast<double>(c.deletion) / static_cast<double>(c.depth);

                if (delFrac >= minFraction) {
                    ++st.deletions;
                    continue;                      // the column is dropped
                }
                if (bestB >= 0 && frac >= minFraction) {
                    const char call = "ACGT"[bestB];
                    if (call != keep) {
                        ++st.substitutions;
                        keep = call;
                    }
                }
            }
            out.push_back(keep);

            const uint64_t key = (static_cast<uint64_t>(ci) << 32) | static_cast<uint64_t>(i + 1);
            auto it = insertions.find(key);
            if (it != insertions.end() && static_cast<int>(c.depth) >= minDepth) {
                const std::string* bestSeq = nullptr;
                uint32_t bestCount = 0;
                for (const auto& kv : it->second) {
                    if (kv.second > bestCount) { bestCount = kv.second; bestSeq = &kv.first; }
                }
                if (bestSeq &&
                    static_cast<double>(bestCount) >= minFraction * static_cast<double>(c.depth)) {
                    out += *bestSeq;
                    ++st.insertions;
                }
            }
        }
        contigs[ci].swap(out);
    }

    st.meanDepth = st.positions ? static_cast<double>(depthSum) / static_cast<double>(st.positions) : 0;
    st.seconds = timer.elapsed();
    st.ran = true;

    if (opt.verbose) {
        std::fprintf(stderr,
                     "      %s: %s reads aligned, mean depth %.1fx, "
                     "%zu substitutions %zu insertions %zu deletions, %.1fs\n",
                     mapperName(opt.mapper),
                     util::commify(static_cast<long long>(st.alignedReads)).c_str(),
                     st.meanDepth, st.substitutions, st.insertions, st.deletions, st.seconds);
    }
    return st;
}

}  // namespace ts
