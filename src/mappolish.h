// Polishing contigs against a full read alignment.
//
// The assembler's own polisher works from the k-mer spectrum, which is blind
// in exactly one place: where a base is wrong in a way that is *consistent*
// across the reads covering it, the wrong k-mers are themselves solid. A real
// aligner places each read against the finished contig, including reads the
// graph never resolved cleanly, and the resulting pileup is independent
// evidence about every position.
//
// The mapper is chosen by the caller because bowtie2 and bwa-mem do not fail
// the same way. bowtie2 is end-to-end by default and conservative about
// gapped alignments; bwa-mem soft-clips and finds indels more readily but
// scatters multi-mapping reads differently. Which is better for polishing is
// an empirical question about this data, not a matter of preference, so both
// are supported and measured.
#pragma once

#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

namespace ts {

// Minimap2 (v1.8) is the evaluation module's mapper (src/evaluate.h). parseMapper below, which
// reads --map-polish, does not return it: the polishing choices are unchanged.
enum class Mapper { None, Bowtie2, BwaMem, Minimap2 };

const char* mapperName(Mapper m);
bool parseMapper(const std::string& s, Mapper& out);

// ---- v1.8: a mapper's SAM as a stream (used by the evaluation's read audit) -----------------
//
// The same pattern as mapPolish below -- the mapper is a child process and its SAM is consumed
// a record at a time, never written to disk -- made reusable, with two additions: the reads can
// be written to the mapper's standard input (so a caller can hand it a sample of the read pairs
// instead of whole files), and minimap2 is a supported mapper.

// Which mapper a program path or bare name refers to, judged by its file name: "minimap2",
// "bwa" (also "bwa-mem", "bwa-mem2") or "bowtie2". Mapper::None when it is none of them.
Mapper mapperOfProgram(const std::string& program);

// The shell command that indexes `refFasta` if the mapper needs it, maps the reads it is given
// on standard input (FASTQ; mates adjacent and named alike when `interleavedPairs`) and writes
// SAM to standard output. The mapper's own messages go to `stderrPath` ("" = /dev/null).
// Supplementary alignments are soft-clipped (-Y) so that a clipped read keeps its bases, and
// minimap2 reports no secondary alignments. Returns "" for a mapper that cannot read pairs from
// a stream this way (bowtie2, none).
std::string mapperStreamCommand(Mapper mapper, const std::string& program, const std::string& refFasta,
                                int threads, bool interleavedPairs, const std::string& stderrPath);

// One alignment line of a SAM stream. The pointers refer to the line buffer that was parsed and
// are valid until that buffer is reused.
struct SamRecord {
    const char* qname = nullptr;
    int flag = 0;
    const char* rname = nullptr;
    long pos = 0;            // 1-based leftmost aligned reference base
    int mapq = 0;
    const char* cigar = nullptr;
    const char* rnext = nullptr;
    long pnext = 0;
    long tlen = 0;
    const char* seq = nullptr;
    const char* qual = nullptr;
    size_t seqLen = 0;
};
enum class SamLineKind { Header, Record, Malformed };
// Splits one SAM line in place (tabs become terminators, the line break is removed). A header
// line (@...) and a line with fewer than the eleven mandatory fields are told apart from a
// record; a record's CIGAR is NOT validated here.
SamLineKind parseSamLine(char* line, SamRecord& out);
// The check mapPolish applies before it walks a CIGAR: every operator known, every length
// present, and the query-consuming lengths summing to `seqLen`. With it true, walking the CIGAR
// never reads past SEQ.
bool samCigarConsistent(const char* cigar, size_t seqLen);

// A child process `sh -c <command>` whose standard output is read line by line and whose
// standard input is, optionally, a pipe the caller writes to (from another thread: the child
// may stop reading its input until its output is consumed).
class MapperStream {
public:
    MapperStream() = default;
    ~MapperStream();
    MapperStream(const MapperStream&) = delete;
    MapperStream& operator=(const MapperStream&) = delete;

    // Starts the command. False with a reason when the pipes or the process cannot be created.
    bool start(const std::string& command, bool feedStdin, std::string& error);
    // The write end of the child's standard input, -1 when not fed or already closed.
    int stdinFd() const { return inFd_; }
    // Closes the write end: the child sees end of input. Safe to call twice.
    void closeStdin();
    // The next line of the child's output, with getline's contract (the buffer is reused);
    // nullptr at end of output.
    char* readLine();
    // Closes both ends and waits for the child. True when it exited with status 0; otherwise
    // `error` says how it ended. Safe to call when start() failed (returns false).
    bool finish(std::string& error);

private:
    int inFd_ = -1;
    std::FILE* out_ = nullptr;
    long pid_ = -1;
    char* line_ = nullptr;
    size_t lineCap_ = 0;
};

struct MapPolishStats {
    bool ran = false;
    std::string mapper;
    size_t reads = 0;             // alignment records consumed
    size_t alignedReads = 0;
    size_t malformed = 0;         // records rejected as unparseable
    size_t positions = 0;         // contig bases covered at all
    size_t substitutions = 0;
    size_t deletions = 0;
    size_t insertions = 0;
    double meanDepth = 0;
    double seconds = 0;
    std::string error;            // non-empty if the pass could not run
};

struct MapPolishOptions {
    Mapper mapper = Mapper::None;
    std::string mapperDir;        // where to find the binaries, if not on PATH
    std::string workDir;          // scratch for the index and temporary FASTA
    std::vector<std::string> reads1, reads2;        // files of mates: reads2[i] belongs to reads1[i]
    std::vector<std::string> single, interleaved;   // files of single reads, and of pairs in one file
    int threads = 1;
    // A base is rewritten only when the pileup is both deep enough to mean
    // something and lopsided enough to be unambiguous. These defaults are
    // measured, not chosen: on one public library a 0.70 threshold took mismatches
    // per 100 kbp from 0.08 to 0.36, and 0.90 to 0.32, because inside a repeat
    // the pileup is fed by several copies at once and a majority belongs to
    // whichever copy is commonest. Only at 0.99 does the pass stop doing harm.
    int minDepth = 10;
    double minFraction = 0.99;
    bool verbose = true;
};

// Rewrites `contigs` in place. Never touches a position the alignment does not
// cover, so a failure to map leaves the assembly exactly as it was.
MapPolishStats mapPolish(std::vector<std::string>& contigs, const MapPolishOptions& opt);

}  // namespace ts
