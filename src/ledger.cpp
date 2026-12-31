#include "ledger.h"

#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <tuple>
#include <cstdio>
#include <mutex>
#include <utility>
#include <vector>

#include <sys/stat.h>

#include "envflags.h"
#include "v18_flags.h"

namespace ts {
namespace ledger {

namespace detail {
std::atomic<bool> gOn{false};
std::atomic<int> gSuspend{0};
}  // namespace detail

namespace {

constexpr const char* kHeader =
    "seq\ttype\tk\tround\trule\tnode\tlen_bp\tcov\tcompetitor_cov\tratio\tlocal_expected_depth\t"
    "in_deg\tout_deg\tkind\tfrom_node\tfrom_end\tto_node\tto_end\tpairs_from\tpairs_to\t"
    "best_rival\trival_pairs\tthread_reads\tper_source_split\tdecision\treason\tobj_key";

// Everything below is guarded by gMu, except detail::gOn (read without it on the fast path).
std::mutex gMu;
std::FILE* gFile = nullptr;
std::string gPath;
std::size_t gRows = 0;
bool gWriteFailed = false;
std::vector<JoinRecord> gJoins;      // the join rows of this run, for joinRecords()
std::size_t gJoinsDropped = 0;
// graph-3: bounded default. Every graph decision is counted in decisions.summary.tsv; only the
// informative ones are written as rows (TESSERACT_LEDGER_MODE=full writes all of them).
struct GroupKey {
    int k, round;
    std::string rule, decision, reason;
    bool operator<(const GroupKey& o) const {
        return std::tie(k, round, rule, decision, reason) < std::tie(o.k, o.round, o.rule, o.decision, o.reason);
    }
};
struct GroupCount { std::size_t seen = 0, written = 0; };
std::map<GroupKey, GroupCount> gGroups;
std::size_t gGraphRowsWritten = 0;
bool gTruncated = false;
bool gFullMode = false;
std::size_t gMaxGraphRows = 250000;
std::size_t gDmRowsWritten = 0;       // decision-matrix rows have their own counter and cap
bool gDmTruncated = false;
std::size_t gMaxDmRows = 250000;
// Every decision by rule and decision word, for the histogram of the close line.
std::map<std::string, std::map<std::string, std::size_t>> gHist;
long long gGzipBytes = 0;
Closed gClosed;

void field(std::string& row, std::string_view text) {
    row += '\t';
    if (text.empty()) { row += '.'; return; }
    for (char c : text) row += (c == '\t' || c == '\n' || c == '\r') ? ' ' : c;
}

void field(std::string& row, double v) {
    row += '\t';
    if (!std::isfinite(v) || v < 0.0) { row += '.'; return; }
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.6g", v);
    row += buf;
}

void field(std::string& row, long long v) {
    row += '\t';
    if (v < 0) { row += '.'; return; }
    row += std::to_string(v);
}

void field(std::string& row, int v) { field(row, static_cast<long long>(v)); }

void fieldKey(std::string& row, std::uint64_t v) {
    row += '\t';
    if (v == 0) { row += '.'; return; }
    row += std::to_string(v);
}

void blanks(std::string& row, int n) {
    for (int i = 0; i < n; ++i) row += "\t.";
}

// `row` starts with the tab that follows the sequence number. `join`, when given, is kept in
// memory with the sequence number the row gets.
void write(const std::string& row, JoinRecord* join = nullptr) {
    std::lock_guard<std::mutex> lock(gMu);
    if (!gFile) return;   // closed between the caller's enabled() test and here
    ++gRows;
    if (join) {
        if (gJoins.size() < kMaxJoinRecords) {
            join->seq = gRows;
            gJoins.push_back(std::move(*join));
        } else {
            ++gJoinsDropped;
        }
    }
    if (std::fprintf(gFile, "%zu", gRows) < 0 ||
        std::fwrite(row.data(), 1, row.size(), gFile) != row.size() ||
        std::fputc('\n', gFile) == EOF) {
        gWriteFailed = true;
    }
}


// "rule=decision:n,decision:n ..." for the busiest rules, then "+N more".
std::string histogramLine() {
    std::vector<std::pair<std::size_t, const std::pair<const std::string, std::map<std::string, std::size_t>>*>> byTotal;
    for (const auto& kv : gHist) {
        std::size_t t = 0;
        for (const auto& d : kv.second) t += d.second;
        byTotal.emplace_back(t, &kv);
    }
    std::stable_sort(byTotal.begin(), byTotal.end(),
                     [](const auto& a, const auto& b) { return a.first > b.first; });
    constexpr std::size_t kShown = 12;
    std::string out;
    for (std::size_t i = 0; i < byTotal.size() && i < kShown; ++i) {
        if (i) out += ' ';
        out += byTotal[i].second->first + '=';
        bool first = true;
        for (const auto& d : byTotal[i].second->second) {
            if (!first) out += ',';
            first = false;
            out += d.first + ':' + std::to_string(d.second);
        }
    }
    if (byTotal.size() > kShown) out += " +" + std::to_string(byTotal.size() - kShown) + " more";
    return out;
}

// Replaces `plain` by `plain`.gz. False (and the plain file kept) on any failure.
bool gzipFileImpl(const std::string& plain) {
    const std::string gz = plain + ".gz";
    std::FILE* in = std::fopen(plain.c_str(), "rb");
    if (!in) return false;
    gzFile out = gzopen(gz.c_str(), "wb6");
    if (!out) { std::fclose(in); return false; }
    std::vector<char> buf(1 << 16);
    bool ok = true;
    for (;;) {
        const std::size_t n = std::fread(buf.data(), 1, buf.size(), in);
        if (n > 0 && gzwrite(out, buf.data(), static_cast<unsigned>(n)) != static_cast<int>(n)) { ok = false; break; }
        if (n < buf.size()) { ok = !std::ferror(in) && ok; break; }
    }
    std::fclose(in);
    if (gzclose(out) != Z_OK) ok = false;
    if (!ok) { std::remove(gz.c_str()); return false; }
    std::remove(plain.c_str());
    return true;
}

std::size_t fileSize(const std::string& p) {
    struct stat st;
    return ::stat(p.c_str(), &st) == 0 ? static_cast<std::size_t>(st.st_size) : 0;
}

constexpr std::uint64_t kMix = 0x9E3779B97F4A7C15ull;
std::uint64_t mix64(std::uint64_t x) {
    x += kMix;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
    return x ^ (x >> 31);
}
char complement(char c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
        case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
        default: return c;
    }
}
std::uint64_t finish(std::uint64_t a, std::uint64_t b, std::uint64_t tag) {
    if (a > b) std::swap(a, b);
    const std::uint64_t h = mix64(mix64(mix64(a) ^ b) ^ tag);
    return h ? h : 1;
}

}  // namespace

namespace key {

std::uint64_t kmer(std::string_view s) {
    // FNV-1a of the smaller of s and its reverse complement, compared without building either.
    const std::size_t n = s.size();
    int cmp = 0;
    for (std::size_t i = 0; i < n && cmp == 0; ++i) {
        const char f = s[i], r = complement(s[n - 1 - i]);
        if (f != r) cmp = f < r ? -1 : 1;
    }
    std::uint64_t h = 1469598103934665603ull;
    for (std::size_t i = 0; i < n; ++i) {
        const char c = cmp <= 0 ? s[i] : complement(s[n - 1 - i]);
        h = (h ^ static_cast<unsigned char>(c)) * 1099511628211ull;
    }
    return h;
}

std::string_view endKmer(std::string_view seq, int k, int end) {
    const std::size_t kk = k > 0 ? static_cast<std::size_t>(k) : seq.size();
    if (seq.size() <= kk) return seq;
    return end == 0 ? seq.substr(0, kk) : seq.substr(seq.size() - kk);
}

std::uint64_t unitig(std::string_view seq, int k) {
    return finish(kmer(endKmer(seq, k, 0)), kmer(endKmer(seq, k, 1)),
                  0x756e69ull + static_cast<std::uint64_t>(k) * 0x10001ull);
}

std::uint64_t join(std::string_view fromSeq, int fromEnd, std::string_view toSeq, int toEnd, int k) {
    return finish(kmer(endKmer(fromSeq, k, fromEnd)), kmer(endKmer(toSeq, k, toEnd)),
                  0x6a6f696eull + static_cast<std::uint64_t>(k) * 0x10001ull);
}

std::uint64_t flanks(std::string_view left, std::string_view right, int k) {
    return finish(kmer(left), kmer(right), 0x676170ull + static_cast<std::uint64_t>(k) * 0x10001ull);
}

}  // namespace key


bool compress(const std::string& path) { return gzipFileImpl(path); }

const char* header() { return kHeader; }

bool open(const std::string& outDir, std::string* error) {
    close();
    if (error) error->clear();
    if (!v18::hooks().ledger) return false;

    std::lock_guard<std::mutex> lock(gMu);
    const std::string p = outDir + "/decisions.tsv";
    std::FILE* f = std::fopen(p.c_str(), "wb");
    if (!f) {
        const std::string why = "cannot write " + p + " (TESSERACT_LEDGER=1): the decision ledger is off";
        std::fprintf(stderr, "warning: %s\n", why.c_str());
        if (error) *error = why;
        return false;
    }
    std::setvbuf(f, nullptr, _IOFBF, 1 << 20);
    gFile = f;
    gPath = p;
    gRows = 0;
    gJoins.clear();
    gJoinsDropped = 0;
    gGroups.clear();
    gHist.clear();
    gGraphRowsWritten = 0;
    gDmRowsWritten = 0;
    gDmTruncated = false;
    gTruncated = false;
    // an earlier run's compressed ledger or summary must not be mistaken for this run's
    std::remove((outDir + "/decisions.tsv.gz").c_str());
    std::remove((outDir + "/decisions.summary.tsv").c_str());
    gGzipBytes = v18::ledgerFlags().gzipBytes;
    {
        const char* m = env::text("TESSERACT_LEDGER_MODE");
        gFullMode = m && std::strcmp(m, "full") == 0;
        gMaxGraphRows = static_cast<std::size_t>(env::integer("TESSERACT_LEDGER_MAX_ROWS", 250000));
        gMaxDmRows = static_cast<std::size_t>(env::integer("TESSERACT_LEDGER_MAX_DM_ROWS", 250000));
    }
    gWriteFailed = std::fprintf(f, "%s\n", kHeader) < 0;
    detail::gOn.store(true, std::memory_order_relaxed);
    return true;
}

namespace detail {

void graphRow(int k, int round, std::string_view rule, long long nodeId, long long lenBp,
              double cov, double competitorCov, double ratio, double localExpectedDepth,
              int inDeg, int outDeg, std::string_view decision, std::string_view reason,
              std::uint64_t objKey) {
    {
        std::lock_guard<std::mutex> lock(gMu);
        if (!gFile) return;
        ++gHist[std::string(rule)][std::string(decision)];
        // A decision-matrix row's reason is unique to its object (cell, features, obj_key): grouped by it, the
        // summary would have one line per object. Its group is (k, round, rule = dm:<cell>, decision).
        const bool dmGroup = rule.size() > 3 && rule.compare(0, 3, "dm:") == 0;
        GroupCount& gc = gGroups[GroupKey{k, round, std::string(rule), std::string(decision), dmGroup ? std::string() : std::string(reason)}];
        ++gc.seen;
        bool dmCounted = false;
        if (!gFullMode) {
            // Keep every non-removal, every removal with a ratio of at least 0.1 (about half a
            // rule's threshold), the long and the deep ones, and a deterministic 1 in 128 of the
            // rest, removals without a ratio (isolated) included. On E. coli library 2 the earlier
            // "ratio >= 0.05 or none" kept ~440k of 2.16M rows, hit the cap at k=99 and lost
            // every row of the last rungs; this keeps ~135k and all rungs.
            // Decision-matrix rows ("dm:<cell>") follow the engine's own TESSERACT_DM_LEDGER policy
            // (full / sample, marked in the reason for dm_fit): they are never subsampled here.
            const bool dmRow = rule.size() > 3 && rule.compare(0, 3, "dm:") == 0;
            bool keep = dmRow || decision != "remove" || ratio >= 0.1 || lenBp >= 1000 ||
                        (localExpectedDepth > 0 && cov >= 0.5 * localExpectedDepth);
            if (!keep) {
                std::size_t h = std::hash<std::string_view>()(rule) * 1000003u ^ static_cast<std::size_t>(lenBp) * 7919u ^
                                static_cast<std::size_t>(cov * 64.0) * 104729u ^ static_cast<std::size_t>(nodeId);
                keep = (h >> 7) % 128 == 0;
            }
            if (!keep) return;
            if (dmRow) {
                // decision-matrix rows are counted against their own cap, so they cannot crowd out the graph rows
                if (gDmRowsWritten >= gMaxDmRows) { gDmTruncated = true; return; }
                ++gDmRowsWritten;
                ++gc.written;
                dmCounted = true;
            } else if (gGraphRowsWritten >= gMaxGraphRows) {
                if (!gTruncated) {
                    gTruncated = true;
                    // the note row is written below, outside the lock
                }
                return;
            }
        }
        if (!dmCounted) {
            ++gGraphRowsWritten;
            ++gc.written;
        }
    }
    std::string row;
    row.reserve(160);
    row += "\tgraph";
    field(row, k);
    field(row, round);
    field(row, rule);
    field(row, nodeId);
    field(row, lenBp);
    field(row, cov);
    field(row, competitorCov);
    field(row, ratio);
    field(row, localExpectedDepth);
    field(row, inDeg);
    field(row, outDeg);
    blanks(row, 11);   // kind .. per_source_split
    field(row, decision);
    field(row, reason);
    fieldKey(row, objKey);
    write(row);
}

void joinRow(int k, std::string_view kind, long long fromNode, int fromEnd, long long toNode,
             int toEnd, double pairsFrom, double pairsTo, long long bestRival, double rivalPairs,
             long long threadReads, std::string_view perSourceSplit, std::string_view decision,
             std::string_view reason, std::uint64_t objKey) {
    {
        std::lock_guard<std::mutex> lock(gMu);
        if (gFile) ++gHist["join/" + std::string(kind)][std::string(decision)];
    }
    std::string row;
    row.reserve(160 + perSourceSplit.size());
    row += "\tjoin";
    field(row, k);
    blanks(row, 10);   // round .. out_deg
    field(row, kind);
    field(row, fromNode);
    field(row, fromEnd);
    field(row, toNode);
    field(row, toEnd);
    field(row, pairsFrom);
    field(row, pairsTo);
    field(row, bestRival);
    field(row, rivalPairs);
    field(row, threadReads);
    field(row, perSourceSplit);
    field(row, decision);
    field(row, reason);
    fieldKey(row, objKey);
    JoinRecord rec;
    rec.k = k;
    rec.kind = std::string(kind);
    rec.fromNode = fromNode;
    rec.fromEnd = fromEnd;
    rec.toNode = toNode;
    rec.toEnd = toEnd;
    rec.pairsFrom = pairsFrom;
    rec.pairsTo = pairsTo;
    rec.bestRival = bestRival;
    rec.rivalPairs = rivalPairs;
    rec.threadReads = threadReads;
    rec.perSourceSplit = std::string(perSourceSplit);
    rec.decision = std::string(decision);
    rec.reason = std::string(reason);
    write(row, &rec);
}

void noteRow(std::string_view key, std::string_view value) {
    std::string row;
    row.reserve(64 + key.size() + value.size());
    row += "\tnote";
    blanks(row, 2);    // k, round
    field(row, key);   // rule
    blanks(row, 20);   // node .. decision
    field(row, value); // reason
    blanks(row, 1);    // obj_key
    write(row);
}

}  // namespace detail

std::size_t rows() {
    std::lock_guard<std::mutex> lock(gMu);
    return gFile ? gRows : 0;
}

std::vector<JoinRecord> joinRecords() {
    std::lock_guard<std::mutex> lock(gMu);
    return gFile ? gJoins : std::vector<JoinRecord>();
}

std::size_t joinRecordsDropped() {
    std::lock_guard<std::mutex> lock(gMu);
    return gFile ? gJoinsDropped : 0;
}

std::string path() {
    std::lock_guard<std::mutex> lock(gMu);
    return gFile ? gPath : std::string();
}

void flush() {
    std::lock_guard<std::mutex> lock(gMu);
    if (gFile && std::fflush(gFile) != 0) gWriteFailed = true;
}

std::size_t close() {
    std::lock_guard<std::mutex> lock(gMu);
    detail::gOn.store(false, std::memory_order_relaxed);
    if (!gFile) return 0;
    const std::size_t n = gRows;
    if (gTruncated && gFile) {
        std::fprintf(gFile, "%zu\tnote\t.\t.\ttruncated\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\tgraph rows past %zu not written; see decisions.summary.tsv\t.\n",
                     gRows + 1, gMaxGraphRows);
    }
    if (gDmTruncated && gFile) {
        // 27 columns like every row (reason, then an empty obj_key); numbered after the graph note when that was written
        std::fprintf(gFile, "%zu\tnote\t.\t.\ttruncated_dm\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\tdm rows past %zu not written (TESSERACT_LEDGER_MAX_DM_ROWS)\t.\n",
                     gRows + (gTruncated ? 2 : 1), gMaxDmRows);
    }
    if (std::fclose(gFile) != 0) gWriteFailed = true;
    Closed c;
    if (gWriteFailed) c.unwritten = gPath;
    {
        const std::string sp = gPath.substr(0, gPath.rfind('/') == std::string::npos ? 0 : gPath.rfind('/') + 1) +
                               "decisions.summary.tsv";
        std::FILE* sf = std::fopen(sp.c_str(), "wb");
        bool fine = sf != nullptr;
        if (sf) {
            fine = std::fprintf(sf, "k\tround\trule\tdecision\treason\tn_decisions\tn_rows_written\n") > 0;
            for (const auto& kv : gGroups)
                fine = std::fprintf(sf, "%d\t%d\t%s\t%s\t%s\t%zu\t%zu\n", kv.first.k, kv.first.round,
                                    kv.first.rule.c_str(), kv.first.decision.c_str(), kv.first.reason.c_str(),
                                    kv.second.seen, kv.second.written) > 0 && fine;
            fine = std::fclose(sf) == 0 && fine;
        }
        if (!fine && c.unwritten.empty()) c.unwritten = sp;
    }
    gGroups.clear();
    if (gWriteFailed) {
        std::fprintf(stderr, "warning: write failed on %s: the decision ledger is incomplete\n",
                     gPath.c_str());
    }
    c.rows = n;
    c.path = gPath;
    c.bytes = fileSize(gPath);
    c.histogram = histogramLine();
    if (gGzipBytes > 0 && !gWriteFailed && c.bytes > static_cast<std::size_t>(gGzipBytes)) {
        if (compress(gPath)) {
            c.path = gPath + ".gz";
            c.gzipped = true;
            c.bytes = fileSize(c.path);
        } else {
            std::fprintf(stderr, "warning: could not compress %s; the plain file is kept\n", gPath.c_str());
        }
    }
    gClosed = std::move(c);
    gHist.clear();
    gFile = nullptr;
    gPath.clear();
    gRows = 0;
    gWriteFailed = false;
    gJoins.clear();
    gJoins.shrink_to_fit();
    gJoinsDropped = 0;
    return n;
}

const Closed& lastClosed() { return gClosed; }

}  // namespace ledger
}  // namespace ts
