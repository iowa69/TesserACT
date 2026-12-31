#include <map>
#include <set>
#include "assembler.h"
#include "thin_cores.h"
#include "last_links.h"
#include "late_steps.h"
#include "thin_places.h"
#include "depth_flow.h"
#include "defaults.h"
#include "polish_quality.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <functional>
#include <memory>
#include <ctime>
#include <system_error>
#include <thread>
#include <cstring>
#include <unordered_map>
#include <utility>

#include "carry_gate.h"
#include "evidence_stage.h"
#include "link_shown.h"
#include "correct.h"
#include "last_witness.h"
#include "letter_rates.h"
#include "memory_plan.h"
#include "reads_place.h"
#include "deep_norm.h"
#include "deep_own.h"
#include "dev_fork_batch.h"
#include "emit_fixflags.h"
#include "emit_post.h"
#include "dropout_bridge.h"
#include "texts_away.h"
#include "tip_overlap.h"
#include "counter.h"
#include "cut_at_n.h"
#include "ec_fit.h"
#include "end_stage.h"
#include "evidence_stage.h"
#include "envflags.h"
#include "error_pieces.h"
#include "fill_check.h"
#include "evaluate.h"
#include "gapfill.h"
#include "gapfill_copy.h"
#include "gapfill_thread.h"
#include "gap_evidence.h"
#include "gap_posterior.h"
#include "gene_veto.h"
#include "gene_witness.h"
#include "mappolish.h"
#include "om2_clonal.h"
#include "om2_close.h"
#include "om2_output.h"
#include "organism_join.h"
#include "om2_ledger.h"
#include "p2_emit.h"
#include "p2_emitb.h"
#include "one_place.h"
#include "own_copy.h"
#include "certain_ends.h"
#include "pairends.h"
#include "replicon.h"
#include "core_wiring.h"
#include "shared_flow.h"
#include "gfa.h"
#include "graph_fix_flags.h"
#include "dm_audit.h"
#include "ledger.h"
#include "polish.h"
#include "polish_locus.h"
#include "rule_count.h"
#include "short_pieces.h"
#include "thin_organism.h"
#include "base_certainty.h"
#include "copy_bases.h"
#include "resolve.h"
#include "route_knots.h"
#include "run_state.h"
#include "selfcal.h"
#include "tandem_cert.h"
#include "read_coverage.h"
#include "report_graph.h"
#include "report_graph_view.h"
#include "util.h"
#include "weak_letters.h"
#include "v18_flags.h"
#include "version.h"
#include "wiring_dump.h"
#include "word_places.h"
#include "written_letters.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"
#include "program.h"

namespace ts {



const char* runModeName(RunMode m) {
    switch (m) {
        case RunMode::Fast:       return "fast";
        case RunMode::Standard:   return "standard";
        case RunMode::Careful:    return "careful";
        case RunMode::Aggressive: return "aggressive";
        case RunMode::Conservative: return "conservative";
        case RunMode::Bold:       return "bold";
    }
    return "standard";
}

bool parseRunMode(const std::string& s, RunMode& out) {
    if (s == "fast")       { out = RunMode::Fast; return true; }
    if (s == "standard" || s == "normal") { out = RunMode::Standard; return true; }
    if (s == "conservative") { out = RunMode::Conservative; return true; }
    if (s == "bold")       { out = RunMode::Bold; return true; }
    if (s == "careful")    { out = RunMode::Careful; return true; }
    if (s == "aggressive") { out = RunMode::Aggressive; return true; }
    return false;
}

void AssemblyOptions::applyMode() {
    switch (mode) {
        case RunMode::Fast:
            if (!userSetRounds) simplifyRounds = 6;
            if (!userSetMinLink) minLinkSupport = 3;
            if (!userSetTie) tieRatio = 1.3;
            if (!userSetPolishPasses) polishPasses = 0;
            break;
        case RunMode::Standard:
        case RunMode::Conservative:   // what these two change stands in rules.cpp and is set before the options are read
        case RunMode::Bold:
            break;
        case RunMode::Careful:
            // More simplification passes and stricter joins: fewer but better
            // supported decisions, at the cost of some contiguity.
            if (!userSetRounds) simplifyRounds = 24;
            if (!userSetMinLink) minLinkSupport = 3;
            if (!userSetLinkPerX) linkSupportPerX = 0.14;
            if (!userSetTie) tieRatio = 1.4;
            if (!userSetPolishPasses) polishPasses = 2;
            break;
        case RunMode::Aggressive:
            // Collapse diverged repeat copies and accept narrower wins: maximum
            // contiguity, with a real risk of a misassembly.
            if (!userSetBubble) bubbleCoverageLimit = 10.0;
            if (!userSetTie) tieRatio = 1.05;
            if (!userSetMinLink) minLinkSupport = 2;
            if (!userSetLinkPerX) linkSupportPerX = 0.05;
            if (!userSetRounds) simplifyRounds = 16;
            break;
    }
    if (polishPasses <= 0) polish = false;
}

// For one genome; --meta asks reads_place.h. Keeps the reads of these libraries in memory for the steps that go through them again and again, where there is room beside these steps; else
// their files are read again each time, which changes nothing but the time. total: memory of the machine, half of which may be used; 0 = only
// what the run has needed before.
static void keepReads(std::vector<certainty::Library>& of, double letters, double single, const SequenceStore& reads, long long total, const char* steps) {
    const double n = static_cast<double>(reads.size()), bases = static_cast<double>(reads.totalBases()), GB = 1073741824.0;
    const long long now = util::currentMemoryBytes(), free = util::freeMemoryBytes();
    const size_t room = memplan::plain::roomForReads(letters, n, bases, now, util::peakMemoryBytes(), total, free, single);
    certainty::hold(of, room);
    size_t held = 0;
    for (const certainty::Library& f : of) if (f.held) held += f.held->bytes();
    std::fprintf(stderr, "[memory] reads kept for %s: %.1f MB%s (in use %.2f GB, free %.2f GB%s, the steps need %.2f GB, room for reads %.2f GB)\n", steps, static_cast<double>(held) / 1048576.0,
                 held ? "" : "; their files are read again for each of them", static_cast<double>(now) / GB, static_cast<double>(free) / GB, free > 0 ? "" : " = unknown",
                 memplan::plain::lastSteps(letters, n, bases, single) / GB, static_cast<double>(room) / GB);
}

// For --meta: the contigs as they are before the last steps, which can take hours, with the letters in doubt as contigs.fasta would show them. Written piece by piece, for they are
// large. Whatever ends the run in these steps, no memory, the system or a power cut, this file stays (contigs.first_layer.fasta).
static void keepContigs(const std::string& path, const std::vector<EmitPiece>& pieces, const std::vector<std::string>& judged, const std::vector<certainty::Site>& uncertain,
                        const std::function<double(const EmitPiece&)>& depth) {
    const std::string half = path + ".tmp";
    std::FILE* const f = std::fopen(half.c_str(), "wb");
    bool good = f != nullptr;
    size_t n = 0;
    std::string text;
    for (const EmitPiece& p : pieces) {
        if (!good) break;
        if (p.drop) continue;
        text = p.seq;
        if (!uncertain.empty()) certainty::applyMask(text, "", judged, uncertain, p.scaffold, p.objBegin + p.cutFrontSeq.size(), nullptr, certainty::fileLetters());
        const std::string tag = p2::writtenTag(p2::dropCircular(p.tag));
        std::fprintf(f, ">NODE_%zu_length_%zu_cov_%.4f%s\n", ++n, text.size(), depth(p), tag.c_str());
        for (size_t at = 0; at < text.size(); at += 80) { std::fwrite(text.data() + at, 1, std::min<size_t>(80, text.size() - at), f); std::fputc('\n', f); }
        good = !std::ferror(f);
    }
    if (f && std::fclose(f) != 0) good = false;
    if (good && std::rename(half.c_str(), path.c_str()) == 0) {
        util::saved(path);
        std::fprintf(stderr, "[memory] the contigs before the last steps are in %s until contigs.fasta is written\n", path.c_str());
        return;
    }
    std::fprintf(stderr, "[memory] WARNING: the contigs before the last steps are not on disk: %s\n", std::strerror(errno));
    std::remove(half.c_str());
}

Assembler::Assembler(AssemblyOptions opt) : opt_(std::move(opt)) {
    if (opt_.threads <= 0) {
        unsigned hc = std::thread::hardware_concurrency();
        opt_.threads = hc ? static_cast<int>(hc) : 4;
    }
    opt_.applyMode();
    memoryAsked_ = opt_.maxMemoryBytes > 0;
    util::allowMemory(opt_.maxMemoryBytes);
    util::keepToRoom(memplan::lean());
    if (!memoryAsked_) {
        // Leave headroom for the graph and the read store, which live alongside
        // the counting tables.
        const long long total = util::totalMemoryBytes();
        opt_.maxMemoryBytes = total > 0 ? static_cast<long long>(total * 0.8) : 0;
    }
}

// What the steps on finished sequences of so many letters have before them.
memplan::Late Assembler::lateSample_(double letters) const {
    return memplan::late(letters, static_cast<double>(reads_.size()), static_cast<double>(reads_.totalBases()), seenThrice_, opt_.threads);
}

bool Assembler::foretellMemory_(const CountingStats& counted, std::string& error) {
    memplan::Sample s;
    s.reads = static_cast<double>(reads_.size());
    s.bases = static_cast<double>(reads_.totalBases());
    const double originals = static_cast<double>(reads_.originalQualityBytes());
    s.store = 0.5 * s.bases + 8 * s.reads + (reads_.originalsHidden() ? 0 : originals);
    s.early = reads_.originalsHidden() ? originals : 0;
    // Where words seen once stay in the graph, correction still takes nearly all of those away that are errors.
    const double twice = static_cast<double>(counted.distinctKmers) - (counted.histogram.size() > 1 ? static_cast<double>(counted.histogram[1]) : 0.0);
    s.counted = static_cast<double>(counted.distinctKmers);
    s.twice = twice;
    s.threads = opt_.threads;
    s.words = env::integer("TESSERACT_ONCE_WORDS", 0) > 0 ? std::min(static_cast<double>(counted.distinctKmers), 1.1 * twice) : static_cast<double>(counted.solidKmers);
    s.letters = 1.25 * std::min(twice, static_cast<double>(counted.solidKmers));      // close genomes share words of this length that they no longer share at the last rung
    // The words seen once do not tell the letters under one molecule from errors. Those seen three times are hardly ever errors (memplan::late()).
    const double thrice = counted.histogram.size() > 3 ? static_cast<double>(counted.histogram[3]) : 0.0;
    s.thrice = seenThrice_ = certainty::smallLetters() != 0 ? thrice : 0;
    const long long free = util::availableMemoryBytes(), now = util::currentMemoryBytes();
    const bool lean = memplan::lean();
    std::vector<memplan::Step> steps = lean ? memplan::forecast(s) : memplan::plain::forecast(s);
    steps.insert(steps.begin(), {"so far", static_cast<double>(util::peakMemoryBytes())});
    const long long available = free > 0 ? free + now : 0;
    const memplan::Verdict v = lean ? memplan::judge(steps, opt_.maxMemoryBytes, memoryAsked_, available, util::freeSwapBytes()) : memplan::plain::judge(steps, opt_.maxMemoryBytes, memoryAsked_, available);
    std::fprintf(stderr, "%s\n[memory] counted words=%.0f twice=%.0f solid=%llu reads=%.0f bases=%.0f originals=%.0f MB thrice=%.0f\n", v.line.c_str(), static_cast<double>(counted.distinctKmers), twice,
                 static_cast<unsigned long long>(counted.solidKmers), s.reads, s.bases, originals / 1048576.0, thrice);
    if (v.stop) error = (memoryAsked_ ? "this sample needs far more memory than --max-memory allows: " : "this sample needs far more memory than there is: ") + v.line;
    return !v.stop;
}

// Drop rungs off the TOP of the ladder whose k-mer coverage will be too thin to assemble.
//
// k-mer coverage falls as depth*(L-k+1)/L, so the last rung is always the thinnest, and on
// a 2x151 library at k=95 it retains only 37% of read depth. A 21x library therefore
// reaches the top rung with about 8x k-mer coverage -- against which an abundance cutoff of
// 2 and an error rate of ~0.1% per base leave a graph made largely of noise. The contigs
// this assembler reports come from the final rung, so a shredded final rung is reported
// directly as shredded contigs.
//
// SPAdes stops at k=77 for 151 bp reads. That is not timidity: it is the same arithmetic,
// applied with a fixed read-length rule because SPAdes has no depth estimate available when
// it picks its ladder. Having one lets the decision key off the quantity that actually
// governs the outcome rather than a proxy for it -- a thin 2x250 library should stop early
// and a deep 2x150 library should be allowed to climb, and read length alone cannot tell
// those apart.
//
// The floor is not baked in yet: TESSERACT_QC_MIN_KCOV defaults to 0, which disables this
// entirely and reproduces the previous ladder exactly. That default is deliberate -- it
// keeps the pre-QC behaviour available as a baseline while the value is swept.
std::vector<int> Assembler::trimLadderToCoverage(std::vector<int> ladder) const {
    const double kMinKmerCov = env::real("TESSERACT_QC_MIN_KCOV", 0.0);
    const size_t kMinRungs = static_cast<size_t>(env::integer("TESSERACT_QC_MIN_RUNGS", 3));
    if (kMinKmerCov <= 0 || !qc_.loaded || ladder.size() <= kMinRungs) return ladder;

    size_t keep = ladder.size();
    while (keep > kMinRungs && qc_.expectedKmerCoverage(ladder[keep - 1]) < kMinKmerCov) --keep;
    if (keep == ladder.size()) return ladder;

    if (opt_.verbose) {
        std::fprintf(stderr,
                     "      QC: dropping %zu top rung(s) -- k=%d would carry only %.1fx "
                     "k-mer coverage at %.1fx read depth (floor %.1f)\n",
                     ladder.size() - keep, ladder.back(),
                     qc_.expectedKmerCoverage(ladder.back()), qc_.readDepth, kMinKmerCov);
    }
    ladder.resize(keep);
    return ladder;
}

std::vector<int> Assembler::resolveKLadder() const {
    // An explicit -k is the user's decision and is never second-guessed, not even by a
    // measurement that disagrees with it.
    if (!opt_.kValues.empty()) return opt_.kValues;
    return trimLadderToCoverage(baseKLadder());
}

uint64_t Assembler::kmerMassAt(int k) const {
    uint64_t mass = 0;
    const size_t n = reads_.size();
    for (size_t i = 0; i < n; ++i) {
        const uint32_t len = reads_.length(i);
        if (len >= static_cast<uint32_t>(k)) mass += len - static_cast<uint32_t>(k) + 1;
    }
    return mass;
}

size_t Assembler::rescueLadderContigs(const std::vector<std::string>& reserve,
                                      std::vector<std::string>& seqs,
                                      std::vector<double>& covs) const {
    // Contigs are emitted from the final graph alone, so the highest rung decides what
    // survives. Sequence a smaller k resolved and a larger k could not rebuild -- because
    // fewer reads reach across k bases, or because simplification cut it -- simply leaves
    // the assembly.
    //
    // A raw union of every rung is not the answer: measured on one panel isolate it gains
    // 0.48 pp of genome fraction and takes the duplication ratio to 2.99, because almost
    // everything is emitted three times. What is wanted is only the difference. So keep
    // each rung's contigs, and at the end append just those the final assembly does not
    // already contain.
    //
    // Containment is tested on 31-mers rather than by alignment: a reserve contig whose
    // k-mers are mostly present is already represented, however it is broken up among the
    // final contigs, and one whose k-mers are mostly absent is sequence that was lost.
    if (reserve.empty() || seqs.empty()) return 0;
    constexpr int kProbe = 31;

    KmerTable present;
    size_t bases = 0;
    for (const std::string& s : seqs) bases += s.size();
    present.reserve(bases * 2);
    for (const std::string& s : seqs) {
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            const int c = baseCode(s[p]);
            if (c < 0) { valid = 0; fwd = 0; rc = 0; continue; }
            fwd = pushBack(fwd, c, kProbe);
            rc = pushFrontRc(rc, c, kProbe);
            if (++valid >= kProbe) present.put(fwd < rc ? fwd : rc, 1);
        }
    }

    // Longest first: a short contig that is contained in a longer one must be tested
    // against the longer one, which means the longer one has to be emitted first.
    std::vector<const std::string*> order;
    order.reserve(reserve.size());
    for (const std::string& s : reserve) order.push_back(&s);
    ::steady::sort(order.begin(), order.end(),
              [](const std::string* a, const std::string* b) { return a->size() > b->size(); });

    size_t added = 0;
    for (const std::string* sp : order) {
        const std::string& s = *sp;
        if (s.size() < opt_.ladderUnionMinLen) continue;
        size_t total = 0, hit = 0;
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            const int c = baseCode(s[p]);
            if (c < 0) { valid = 0; fwd = 0; rc = 0; continue; }
            fwd = pushBack(fwd, c, kProbe);
            rc = pushFrontRc(rc, c, kProbe);
            if (++valid < kProbe) continue;
            ++total;
            if (present.contains(fwd < rc ? fwd : rc)) ++hit;
        }
        if (total == 0) continue;
        const double frac = static_cast<double>(hit) / static_cast<double>(total);
        if (frac >= opt_.ladderUnionMaxPresent) continue;   // already represented
        seqs.push_back(s);
        covs.push_back(0.0);
        ++added;
        // Register what was just added, or the next reserve contig is tested against an
        // assembly that no longer reflects what has been emitted. Adjacent rungs resolve
        // overlapping sequence, so without this two near-copies of the same locus both
        // pass the containment test and both get written -- which is how a union earns the
        // duplication ratios the literature reports for concatenated assemblies (7.3 on
        // MetaHipMer's twelve-way coassembly, against 1.00 on this panel today).
        {
            Kmer f2 = 0, r2 = 0;
            int v2 = 0;
            for (size_t q = 0; q < s.size(); ++q) {
                const int c2 = baseCode(s[q]);
                if (c2 < 0) { v2 = 0; f2 = 0; r2 = 0; continue; }
                f2 = pushBack(f2, c2, kProbe);
                r2 = pushFrontRc(r2, c2, kProbe);
                if (++v2 >= kProbe) present.put(f2 < r2 ? f2 : r2, 1);
            }
        }
    }
    return added;
}

namespace {

// ---- A1 (performance batch A): the gap-close nominator's probe index and read scan -----------
//
// nominateGapJoins tests every read pair against a k-mer index of the tip neighbourhoods, at
// every rung. Until A1 that was one thread, a multiword Kmer rebuilt at every read position and
// a std::unordered_map<Kmer, ...>: 219 s of a 563 s assembly on a 300x E. coli library, 35.6% of
// the wall time of the eight-library panel. The three types below make it cheap without changing
// one nomination or counter (tests/test_gap_nominator_diff.cpp holds the v1.8.0b1 function and
// compares the two); each says why it is exact.

// A probe k-mer and its reverse complement rolled in one 64-bit word each, for 1 <= k <= 32.
//
// Exact against the Kmer statements it replaces (kmer.h). For k <= 32 every Kmer the nominator
// builds lives in w[0] with w[1..3] == 0: pushBack shifts left by two, ORs the code into w[0]
// and maskToK clears every bit from 2k up (for k == 32 it leaves w[0] whole and zeroes w[1]);
// pushFrontRc shifts right by two and ORs the complement at bit 2(k-1) <= 62, which is in w[0].
// `fwd` and `rc` here are those two w[0] words, updated by the same arithmetic. Kmer::operator<
// compares w[3], w[2], w[1] first -- all equal, all zero -- and then w[0], and operator== compares
// the four words, so `fwd == rc`, `rc < fwd` and `fwd < rc ? fwd : rc` give the same answers on
// the words as on the Kmers, and two canonical Kmers are equal exactly when their words are.
struct GapProbeRoll64 {
    using Key = uint64_t;
    uint64_t fwd = 0, rc = 0;
    uint64_t mask;
    int shift;
    explicit GapProbeRoll64(int k)
        : mask(k >= 32 ? ~uint64_t{0} : (uint64_t{1} << (2 * k)) - 1), shift(2 * (k - 1)) {}
    void reset() { fwd = 0; rc = 0; }
    void push(int c) {
        fwd = ((fwd << 2) | static_cast<uint64_t>(c & 3)) & mask;
        rc = (rc >> 2) | (static_cast<uint64_t>(3 - (c & 3)) << shift);
    }
    bool palindrome() const { return fwd == rc; }
    bool rcSmaller() const { return rc < fwd; }
    Key canonical() const { return fwd < rc ? fwd : rc; }
    static uint64_t hash(Key x) { return mix64(x); }
};

// The same window on the multiword Kmer, with the statements the nominator always used. Any
// probe k outside [1, 32] takes this one, degenerate values included, so they behave as before.
struct GapProbeRollKmer {
    using Key = Kmer;
    Kmer fwd = 0, rc = 0;
    int k;
    explicit GapProbeRollKmer(int probeK) : k(probeK) {}
    void reset() { fwd = 0; rc = 0; }
    void push(int c) {
        fwd = pushBack(fwd, c, k);
        rc = pushFrontRc(rc, c, k);
    }
    bool palindrome() const { return fwd == rc; }
    bool rcSmaller() const { return rc < fwd; }
    Key canonical() const { return fwd < rc ? fwd : rc; }
    static uint64_t hash(const Key& x) { return kmerHash(x); }
};

// The index of the probes of one 64-bit word: where they stand in the neighbourhoods, 10 bytes for a letter. Of an assembled
// metagenome nearly every unitig is one, and the map below takes 32 to 64 bytes for a letter. find() gives what the map holds.
class GapPlaceIndex {
public:
    static constexpr uint64_t kNone = UINT64_MAX, kAmbiguous = UINT64_MAX - 2;   // as GapProbeIndex and its caller have them

    // `nodes`: whose words these are, one after the other. With the fix a word stands for its placement in a node, or for
    // kAmbiguous where it has two; without it for the first of the nodes, by its rank.
    void build(const UnitigGraph& g, const std::vector<uint32_t>& nodes, bool fix, int k, int threads, size_t& indexed, size_t& ambiguous) {
        nodes_ = &nodes; fix_ = fix; k_ = k;
        std::vector<const std::string*> texts;
        texts.reserve(nodes.size());
        for (const uint32_t u : nodes) texts.push_back(&g.nodes[u].seq);
        words_ = WordPlaces(texts, k, threads);
        constexpr size_t kPart = 1 << 14;
        std::atomic<size_t> all{0}, doubled{0};
        secondlayer::parallel((words_.buckets() + kPart - 1) / kPart, threads, [&](size_t part) {
            size_t a = 0, d = 0;
            words_.eachWord(part * kPart, std::min(words_.buckets(), (part + 1) * kPart), [&](size_t i, size_t j) {
                if (fix_ && ownReverse(*texts[*words_.at(i) >> 33], (*words_.at(i) >> 1) & 0xFFFFFFFFULL)) return;
                ++a;
                d += fix_ && placement(i, j) == kAmbiguous;
            });
            all += a;
            doubled += d;
        });
        indexed = all;
        ambiguous = doubled;
    }

    uint64_t find(const GapProbeRoll64& w) const {
        if (fix_ && w.palindrome()) return kNone;
        const auto at = words_.find(w.canonical());
        if (at.first == at.second) return kNone;
        return fix_ ? placement(at.first.index(), at.second.index()) : *at.first >> 33;
    }

private:
    uint64_t placement(size_t i, size_t j) const {
        const auto of = [&](size_t x) { const uint64_t p = *words_.at(x); return static_cast<uint64_t>((*nodes_)[p >> 33]) << 1 | (p & 1); };
        const uint64_t first = of(i);
        while (++i < j) if (of(i) != first) return kAmbiguous;
        return first;
    }
    bool ownReverse(const std::string& s, size_t at) const {
        if (k_ % 2 != 0) return false;
        for (size_t i = 0, n = static_cast<size_t>(k_); i < n / 2; ++i) if (baseCode(s[at + i]) != 3 - baseCode(s[at + n - 1 - i])) return false;
        return true;
    }

    WordPlaces words_;
    const std::vector<uint32_t>* nodes_ = nullptr;
    bool fix_ = false;
    int k_ = 0;
};

// An open-addressing map from a probe k-mer to a 64-bit value, filled by several threads at once: emplace, then seal, then find.
// It is never iterated, so nothing depends on where a key lands. reserve() makes room for every key that may come, at most half
// of the places taken. A place holds the value plus two; 0 is free, 1 is being written.
//
// In front of the table is a one-bit-per-bucket filter, addressed by the high bits of the hash
// the table addresses by its low bits. seal() makes it from the table, at least eight buckets per key: a clear bit proves the
// key absent and a set bit only sends the lookup on to the table. That is what keeps a read that lies outside every tip
// neighbourhood, the common case, out of a table larger than the cache.
template <class Roll>
class GapProbeIndex {
public:
    using Key = typename Roll::Key;

    void reserve(size_t keys) {
        size_t n = 1024;
        while (n < keys * 2) n *= 2;
        slots_ = ZeroedArray<Slot>(n);
    }

    // Stores `val` (below UINT64_MAX - 1) under `key`; true if the key was absent. Else what stands there becomes
    // both(held, val), which must not depend on who came first.
    template <class Both>
    bool emplace(const Key& key, uint64_t val, Both&& both) {
        const size_t mask = slots_.size() - 1;
        for (size_t i = static_cast<size_t>(Roll::hash(key)) & mask;; i = (i + 1) & mask) {
            Slot& s = slots_[i];
            uint64_t held = __atomic_load_n(&s.held, __ATOMIC_ACQUIRE);
            if (held == 0 && __atomic_compare_exchange_n(&s.held, &held, uint64_t{1}, false, __ATOMIC_ACQUIRE, __ATOMIC_ACQUIRE)) {
                s.key = key;
                __atomic_store_n(&s.held, val + 2, __ATOMIC_RELEASE);
                return true;
            }
            while (held == 1) held = __atomic_load_n(&s.held, __ATOMIC_ACQUIRE);
            if (!(s.key == key)) continue;
            while (!__atomic_compare_exchange_n(&s.held, &held, both(held - 2, val) + 2, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {}
            return false;
        }
    }

    void seal(size_t keys, int threads) {
        int bits = 10;
        while (bits < 62 && (size_t{1} << bits) < keys * 8) ++bits;
        filterShift_ = 64 - bits;
        filter_ = ZeroedArray<uint64_t>((size_t{1} << bits) / 64);
        constexpr size_t kPart = 1 << 15;
        secondlayer::parallel((slots_.size() + kPart - 1) / kPart, threads, [&](size_t part) {
            for (size_t i = part * kPart, end = std::min(slots_.size(), i + kPart); i < end; ++i) {
                if (slots_[i].held == 0) continue;
                const uint64_t f = Roll::hash(slots_[i].key) >> filterShift_;
                __atomic_fetch_or(&filter_[f >> 6], uint64_t{1} << (f & 63), __ATOMIC_RELAXED);
            }
        });
    }

    // Every window of the nodes' texts, with what GapPlaceIndex says it stands for.
    void build(const UnitigGraph& g, const std::vector<uint32_t>& nodes, bool fix, int k, int threads, size_t& indexedOut, size_t& ambiguousOut) {
        constexpr uint64_t kAmbiguous = GapPlaceIndex::kAmbiguous;
        size_t places = 0;   // windows, each a key at most
        for (const uint32_t u : nodes) places += std::max(g.nodes[u].seq.size() + 1, static_cast<size_t>(k)) - static_cast<size_t>(k);
        reserve(places);
        std::atomic<size_t> indexed{0}, ambiguous{0};
        secondlayer::parallel(nodes.size(), threads, [&](size_t rank) {
            const uint32_t u = nodes[rank];
            const std::string& seq = g.nodes[u].seq;
            if (static_cast<int>(seq.size()) < k) return;
            Roll w(k);
            int valid = 0;
            size_t added = 0, doubled = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const int c = baseCode(seq[p]);
                if (c < 0) { valid = 0; w.reset(); continue; }
                w.push(c);
                if (++valid < k) continue;
                if (fix) {
                    if (w.palindrome()) continue;
                    bool second = false;   // set anew at every try: what is held may have changed in between
                    added += emplace(w.canonical(), (static_cast<uint64_t>(u) << 1) | (w.rcSmaller() ? 1u : 0u), [&](uint64_t held, uint64_t val) {
                        second = held != val && held != kAmbiguous;
                        return second ? kAmbiguous : held;
                    });
                    doubled += second;
                } else {
                    added += emplace(w.canonical(), rank, [](uint64_t held, uint64_t val) { return std::min(held, val); });
                }
            }
            indexed += added;
            ambiguous += doubled;
        });
        indexedOut = indexed;
        ambiguousOut = ambiguous;
        if (indexed > 0) seal(indexed, threads);
    }

    // The value held under the word of a window, kNone if there is none.
    static constexpr uint64_t kNone = UINT64_MAX;
    uint64_t find(const Roll& w) const { return find(w.canonical()); }

private:
    uint64_t find(const Key& key) const {
        const uint64_t h = Roll::hash(key);
        const uint64_t f = h >> filterShift_;
        if (!((filter_[f >> 6] >> (f & 63)) & 1)) return kNone;
        const size_t mask = slots_.size() - 1;
        for (size_t i = static_cast<size_t>(h) & mask;; i = (i + 1) & mask) {
            if (slots_[i].held == 0) return kNone;
            if (slots_[i].key == key) return slots_[i].held - 2;
        }
    }

    struct Slot {
        Key key;
        uint64_t held;
    };

    ZeroedArray<Slot> slots_;        // a power of two
    ZeroedArray<uint64_t> filter_;   // one bit per bucket
    int filterShift_ = 0;
};

// The index over the tip neighbourhoods and the scan of every read pair against it: the second
// half of nominateGapJoins, on either window type.
//
// Both are parallel. In the index the result depends, with the fix, only on the set of placements of each
// k-mer; without it the first writer wins, in tipOf's iteration order, and that order is the
// unordered_map's own -- so there the index holds the rank in that order, and the least one stays.
//
// In the scan, what one pair contributes -- one vote for one end-pair, or one strand
// reject, or nothing -- is a function of that pair's two reads and of `idx` and `tipOf`, which no
// thread writes during the scan. Every pair is taken by exactly one worker (the shared cursor
// hands out disjoint blocks). Each worker counts into its own map and its own reject counter, and
// the totals are sums of those: unsigned addition, modulo 2^32 for a vote count exactly as the
// serial `++votes[...]` was, so the std::map the nominations are read from holds the same keys
// and the same counts whatever the thread count and whichever worker took which block.
template <class Roll, class Index>
std::set<std::pair<uint64_t, uint64_t>> nominateOverTipIndex(
    const UnitigGraph& g, const SequenceStore& reads,
    const std::unordered_map<uint64_t, uint64_t>& tipOf, int nomFix, int probeK, uint32_t minVotes,
    size_t* votedOut, GapNominatorStats& ns, int threads) {
    std::set<std::pair<uint64_t, uint64_t>> out;

    // A k-mer index over the tip neighbourhood only. A read that lands anywhere else is
    // invisible, which is how SPAdes restricts attention without a filtering pass.
    Index idx;
    // Fix: the value is a placement (node << 1) | canonical-is-reverse, indexed over the
    // neighbourhood nodes in node order; a k-mer seen at two placements is ambiguous.
    constexpr uint64_t kAmbiguous = GapPlaceIndex::kAmbiguous;
    std::vector<uint32_t> nodesSorted;   // fix: every node once; without it: the node of every entry of tipOf, as they come
    std::vector<uint64_t> tipAt;         // without it: the tip of the same entry
    nodesSorted.reserve(tipOf.size());
    for (const auto& kv : tipOf) nodesSorted.push_back(static_cast<uint32_t>(kv.first >> 1));
    if (nomFix) {
        ::steady::sort(nodesSorted.begin(), nodesSorted.end());
        nodesSorted.erase(std::unique(nodesSorted.begin(), nodesSorted.end()), nodesSorted.end());
    } else {
        for (const auto& kv : tipOf) tipAt.push_back(kv.second);
    }
    idx.build(g, nodesSorted, nomFix != 0, probeK, threads, ns.indexedKmers, ns.ambiguousKmers);
    if (ns.indexedKmers == 0) return out;

    auto tipForRead = [&](size_t r, size_t& strandRejects) -> uint64_t {
        const uint32_t len = reads.length(r);
        if (static_cast<int>(len) < probeK) return UINT64_MAX;
        Roll w(probeK);
        int valid = 0;
        for (uint32_t p = 0; p < len; ++p) {
            const int c = reads.baseAt(r, p);
            if (c < 0) { valid = 0; w.reset(); continue; }
            w.push(c);
            if (++valid < probeK) continue;
            const uint64_t hit = idx.find(w);
            if (hit == Index::kNone) continue;
            if (!nomFix) return tipAt[hit];
            if (hit == kAmbiguous) continue;
            // The read runs toward the node's 3' end when it agrees with the stored strand;
            // it may vote only for a tip that end faces.
            const uint32_t node = static_cast<uint32_t>(hit >> 1);
            const bool readReverse = (w.rcSmaller() ? 1u : 0u) != (hit & 1);
            auto t = tipOf.find((static_cast<uint64_t>(node) << 1) | (readReverse ? 0u : 1u));
            if (t == tipOf.end()) { ++strandRejects; return UINT64_MAX; }
            return t->second;
        }
        return UINT64_MAX;
    };

    using VoteMap = std::map<std::pair<uint64_t, uint64_t>, uint32_t>;
    const size_t pairs = reads.pairCount();
    size_t nt = threads > 0 ? static_cast<size_t>(threads) : 1;
    // Blocks small enough that every worker gets several, on a handful of pairs too.
    const size_t block = std::min<size_t>(4096, std::max<size_t>(1, pairs / (nt * 16)));
    const size_t blocks = pairs / block + (pairs % block ? 1 : 0);
    if (nt > blocks) nt = blocks;
    if (nt < 1) nt = 1;
    std::vector<VoteMap> workerVotes(nt);
    std::vector<size_t> workerRejects(nt, 0);
    std::vector<std::exception_ptr> workerError(nt);
    std::atomic<size_t> next{0};
    auto scan = [&](size_t t) {
        VoteMap votes;
        size_t strandRejects = 0;
        for (;;) {
            const size_t begin = next.fetch_add(block, std::memory_order_relaxed);
            if (begin >= pairs) break;
            const size_t end = std::min(begin + block, pairs);
            for (size_t p = begin; p < end; ++p) {
                const uint64_t a = tipForRead(p * 2, strandRejects);
                if (a == UINT64_MAX) continue;
                const uint64_t b = tipForRead(p * 2 + 1, strandRejects);
                if (b == UINT64_MAX || b == a) continue;
                if ((a >> 1) == (b >> 1)) continue;            // same unitig
                ++votes[{std::min(a, b), std::max(a, b)}];
            }
        }
        workerVotes[t].swap(votes);
        workerRejects[t] = strandRejects;
    };
    // An exception in a worker (std::bad_alloc from a vote-map node) reaches the caller as it
    // did when the scan was one loop: the worker keeps it, every thread is joined, and it is
    // rethrown below. abandon() moves the cursor to the end, which stops the other workers at
    // their next block. It can only skip blocks, and it is called only on a path that ends in a
    // throw, so a scan with skipped blocks never returns a result.
    auto abandon = [&]() noexcept { next.store(pairs, std::memory_order_relaxed); };
    auto worker = [&](size_t t) noexcept {
        try {
            scan(t);
        } catch (...) {
            workerError[t] = std::current_exception();
            if (!workerError[t]) std::terminate();   // nothing to rethrow: not a C++ exception
            abandon();
        }
    };
    {
        // The calling thread is worker 0. A thread that cannot be started is not needed: the
        // workers that did start take every block. The threads are joined on every way out of
        // this scope, so no exception can leave it past a running thread.
        std::vector<std::thread> pool;
        pool.reserve(nt - 1);
        struct JoinOnExit {
            std::vector<std::thread>& started;
            ~JoinOnExit() {
                for (std::thread& th : started) th.join();
            }
        } joinOnExit{pool};
        for (size_t t = 1; t < nt; ++t) {
            try {
                pool.emplace_back(worker, t);
            } catch (const std::system_error&) {
                break;
            } catch (...) {
                abandon();
                throw;
            }
        }
        worker(0);
    }
    for (const std::exception_ptr& e : workerError) {
        if (e) std::rethrow_exception(e);
    }

    VoteMap votes;
    votes.swap(workerVotes[0]);
    size_t strandRejects = workerRejects[0];
    for (size_t t = 1; t < nt; ++t) {
        for (const auto& kv : workerVotes[t]) votes[kv.first] += kv.second;
        strandRejects += workerRejects[t];
    }
    for (const auto& kv : votes) {
        if (kv.second >= minVotes) out.insert(kv.first);
    }
    if (votedOut) *votedOut = votes.size();
    ns.strandRejects = strandRejects;
    return out;
}

}  // namespace

// Paired-read nomination for gap closing.
//
// SPAdes will not bridge two dead ends on sequence alone. Every join must also be
// nominated by at least two read pairs falling within max_dist_to_tip of the two ends
// (gap_closer.cpp:74-118 builds the tip neighbourhood, :54-72 casts the votes, :389
// applies weight_threshold 2.0). The sequence test and the paired test are statistically
// independent, and that conjunction is what makes the operation safe -- measured here,
// sequence alone on a raw graph bridged 37,685 pairs against a ceiling of 804.
//
// Returns the set of oriented end-pairs with at least `minVotes` supporting pairs, keyed
// as (min(a,b), max(a,b)) where an oriented end is (unitig << 1) | end.
//
// Declared in gap_evidence.h (external linkage since 1.4-dev, so it can be tested).
//
// fix 8 (1.4-dev, TESSERACT_FIX_GAP_NOMINATOR=1, default off). The legacy walk below has
// three faults, each of which makes nomination depend on how a unitig happens to be
// STORED rather than on the graph: (1) it reuses the tip's end `1 - e` for every node,
// so after a link that flips stored orientation it leaves the predecessor through its
// tip-facing end, into sibling branches; (2) it tests non-branching on the predecessor's
// far end instead of its tip-facing end l.toEnd; (3) its k-mer index is strand-blind and
// first-writer-wins in unordered_map order, so a node in two tips' neighbourhoods (an
// isolated unitig with both ends dead) credits one of them arbitrarily. With the fix the
// stack carries the oriented id (node << 1) | tip-facing end, the non-branching test is on
// l.toEnd (as in SPAdes' OutTipMap and nominateOrientedGapJoins), and a read hit selects
// the tip its strand points to; a k-mer placed at two node/strand positions is ambiguous.
// With the flag unset the legacy statements run unchanged.
//
// A1: `threads` workers scan the read pairs (nominateOverTipIndex above). The nominations, the
// voted count and every GapNominatorStats field are the same for every thread count.
std::set<std::pair<uint64_t, uint64_t>> nominateGapJoins(const UnitigGraph& g,
                                                         const SequenceStore& reads,
                                                         size_t maxDistToTip, int probeK,
                                                         uint32_t minVotes, size_t* votedOut,
                                                         GapNominatorStats* statsOut, int threads) {
    const int nomFix = fixflags::fixLevel("TESSERACT_FIX_GAP_NOMINATOR");
    GapNominatorStats localStats;
    GapNominatorStats& ns = statsOut ? *statsOut : localStats;
    ns = GapNominatorStats();
    ns.fix = nomFix;
    if (env::on("TESSERACT_GAP_ORIENTED", false)) {
        ns.oriented = 1;
        return nominateOrientedGapJoins(g, reads, maxDistToTip, probeK, minVotes, votedOut);
    }
    std::set<std::pair<uint64_t, uint64_t>> out;
    if (votedOut) *votedOut = 0;
    if (!reads.paired()) return out;

    const size_t n = g.nodes.size();
    const size_t ov = static_cast<size_t>(g.k() - 1);

    // Walk back from every dead end along non-branching paths, so a read sitting upstream
    // of a dead end still votes for it. This is SPAdes' OutTipMap.
    std::unordered_map<uint64_t, uint64_t> tipOf;
    for (uint32_t u = 0; u < n; ++u) {
        if (g.nodes[u].deleted) continue;
        for (int e = 0; e < 2; ++e) {
            if (!g.nodes[u].ends[e].empty()) continue;
            const uint64_t tip = (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(e);
            ++ns.tips;
            // Oriented id (node << 1) | tip-facing end; the legacy path uses only the node.
            std::vector<std::pair<uint64_t, size_t>> stack{{tip, 0}};
            tipOf[tip] = tip;
            while (!stack.empty()) {
                const uint64_t curO = stack.back().first;
                const uint32_t cur = static_cast<uint32_t>(curO >> 1);
                const size_t dist = stack.back().second;
                stack.pop_back();
                const int back = nomFix ? 1 - static_cast<int>(curO & 1) : 1 - e;
                if (dist > maxDistToTip) continue;
                for (const Link& l : g.nodes[cur].ends[back]) {
                    if (g.nodes[l.to].deleted) continue;
                    // only follow a path that does not branch on the way to the tip
                    const int testEnd = nomFix ? static_cast<int>(l.toEnd)
                                               : 1 - static_cast<int>(l.toEnd);
                    if (g.nodes[l.to].ends[testEnd].size() != 1) continue;
                    const uint64_t oid =
                        (static_cast<uint64_t>(l.to) << 1) | static_cast<uint64_t>(l.toEnd);
                    if (!tipOf.emplace(oid, tip).second) continue;
                    const size_t add = g.nodes[l.to].seq.size() > ov
                                           ? g.nodes[l.to].seq.size() - ov : 0;
                    stack.push_back({oid, dist + add});
                }
            }
        }
    }
    ns.walked = tipOf.size();
    if (tipOf.size() < 2) return out;

    // A1: the index over these neighbourhoods and the scan of the read pairs against it are in
    // nominateOverTipIndex. A probe k of 31 letters at most (31 at both call sites) rolls
    // there; any other value keeps the multiword Kmer.
    if (probeK >= 1 && probeK <= 31) {
        return nominateOverTipIndex<GapProbeRoll64, GapPlaceIndex>(g, reads, tipOf, nomFix, probeK, minVotes,
                                                    votedOut, ns, threads);
    }
    return nominateOverTipIndex<GapProbeRollKmer, GapProbeIndex<GapProbeRollKmer>>(g, reads, tipOf, nomFix, probeK, minVotes,
                                                  votedOut, ns, threads);
}

namespace {

// Trim the redundant copy of a repeat carried at the end of two different contigs.
//
// Measured over 185 *S. aureus* isolates: 53% of our QUAST duplication excess is contig
// ends overlapping each other on the reference, and we carry 3.8x more of it than SPAdes
// over an almost identical number of overlapping pairs (2,598 vs 2,642) -- our overlaps
// are individually far longer. 70% of SPAdes' duplicated bases sit in a single overlap of
// exactly its final K, the unavoidable de Bruijn overhang. 90.6% of ours sit in overlaps
// LONGER than 2k, 90% of them terminal on both contigs, at >=99% identity, with lengths
// that recur to the base pair across unrelated isolates at canonical *S. aureus* IS
// element sizes (1324 = IS256, ~1512 = IS1181, 790 = IS431).
//
// So the sequence written twice is a mobile element that both flanking contigs carry to
// their ends. SPAdes avoids it by stopping at the repeat boundary -- which is also why it
// is the less contiguous assembler, so that is not the trade to copy. Keeping the
// extension and dropping the second copy of the overlap keeps the contiguity and removes
// the duplication.
//
// Only EXACT dovetails longer than `minOverlap` are trimmed, and only from the shorter
// partner, so the longer contig is never shortened and no sequence disappears from the
// assembly -- it remains, once, on the contig better placed to carry it.
// Dovetail and findTerminalDovetails() live in emit_post.cpp (emission), unchanged, beside the
// trim that consumes them, so the trim can be driven by tests.

}  // namespace

std::vector<int> Assembler::baseKLadder() const {

    // Mean, not maximum. Many public runs arrive already trimmed by the
    // submitter, so their reads are variable-length: one 301 bp survivor in a
    // library whose reads average 190 would otherwise pick a ladder most of
    // the reads are too short to contribute a single k-mer to. The mean is
    // what determines how much k-mer each read still carries at the top rung.
    const int rl = reads_.size() ? static_cast<int>(reads_.totalBases() / reads_.size())
                                 : static_cast<int>(reads_.maxReadLength());

    // Each rung must stay comfortably below the read length, or too few k-mers
    // per read survive to keep the graph connected.
    if (opt_.mode == RunMode::Fast) {
        if (rl >= 200) return {21, 55, 99};
        if (rl >= 140) return {21, 55, 77};
        if (rl >= 100) return {21, 45, 55};
        if (rl >= 70)  return {21, 45};
        return {15, 21};
    }
    if (opt_.mode == RunMode::Careful) {
        if (rl >= 200) return {21, 33, 45, 55, 67, 77, 87, 99, 111, 127};
        if (rl >= 165) return {21, 33, 45, 55, 67, 77, 87, 99, 111};
        if (rl >= 140) return {21, 33, 45, 55, 67, 77, 87, 95};
        if (rl >= 100) return {21, 31, 41, 51, 61, 71};
        if (rl >= 70)  return {17, 25, 33, 41, 49};
        return {15, 21, 27};
    }
    // 2x250 libraries carry far more k-mer per read than 2x150, so the top
    // rung climbs with the read length rather than stopping at 95. The rung
    // count stays at five: on the closed-reference panel, raising the top from
    // 95 to 127 took unitig N50 from 142,604 to 207,162 and mismatches from
    // 2.78 to 0.52 per 100 kbp, while a sixth rung only bought runtime.
    // 127 is the top of what four 64-bit words hold and the most separating
    // rung available: every repeat shorter than it collapses at every smaller
    // k. It needs enough read left over to contribute k-mers, which 165 bp
    // gives -- measured on the closed-reference panel, moving this rung from
    // 115 to 127 left contiguity unchanged and improved both genome fraction
    // (98.945 -> 98.988) and per-base accuracy (0.08 -> 0.06 mismatches per
    // 100 kbp).
    // The 165+ ladder steps 77 -> 127, a jump of 50. Every other step in every other
    // ladder here is between 12 and 22, and the 140-164 ladder steps 77 -> 95. That gap is
    // not a free choice: each rung exists to resolve the repeats the previous one could
    // not, and to hand the next rung a graph built from sequence it has already trusted.
    // Across a 50-k gap the carried contigs have to bridge every repeat between 77 and 127
    // unaided, at a rung where k-mer coverage has dropped by another third.
    //
    // Measured over 491 strains with closed references, split by the top rung their read
    // length selects:
    //
    //     top rung   n     median SPAdes/vanilla NGA50 ratio
    //     95        24     0.78   (TesserACT ahead)
    //     127      458     1.07   (TesserACT behind)
    //
    // SPAdes, on the same 2x250 libraries, uses {21,33,55,77,99,127} -- it does climb to
    // 127, but it gets there through 99. The rung count is what differs, not the ceiling.
    //
    // TESSERACT_DENSE_LADDER selects how finely the top of the ladder is sampled:
    //
    //     0   {21,33,55,77,127}                  the original five rungs
    //     1   {21,33,55,77,99,127}               matches what SPAdes uses here (default)
    //     2   {21,33,55,77,99,111,119,127}       four rungs above 77
    //     3   {21,33,55,77,87,99,111,119,127}    also halves the 77->99 step (default)
    //
    // Level 3 is the default, on a full-cohort measurement. A 50-strain comparison had
    // said the extra rungs did nothing (NGA50 5 better / 6 worse, p=0.79) and that reading
    // was wrong -- 40 of those 50 strains tied, so the comparison rested on about ten
    // informative pairs. Repeated over 666 strains, level 3 beats level 1:
    //
    //     NGA50            97 better /  49 worse   p=0.0008
    //     contigs         241 better / 145 worse   p=3e-7
    //     genome fraction 277 better / 178 worse   p=7e-8
    //     misassemblies, mismatches, duplication   no significant difference
    //
    // The cost is real but small: nine count-and-simplify passes instead of six. Measured
    // alone on a quiet machine the denser ladder is actually FASTER (0.92x), because each
    // rung inherits a better-consolidated carry-over and therefore builds a smaller graph;
    // under contention that advantage disappears and it runs somewhat slower. Either way
    // the difference is well inside what the contiguity gain is worth.
    const int kLadderLevel = static_cast<int>(env::integer("TESSERACT_DENSE_LADDER", 3));
    if (rl >= 165) {
        if (kLadderLevel >= 3) return {21, 33, 55, 77, 87, 99, 111, 119, 127};
        if (kLadderLevel >= 2) return {21, 33, 55, 77, 99, 111, 119, 127};
        if (kLadderLevel >= 1) return {21, 33, 55, 77, 99, 127};
        return {21, 33, 55, 77, 127};
    }
    // Below 165 the mean used to select a shorter ladder outright -- {21,33,55,77,95} at
    // 140-164 and {21,33,45,55} at 100-139. That is the wrong statistic, and measurably so.
    //
    // A library whose reads have been trimmed by the submitter is bimodal: a mass of short
    // reads and a long tail at the instrument's full cycle count. Its mean lands low while
    // a tenth of its reads are still 300 bp. Measured on four panel libraries, as the
    // fraction of the k=21 k-mer mass that survives to k=127:
    //
    //     isolate           mean  p50  p90   k=95  k=127   old top rung
    //     library A         151   130  300    50%    35%    55
    //     library B         164   146  301    55%    41%    95
    //     library C         201   187  351    62%    49%    127
    //     library D         141   151  151    40%    17%    95
    //
    // The binning is anti-correlated with what it is protecting. The library that keeps the
    // MOST k-mer mass at k=127 (35%) was capped at k=55, while the fixed-length 151 bp
    // library that keeps the LEAST (17%) was given a rung at 95. SPAdes runs 21,33,55,77,
    // 99,127 on all four regardless, and beats us on the three that were truncated.
    //
    // So take the top rung from the read-length distribution rather than one moment of it:
    // start from the full ladder and drop rungs that would not retain enough k-mer mass to
    // build a graph from. The floor is set where the 151 bp control keeps exactly the top
    // rung it had before, so a fixed-length library sees no change and only the bimodal
    // ones gain.
    // Restores the pre-fix mean-binned ladder, so a factorial experiment can hold this
    // variable while changing others.
    const bool kLegacyLadder = env::on("TESSERACT_LEGACY_LADDER", false);
    if (kLegacyLadder) {
        if (rl >= 140) return {21, 33, 55, 77, 95};
        if (rl >= 100) return {21, 33, 45, 55};
        if (rl >= 70)  return {21, 33, 45};
        if (rl >= 45)  return {17, 25, 31};
        return {15, 21};
    }
    if (rl >= 100) {
        const double kMinMass = env::real("TESSERACT_MIN_KMER_MASS", 0.35);
        std::vector<int> ladder = {21, 33, 55, 77, 87, 99, 111, 119, 127};
        if (kLadderLevel == 2) ladder = {21, 33, 55, 77, 99, 111, 119, 127};
        else if (kLadderLevel == 1) ladder = {21, 33, 55, 77, 99, 127};
        else if (kLadderLevel <= 0) ladder = {21, 33, 55, 77, 127};
        const uint64_t base = kmerMassAt(ladder.front());
        if (base == 0 || kMinMass <= 0) return ladder;
        size_t keep = ladder.size();
        while (keep > 3 &&
               static_cast<double>(kmerMassAt(ladder[keep - 1])) / static_cast<double>(base) <
                   kMinMass) {
            --keep;
        }
        ladder.resize(keep);
        return ladder;
    }
    if (rl >= 70)  return {21, 33, 45};
    if (rl >= 45)  return {17, 25, 31};
    return {15, 21};
}

// TESSERACT_WEAK_KMER (weak_kmer.h): 0 off, 1 admit witnessed k-mers below the cutoff, 2 log only.
static int weakKmerMode() { return static_cast<int>(env::integer("TESSERACT_WEAK_KMER", 0)); }

// TESSERACT_ROUTE_SOLVER, TESSERACT_ROUTE_LADDER: the knots of this graph go to the solver (route_knots.h).
knots::Result Assembler::askKnots(const UnitigGraph& graph) const {
    knots::Input in;
    in.graph = &graph;
    in.libraries = opt_.libraries;
    in.pairs = static_cast<double>(reads_.pairCount());
    in.threads = opt_.threads;
    const std::unique_ptr<knots::Solver> solver = knots::makeKnotSolver();
    return knots::run(in, *solver);
}

bool Assembler::iterate(int k, const std::vector<std::string>& carryOver, UnitigGraph& graph,
                        double& meanCoverage, KIteration& it, std::string& error,
                        double prevPeak) {
    util::Timer t;
    it.k = k;
    it.carryOverContigs = carryOver.size();
    if (memplan::lean()) {                                  // of the graph before this one nothing is asked any more but its word length: the text of its unitigs is in carryOver
        const int before = graph.k();
        graph = UnitigGraph();
        graph.setK(before);
        util::giveBackMemory();
    }

    // ---- v1.8 WP-G: TESSERACT_SPADES_EC_BOUND (the port specification 5.9) and EARLY_GAPCLOSE (5.11) ----
    // The fitted connection bound needs the histogram of the READS ALONE. When the main count
    // below carries the previous rung's contigs at weight 4 (the default), its histogram has
    // them in it; the counter therefore snapshots the reads-only histogram between the reads and
    // the carry-over (no second count). With the trusted carry (or no carry-over)
    // the main histogram is already reads-only and is used as it is.
    const v18::GraphRules v18a = v18::graphRules();
    const bool ecBoundOn = v18a.spadesEcBound && v18a.spadesEcOrder && v18a.spadesSchedule;
    std::vector<uint64_t> readsOnlyHist;
    bool readsOnlyUnavailable = false;   // carry-over present and the reads-only count not made
    const bool wantReadsOnly = ecBoundOn && !carryOver.empty() && !env::on("TESSERACT_TRUSTED_CARRY", false);

    KmerCounter counter(k, opt_.threads);
    counter.setMemoryLimit(opt_.maxMemoryBytes);
    // graph-8: the reads-only histogram comes from this one count, taken before the carry-over is added.
    counter.setReadsOnlyHistogram(wantReadsOnly);
    // Contigs from the previous, smaller k are trusted sequence: weighting them
    // keeps them above the abundance cutoff without letting them dominate the
    // histogram that cutoff is chosen from.
    //
    // The weight has to scale with coverage. k-mer coverage falls as
    // depth*(L-k+1)/L, so the top of the ladder is always the thinnest rung; on a
    // shallow library it is thin enough that the carried contigs land near the
    // abundance cutoff chosen from the same histogram, get dropped, and the
    // contiguity they existed to preserve is lost with them. A weight of 4 is a
    // nudge at 50x and useless at 13x.
    //
    // Measured over 666 Klebsiella isolates with closed references: below ~25x
    // peak coverage a weight of 32 improved NGA50 on 4/4 strains (+4% to +782%,
    // median +337%), and at 179x it was neutral. But at 39.9x it HALVED NGA50
    // (886,314 -> 429,730), so this must be gated, not applied blanket -- a
    // uniform change would buy a 22% minority's gain with the majority's loss.
    //
    // The gate must key off a number the boost cannot contaminate. Using the
    // PREVIOUS k's observed peak is self-defeating: raising the weight inflates
    // that peak (23.0 at k=55 -> 47.0 at k=77 on one 2x250 library), which switches the
    // gate back off at the next rung -- exactly where coverage is thinnest.
    //
    // So project from the FIRST rung, which is counted with no carry-over at all
    // and therefore reflects the library alone:
    //
    //     peak(k) ~ peak(k0) * (L - k + 1) / (L - k0 + 1)
    //
    // Checked on the same library (L=251, peak(21)=25.0): predicts 13.5 at k=127
    // against 13.35 observed.
    const uint32_t kCarryWeight = static_cast<uint32_t>(env::integer("TESSERACT_CARRY_WEIGHT", 4));
    // Threshold on the PROJECTED peak at the final rung. Calibrated against the two
    // strains that bracket the decision:
    //
    //   thin library peak(k=21)=47  -> projects 25.4 at k=127; boosting gives +337%
    //   other library peak(k=21)=61  -> projects ~33   at k=127; boosting COSTS -51%
    //
    // 30 sits between them with margin either side. NOTE: this is calibrated on a
    // handful of strains and wants confirming on a held-out set before it is trusted
    // as a universal default -- the separation is clear but the sample is small.
    // Retuned against 77 changed assemblies from a full-corpus run. Summed NGA50 delta
    // by candidate threshold:  20 -> +60k, 24 -> +194k, 25 -> +265k, 28 -> +39k,
    // 30 -> -120k. The previous value of 30 was net NEGATIVE -- harm concentrated in the
    // 25-30 band (3 better / 8 worse) while the win sits at 20-25 (11/6). The whole
    // 20-28 band is positive, so 25 is a broad optimum, not a knife-edge fit.
    //
    // Magnitude in perspective: +265k summed over 45 boosted strains is a refinement.
    // The substantive fix nearby is the peak-detection repair in counter.cpp, worth
    // +202k on a single strain.
    const double kCarryBoostBelow = env::real("TESSERACT_CARRY_BOOST_BELOW", 25.0);
    // DISABLED (set equal to the ordinary weight). Everything above describes how this
    // boost was calibrated and why it looked like a win; it does not survive being
    // measured against the metric that matters.
    //
    // The first evidence against it was a unit test: "spanned repeat resolved to one
    // contig" began failing at the commit that introduced this, returning 17,231 bp of
    // sequence for a 16,600 bp construct, in two contigs instead of one. That is the boost
    // over-weighting carried contigs until they collapse into each other.
    //
    // Confirmed on 50 closed-reference strains. Turning it off, against the same build
    // with it on: NGA50 10 better / 1 worse, misassemblies 7 better / 1 worse, and no
    // measurable cost anywhere -- mismatches 6/5, duplication 5/4, both indistinguishable
    // from noise. A change that improves contiguity AND misassemblies at once is not a
    // trade being made well; it is a defect being removed.
    //
    // Kept as an environment knob rather than deleted, because the coverage-projection
    // machinery it sits on is sound and worth keeping available: set
    // TESSERACT_CARRY_WEIGHT_LOW=32 to restore the previous behaviour exactly.
    const uint32_t kCarryWeightLow = static_cast<uint32_t>(env::integer("TESSERACT_CARRY_WEIGHT_LOW", 4));
    // Decide ONCE, from the LAST rung, and apply the decision to every rung.
    //
    // Projecting per-rung is too timid: on a library whose final peak is 24, the
    // early rungs project well above the threshold, so the boost fires only at the
    // last k -- far too late to build the contiguity the later rungs inherit. That
    // is measurable: the thin library above scored 8,989 with a per-rung gate against 40,819
    // with the weight applied throughout. What matters is whether the assembly will
    // END thin, because the final rung is where the reported contigs come from.
    //
    // When a QC report is available the projection is unnecessary: it measures read depth
    // directly, from a spectrum built at a small k where the coverage mode is unambiguous,
    // with the error mass already separated out. The chain above starts from THIS
    // assembler's peak estimate at the first rung -- the same estimate that was silently
    // landing on the error shoulder until recently, and that the carry boost itself
    // perturbs. Reading depth from outside the loop removes both problems at once.
    const bool kQcCarry = env::on("TESSERACT_QC_CARRY", false);
    double projected = prevPeak;
    if (kQcCarry && qc_.loaded && finalK_ > 0 && qc_.expectedKmerCoverage(finalK_) > 0) {
        projected = qc_.expectedKmerCoverage(finalK_);
    } else if (basePeak_ > 0 && baseK_ > 0 && finalK_ > 0) {
        const double L = static_cast<double>(reads_.maxReadLength());
        const double num = L - static_cast<double>(finalK_) + 1.0;
        const double den = L - static_cast<double>(baseK_) + 1.0;
        if (num > 0 && den > 0) projected = basePeak_ * num / den;
    }
    const bool thin = projected > 0 && projected < kCarryBoostBelow;
    const uint32_t chosenWeight = thin ? kCarryWeightLow : kCarryWeight;
    const uint32_t carryWeight = carryOver.empty() ? 0 : chosenWeight;
    if (opt_.verbose && carryWeight && thin) {
        std::fprintf(stderr,
                     "  k=%-3d carry weight raised to %u "
                     "(projected peak at final k=%d is %.1f < %.1f)\n",
                     k, carryWeight, finalK_, projected, kCarryBoostBelow);
    }
    // Reads only. The carry-over is added after the cutoff is chosen, not before it --
    // see addTrusted() in counter.h for why the two have to be kept apart. Set
    // TESSERACT_CARRY_WEIGHTED=1 to restore the old behaviour, where carried contigs were
    // counted alongside the reads at `carryWeight` and had to clear the cutoff they had
    // just helped to move.
    // Weighted carry stays the default: the trusted path was measured at 4 better / 11
    // worse on NGA50 and 10/22 on genome fraction. SPAdes can insert previous-K contigs
    // unconditionally because it fills coverage from a separate read stream; here the
    // count IS the coverage, so a k-mer admitted at the cutoff reads as error-level to
    // every rule downstream and is pruned. TESSERACT_TRUSTED_CARRY=1 selects it anyway.
    const bool kCarryWeighted = !env::on("TESSERACT_TRUSTED_CARRY", false);
    if (mateWords_.any() && env::integer("TESSERACT_MATE_JOIN", 0) == 1) {
        SequenceStore molecules = mateWords_.texts(reads_, k, opt_.threads);
        std::fprintf(stderr, "  k=%-3d [mate-words] molecules=%zu words=%zu\n", k, molecules.size(),
                     static_cast<size_t>(molecules.totalBases()) - molecules.size() * static_cast<size_t>(k - 1));
        counter.setMolecules(std::move(molecules));
        counter.setWitnesses(&mateWords_);
    }
    if (kCarryWeighted) {
        counter.count(reads_, carryOver, carryWeight);
        if (env::integer("TESSERACT_LABEL_READS_ONLY", 0) == 1) labelDepth_.setCarried(carryOver, k, carryWeight);
    } else {
        counter.count(reads_, {}, 0);
    }

    if (counter.exceededMemory()) {
        char buf[512];
        std::snprintf(buf, sizeof(buf),
                      "ran out of the memory budget (%.1f GB) while counting %d-mers. "
                      "Raise it with --max-memory, raise the abundance cutoff with -c, "
                      "drop the largest k with -k, or use --mode fast",
                      static_cast<double>(opt_.maxMemoryBytes) / 1073741824.0, k);
        error = buf;
        return false;
    }

    KmerTable solid;   // given back as soon as the graph is built
    counter.setWeakKmers(&reads_, weakKmerMode(), weakErrorRates_);
    counter.setTableByReference(true);
    counter.extractSolid(opt_.forcedCutoff ? opt_.forcedCutoff : (k <= onceWords_ ? 1u : 0u), solid);
    if (weakErrorRates_.all <= 0) weakErrorRates_ = counter.weakErrorRates();   // --no-correct: the first rung measures them
    const CountingStats& cs = counter.stats();
    if (wantReadsOnly) readsOnlyHist = cs.readsOnlyHistogram;
    // fix 1 (1.4-dev): a junction the previous rung formed across a short word shared by two
    // loci has no read support at this k and is solid only through the carry weight. Mode 0
    // (flag unset) is a dry run that changes nothing; see carry_gate.h. The counter line is
    // printed on every rung, zeros included.
    {
        // TESSERACT_CARRY_GATE_MAX_K (0 = no limit, the released rule): above this k the gate only
        // counts. An experiment: which k withholds good junctions.
        const int gateMaxK = static_cast<int>(env::integer("TESSERACT_CARRY_GATE_MAX_K", 0));
        int linkMode = 0;
        if constexpr (kMeta) linkMode = links::mode();
        const int gateMode = (gateMaxK > 0 && k > gateMaxK)
                                 ? 0 : fixflags::fixLevel("TESSERACT_FIX_CARRY_READ_GATE", 2);
        CarryGateStats gs;
        if (kCarryWeighted && carryWeight > 0 && !carryOver.empty()) {
            // TESSERACT_LADDER_LEARN (ladder_learn.h): what the gate would withhold is first shown to the reads as sequenced.
            const long long learnMode = env::integer("TESSERACT_LADDER_LEARN", 0);
            CarryJudge judge;
            if (learnMode != 0)
                judge = [&](const std::vector<CarryRun>& runs) {
                    return ladder::judge(reads_, carryOver, runs, k, finalK_, opt_.threads, learnMode == 1, opt_.verbose, ladderModel_);
                };
            // TESSERACT_LINK_SHOWN (carry_gate.h): what rests on a link of the first graph has to be shown by somebody.
            LinkQuestion link;
            if constexpr (kMeta) if (linkMode != 0 && firstK_ < k) {
                link.first = firstK_;
                link.act = links::acts(linkMode);
                link.shown = [&](const std::vector<Kmer>& words, int length) {
                    if (reads_.paired() && !mateWords_.any() && !linkMates_) {
                        linkMates_.reset(new MateWords());
                        linkMates_->find(reads_, opt_.threads);
                    }
                    return links::shown(reads_, mateWords_.any() || !linkMates_ ? mateWords_ : *linkMates_, words, length, opt_.threads);
                };
                if (linkMode == 3) {
                    link.settled = &linksGiven_;
                    link.fork = linkOdds_.learned ? 0 : graph.k() - 1;       // the graph of the step before, whose contigs these are
                    link.weigh = [&](const LinkExamples& e) {
                        // What a quality is worth in this library: the judge has learned it if the gate asked him before.
                        if (!linkOdds_.learned)
                            linkOdds_.err = (ladderModel_.controls > 0 ? ladderModel_ : ladder::learn(reads_, carryOver, static_cast<size_t>(std::max(k, finalK_)) - 1, opt_.threads)).err;
                        return linkodds::giveBack(reads_, mateWords_.any() || !linkMates_ ? mateWords_ : *linkMates_, e, k, evidencestage::price(), linkOdds_, opt_.threads, opt_.verbose);
                    };
                }
            }
            gs = gateCarryOnlyJunctions(carryOver, solid, k, carryWeight, cs.cutoff, gateMode, judge, opt_.threads, link);
            if constexpr (kMeta) if (opt_.verbose && link.first > 0) links::log(gs, k, link.first, link.act && gateMode > 0);
        }
        if (opt_.verbose) {
            std::fprintf(stderr,
                         "  k=%-3d [carrygate] enabled=%d mode=%d carriedKmers=%zu readAbsent=%zu "
                         "runs=%zu runsTooLong=%zu runsNoCompetitor=%zu candidates=%zu "
                         "runsGated=%zu kmersWithheld=%zu\n",
                         k, gateMode > 0 ? 1 : 0, gateMode, gs.carriedKmers, gs.readAbsent,
                         gs.runs, gs.runsTooLong, gs.runsNoCompetitor, gs.candidates,
                         gs.runsGated, gs.kmersWithheld);
        }
    }
    // Trusted carry-over, after the cutoff has been fixed by the reads alone. A k-mer the
    // reads already vouched for keeps its measured depth; one they never produced enters at
    // the cutoff, present but claiming no more depth than the bar it was excused from.
    if (!kCarryWeighted && !carryOver.empty()) {
        const uint32_t floorCount = std::max<uint32_t>(1, cs.cutoff);
        it.carryOverRescued = counter.addTrusted(carryOver, solid, floorCount);
        if (opt_.verbose && it.carryOverRescued) {
            std::fprintf(stderr,
                         "  k=%-3d carry  %s k-mers from %zu carried contigs entered below "
                         "the cutoff of %u\n",
                         k, util::commify(static_cast<long long>(it.carryOverRescued)).c_str(),
                         carryOver.size(), cs.cutoff);
        }
    }
    // TESSERACT_ROUTE_LADDER: the roads the solver settled at earlier steps. A word the reads do not show at this k enters
    // with the depth its road should have here.
    if (!roads_.empty() && env::integer("TESSERACT_ROUTE_LADDER", 0) == 1 && env::integer("TESSERACT_ROUTE_SOLVER", 0) == 1) {
        size_t added = 0;
        for (const knots::Road& r : roads_)
            added += counter.addTrusted({r.text}, solid, std::max<uint32_t>(std::max<uint32_t>(1, cs.cutoff), static_cast<uint32_t>(std::lround(r.copies * cs.peakCoverage))));
        std::fprintf(stderr, "[route-solver-ladder] k=%d roads=%zu words_added=%zu\n", k, roads_.size(), added);
    }
    it.countSeconds = t.elapsed();
    it.totalKmers = cs.totalKmers;
    it.distinctKmers = cs.distinctKmers;
    it.solidKmers = cs.solidKmers;
    it.cutoff = cs.cutoff;
    it.peakCoverage = cs.peakCoverage;
    // The histogram tail is mostly empty; keep enough to show the error
    // shoulder and the coverage peak.
    const size_t histCap = std::min<size_t>(cs.histogram.size(),
                                            static_cast<size_t>(cs.peakCoverage * 4) + 50);
    it.countHistogram.assign(cs.histogram.begin(),
                             cs.histogram.begin() + static_cast<long>(histCap));

    if (opt_.verbose) {
        std::fprintf(stderr, "  k=%-3d count %.1fs  distinct=%s solid=%s cutoff=%u peak=%.1f\n",
                     k, it.countSeconds,
                     util::commify(static_cast<long long>(cs.distinctKmers)).c_str(),
                     util::commify(static_cast<long long>(cs.solidKmers)).c_str(),
                     cs.cutoff, cs.peakCoverage);
    }
    if (solid.size() == 0) {
        error = "no solid k-mers at k=" + std::to_string(k) +
                "; coverage may be too low or the cutoff too aggressive";
        return false;
    }

    t.reset();
    graph = UnitigGraph::build(solid, k, opt_.threads);
    solid = KmerTable();
    graph.compact();
    util::giveBackMemory();
    it.graphSeconds = t.elapsed();
    it.unitigsBuilt = graph.liveCount();
    it.lengthBuilt = graph.totalLength();
    it.n50Built = graph.n50();
    if (opt_.verbose) {
        std::fprintf(stderr, "  k=%-3d graph %.1fs  ", k, it.graphSeconds);
        graph.stats("built", true);
    }
    // Dead ends BEFORE any cleaning. The per-round counter only reports what the graph
    // looks like after simplify() has already run, so a rising count there cannot be told
    // apart from a graph that was fragmented in the first place. Deleting an INTERIOR
    // unitig creates two dead ends, and removeLocallyWeak/removeErroneousConnections have
    // no dead-end guard -- only filterByReadDepth does. This baseline is what says whether
    // the breaks are in the data or in our own cleaning.
    it.deadEndsBuilt = graph.totalDeadEnds();
    if (opt_.verbose) {
        std::fprintf(stderr, "  k=%-3d deadends before cleaning: %zu\n", k, it.deadEndsBuilt);
    }

    meanCoverage = cs.peakCoverage > 0 ? cs.peakCoverage : graph.medianCoverage();
    // First rung is counted without carry-over, so its peak is the honest library
    // coverage and the only safe basis for projecting the thinner rungs.
    if (basePeak_ <= 0 && carryOver.empty() && cs.peakCoverage > 0) {
        basePeak_ = cs.peakCoverage;
        baseK_ = k;
    }
    // v1.8 PORT 5.9: the connection / long-tip bound fitted from the reads-only histogram, judged
    // against the depth the library projects (guard), else the previous rung's ratio, else the
    // 1.7.0 clamp. Default off: ecBound is cs.errorThreshold, as before.
    double ecBound = cs.errorThreshold;
    if (ecBoundOn && readsOnlyUnavailable) {
        // The main histogram carries the weight-4 contigs: fitting it would inflate the valley
        // and the mean. Do without the fit: the previous rung's ratio, else the 1.7 clamp.
        const bool prev = ecBoundRatio_ > 0 && basePeak_ > 0;
        if (prev) {
            double reference = basePeak_;
            if (baseK_ > 0 && k != baseK_) {
                const double L = static_cast<double>(reads_.maxReadLength());
                const double num = L - static_cast<double>(k) + 1.0, den = L - static_cast<double>(baseK_) + 1.0;
                if (num > 0 && den > 0) reference = basePeak_ * num / den;
            }
            ecBound = ecBoundRatio_ * reference;
        }
        if (opt_.verbose) {
            std::fprintf(stderr, "  k=%-3d [ec_bound] reads-only count unavailable (memory): fit skipped, used=%s bound=%.2f\n",
                         k, prev ? "previous_ratio" : "clamp_1.7", ecBound);
        }
    } else if (ecBoundOn) {
        const std::vector<uint64_t>& h = readsOnlyHist.empty() ? cs.histogram : readsOnlyHist;
        double readsPeak = 0, readsClamp = 0;
        KmerCounter::chooseCutoff(h, readsPeak, &readsClamp);
        double reference = readsPeak;
        if (basePeak_ > 0 && baseK_ > 0 && k != baseK_) {
            const double L = static_cast<double>(reads_.maxReadLength());
            const double num = L - static_cast<double>(k) + 1.0, den = L - static_cast<double>(baseK_) + 1.0;
            if (num > 0 && den > 0) reference = basePeak_ * num / den;
        }
        const ecfit::Fit f = ecfit::fit(h, readsPeak);
        const char* used = "";
        ecBound = ecfit::chooseBound(f, reference, ecBoundRatio_, cs.errorThreshold, &used);
        // A fitted bound is a global absolute cut; on a library with GC-biased depth it can sit
        // above real low-depth sequence. Cap it at a fraction of the depth the library projects
        // (the relative guards of the connector and tip rules still apply on top).
        constexpr double kEcBoundCapFrac = 0.25;
        if (reference > 0 && ecBound > kEcBoundCapFrac * reference) {
            ecBound = kEcBoundCapFrac * reference;
            used = "fit_capped";
        }
        if (std::string(used) == "fit" && reference > 0) ecBoundRatio_ = ecBound / reference;
        if (std::string(used) == "fit_capped" && reference > 0) ecBoundRatio_ = ecBound / reference;
        if (opt_.verbose) {
            std::fprintf(stderr,
                         "  k=%-3d [ec_bound] reads_only=%d valley=%zu fit=%d mean=%.2f sd=%.2f "
                         "prelim=%zu fit_bound=%.1f readsPeak=%.1f reference=%.1f used=%s bound=%.2f "
                         "(1.7 clamp %.2f)%s%s\n",
                         k, readsOnlyHist.empty() ? 0 : 1, f.valley, f.ok ? 1 : 0, f.mean, f.sd,
                         f.preliminary, f.bound, readsPeak, reference, used, ecBound, cs.errorThreshold,
                         f.ok ? "" : " why=", f.ok ? "" : f.why);
        }
    }

    // TESSERACT_LINK_SHOWN: two ends that share no more letters than the first word length are not closed here. It is the same question
    // that the gate asks of a carried link, and two pairs without odds are no better answer to it: the next step would open the ends
    // again, and what the last step closes nobody asks any more. The steps behind the ladder decide about them.
    size_t openUpTo = 0;
    if constexpr (kMeta) if (links::acts(links::mode()) && firstK_ < finalK_) openUpTo = static_cast<size_t>(firstK_);
    size_t leftOpen = 0;

    // v1.8 PORT 5.11 (TESSERACT_SPADES_EARLY_GAPCLOSE): the pair-nominated closer also before
    // simplification, on rungs with k >= 56 and on the final rung. The two-pair nomination is
    // mandatory (sequence alone on a raw graph bridged 37,685 pairs against a ceiling of 804).
    size_t earlyClosed = 0;
    if (v18a.spadesEarlyGapclose && (k >= 56 || k == finalK_)) {
        const size_t minInt = defaults::gapClose();
        const uint32_t votes = std::max<uint32_t>(2, static_cast<uint32_t>(env::integer("TESSERACT_GAPCLOSE_VOTES", 2)));
        if (minInt > 0) {
            util::Timer egt;
            size_t voted = 0, tested = 0, stubClosed = 0;
            GapNominatorStats nomStats;
            nomStats.fix = fixflags::fixLevel("TESSERACT_FIX_GAP_NOMINATOR");
            const std::set<std::pair<uint64_t, uint64_t>> nom =
                nominateGapJoins(graph, reads_, 5000, 31, votes, &voted, &nomStats, opt_.threads);
            const size_t closed = graph.closeGapsByOverlap(
                minInt, &nom, &tested, env::on("TESSERACT_GAP_SEQUENCE_COMPETITION", false),
                0 /* exact overlaps only: every error tip of a raw graph is a stub */,
                static_cast<size_t>(env::integer("TESSERACT_GAPCLOSE_STUB_MIN", 25)),
                &stubClosed, openUpTo);
            if (closed) graph.compact();
            earlyClosed = closed;
            if (opt_.verbose) {
                std::fprintf(stderr,
                             "  k=%-3d [early_gapclose] votes=%u nominated=%zu tested=%zu bridged=%zu "
                             "stubBridged=%zu %.1fs\n",
                             k, votes, nom.size(), tested, closed, stubClosed, egt.elapsed());
            }
        }
    }

    // v1.8 SC (TESSERACT_SELFCAL, TESSERACT_STRAND_*; default off): this rung's strand evidence, one
    // pass over the read store, and the library's own model fitted from it as the rounds go. With all
    // of them off nothing is built and the graph's pointer stays null.
    std::unique_ptr<selfcal::Rung> scRung;
    {
        const v18::SelfcalFlags scf = v18::selfcalFlags();
        if (scf.any()) {
            selfcal::Report& scr = selfcal::report();
            if (!scr.enabled) {
                scr.enabled = true;
                scr.cfg = scf;
                scr.bases = opt_.correctReads ? "corrected" : "original";
            }
            scRung.reset(new selfcal::Rung(scf));
            if (scRung->build(graph, reads_, opt_.threads, opt_.verbose)) graph.setSelfcal(scRung.get());
        }
    }
    t.reset();
    graph.simplify(meanCoverage, static_cast<int>(reads_.maxReadLength()), opt_.verbose,
                   opt_.bubbleCoverageLimit, opt_.simplifyRounds, &it.rounds,
                   ecBound);
    it.simplifySeconds = t.elapsed();

    // Gap closing, as its own stage after simplification -- SPAdes' late_gapcloser
    // (pipeline.cpp:175). It runs on the CLEAN graph: tips, bubbles and erroneous
    // connections are gone, so the dead ends that survive are genuine coverage holes.
    //
    // Two independent tests must both pass. The sequence test asks for an exact overlap of
    // [minIntersection, k-2] bases -- the missing bases are already carried in the two
    // flanks' terminal overhangs, so nothing is invented. The paired test asks two read
    // pairs to vouch for that specific pair of ends. Neither alone is sufficient: measured
    // here, sequence alone on a raw graph bridged 37,685 pairs against a ceiling of 804.
    // 1.7.0: on by default (src/defaults.h); TESSERACT_GAPCLOSE=0 restores 1.6.2.
    const size_t kGapCloseMinInt = defaults::gapClose();
    const uint32_t kGapCloseVotes = static_cast<uint32_t>(env::integer("TESSERACT_GAPCLOSE_VOTES", 2));
    const bool gapSequenceCompetition = env::on("TESSERACT_GAP_SEQUENCE_COMPETITION", false);
    // Stub-tolerant second pass (graph.h), 3 by default since 1.7.0; 0 = exact only. On thin libraries the two dead ends of a
    // coverage dropout overlap by 60-97 bases but one usually ends in a 1-2 base error stub;
    // measured over 18 isolates at 13-20x, 42% of the contig-splitting gaps were such pairs and
    // 99% of their trimmed overlaps matched where SPAdes, whose graph never breaks there, joins.
    const size_t kGapCloseStub = defaults::gapCloseStub();
    const size_t kGapCloseStubMin = static_cast<size_t>(env::integer("TESSERACT_GAPCLOSE_STUB_MIN", 25));
    // fix 15 (1.4-dev): the gap closer reports on EVERY rung once it is configured, zeros
    // included, and says so when it is off -- a rung with nothing to close used to print
    // nothing, which a log from a binary without the feature cannot be told apart from.
    // The legacy "gap close:" line keeps its format (its second number is every end-pair
    // with at least one vote); [gapclose] adds the pairs that actually met the vote floor.
    // stderr only.
    if (kGapCloseMinInt > 0) {
        util::Timer gt;
        size_t voted = 0, tested = 0, closed = 0, nominated = 0, stubClosed = 0;
        GapNominatorStats nomStats;
        nomStats.fix = fixflags::fixLevel("TESSERACT_FIX_GAP_NOMINATOR");
        if (kGapCloseVotes > 0) {
            const std::set<std::pair<uint64_t, uint64_t>> nom =
                nominateGapJoins(graph, reads_, 5000, 31, kGapCloseVotes, &voted, &nomStats,
                                 opt_.threads);
            nominated = nom.size();
            closed = graph.closeGapsByOverlap(kGapCloseMinInt, &nom, &tested, gapSequenceCompetition,
                                              kGapCloseStub, kGapCloseStubMin, &stubClosed, openUpTo, &leftOpen);
        } else {
            closed = graph.closeGapsByOverlap(kGapCloseMinInt, nullptr, &tested, gapSequenceCompetition, 0, 25, nullptr, openUpTo, &leftOpen);
        }
        if (closed) graph.compact();
        it.gapsClosed = closed + earlyClosed;
        if (opt_.verbose) {
            std::fprintf(stderr,
                         "  k=%-3d gap close: %zu bridged from %zu nominated end-pairs "
                         "(%zu overlaps tested), %.1fs\n",
                         k, closed, voted, tested, gt.elapsed());
            const bool orientedOn = env::on("TESSERACT_GAP_ORIENTED", false);
            std::fprintf(stderr,
                         "  k=%-3d [gapclose] minInt=%zu votes=%u oriented=%d competition=%d "
                         "nominatorFix=%d voted=%zu nominated=%zu tested=%zu bridged=%zu "
                         "tips=%zu walked=%zu ambiguousKmers=%zu strandRejects=%zu\n",
                         k, kGapCloseMinInt, kGapCloseVotes, orientedOn ? 1 : 0,
                         gapSequenceCompetition ? 1 : 0, nomStats.fix, voted, nominated, tested,
                         closed, nomStats.tips, nomStats.walked, nomStats.ambiguousKmers,
                         nomStats.strandRejects);
            // Printed only when the stub pass is configured, so default logs are unchanged.
            if (kGapCloseStub > 0)
                std::fprintf(stderr, "  k=%-3d [gapclose-stub] maxStub=%zu minOverlap=%zu bridged=%zu\n",
                             k, kGapCloseStub, kGapCloseStubMin, stubClosed);
            if (openUpTo > 0)
                std::fprintf(stderr, "  k=%-3d [link-shown] gap closer: %zu pairs of ends that share at most %zu letters are left to the later steps\n", k, leftOpen, openUpTo);
        }
    } else if (opt_.verbose) {
        std::fprintf(stderr, "  k=%-3d [gapclose] off nominatorFix=%d\n", k,
                     fixflags::fixLevel("TESSERACT_FIX_GAP_NOMINATOR"));
    }
    // v1.8 SPAdes ports that act after gap closing, as SPAdes' "simplification cleanup" does
    // (the port specification 5.7 and 5.6; src/graph.h): TESSERACT_SPADES_CLEANUP clips tips and pops bubbles
    // again on the graph the gap closer left, with simplify()'s rules at their full values;
    // TESSERACT_SPADES_ISOLATED_FINAL then drops short isolated unitigs by length alone. Both
    // default off: with neither set the call returns at once, touches nothing and prints nothing.
    graph.simplifyAfterGapClose(meanCoverage, static_cast<int>(reads_.maxReadLength()), opt_.verbose,
                                opt_.bubbleCoverageLimit, ecBoundOn ? ecBound : cs.errorThreshold);
    if (scRung) {
        // The ladder curve of the report: the final rung only, on a copy of the graph.
        if (k == finalK_) selfcal::runLadder(graph, *scRung, static_cast<int>(reads_.maxReadLength()), meanCoverage);
        scRung->finish(graph, opt_.verbose);
        graph.setSelfcal(nullptr);
        scRung.reset();
    }
    // fix 28 (1.4-dev): hairpin links kept or dropped by compaction on this rung's graph.
    if (opt_.verbose) {
        std::fprintf(stderr, "  k=%-3d [hairpin_keep] enabled=%d kept=%zu dropped=%zu\n", k,
                     graph.keepHairpins() ? 1 : 0, graph.hairpinsKept(), graph.hairpinsDropped());
    }
    it.unitigsFinal = graph.liveCount();
    it.lengthFinal = graph.totalLength();
    it.n50Final = graph.n50();
    it.medianCoverage = graph.medianCoverage();
    if (opt_.verbose) {
        std::fprintf(stderr, "  k=%-3d simplify %.1fs  ", k, it.simplifySeconds);
        graph.stats("simplified", true);
    }
    return true;
}

void Assembler::noteMemory(const char* step) {
    const long long peak = util::processPeakBytes();             // of this process: a run before a save point had a limit of its own
    if (memoryNoted_ || opt_.maxMemoryBytes <= 0 || peak <= opt_.maxMemoryBytes) return;
    memoryNoted_ = true;
    std::fprintf(stderr, "      warning: memory limit: %s were in use up to %s, more than the %s of --max-memory. Only "
                         "the counting of k-mers is stopped by the limit, so the run goes on\n",
                 util::humanBytes(static_cast<double>(peak)).c_str(), step, util::humanBytes(static_cast<double>(opt_.maxMemoryBytes)).c_str());
}

bool Assembler::run(std::string& error) {
    util::Timer total;
    selfcal::resetReport();   // v1.8 SC: nothing of an earlier run in this process
    report_.version = ts::kVersion;
    report_.mode = runModeName(opt_.mode);
    report_.metagenome = opt_.metagenome;
    report_.threads = opt_.threads;
    {
        std::time_t tt = std::time(nullptr);
        std::tm tmv{};
        localtime_r(&tt, &tmv);
        char buf[64];
        std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &tmv);
        report_.startedAt = buf;
    }
    for (const Library& l : opt_.libraries) {
        if (!l.r1.empty()) report_.inputFiles.push_back(l.r1);
        if (!l.r2.empty()) report_.inputFiles.push_back(l.r2);
    }
    // emission fix switches: a malformed value would otherwise run as a silent null arm.
    if (!emitfix::validate(error)) return false;
    emitfix::logSummary();

    // Phase 2 emit-B (p2_emitb.h; every flag default off). The provenance hashes run on a
    // background thread from here, so hashing the read files overlaps the assembly. Under the
    // developer fork batch they run at the end instead (no thread may be alive across fork()).
    p2::EmitBState p2state;
    p2state.opt = p2::EmitBOptions::fromEnv();
    p2::ProvenanceInput p2provIn;
    p2::ProvenanceJob p2prov;
    if (p2state.opt.provenance) {
        for (size_t li = 0; li < opt_.libraries.size(); ++li) {
            const Library& l = opt_.libraries[li];
            const bool pairLib = !l.r2.empty() || l.interleaved;
            if (!l.r1.empty()) p2provIn.inputs.push_back({l.interleaved ? "--12" : (pairLib ? "-1" : "-s"), l.r1});
            if (!l.r2.empty()) p2provIn.inputs.push_back({"-2", l.r2});
        }
        p2provIn.namedFiles = {{"model", opt_.organismModelPath}, {"--qc", opt_.qcPath},
                               {"--is-panel", opt_.isPanelPath}, {"--is-sites", opt_.isSitesPath}};
        p2provIn.defaultsLine = defaults::line(opt_.tieRatio);
        p2provIn.mode = runModeName(opt_.mode);
        if (!env::isSet("TESSERACT_DEV_FORK_BATCH")) p2prov.start(p2provIn);
    }

    // Check the output directory is usable before spending the run on it. This
    // is checked here rather than at the final stage, so a run that cannot
    // write its output fails before it spends the time to produce one.
    if (!util::makeDirs(opt_.outDir)) {
        error = "cannot create output directory " + opt_.outDir;
        return false;
    }
    const util::DirHold hold(opt_.outDir);
    if (hold.refused()) {
        error = "another run is writing into " + opt_.outDir + ": choose another output directory";
        return false;
    }
    if (memplan::lean()) readsplace::folder(opt_.outDir);
    else readsplace::none();
    // The model, panel and site table are not consulted until stage 4b, by which
    // point a real isolate has cost several minutes of read loading, correction
    // and de Bruijn iteration. A path that cannot be opened is knowable now.
    if (opt_.organismModelPath.empty() &&
        (!opt_.isPanelPath.empty() || !opt_.isSitesPath.empty())) {
        error = "--is-panel and --is-sites are only consulted while joining with a model; "
                "add --model FILE, or drop them";
        return false;
    }
    const std::pair<const char*, const std::string*> namedInputs[] = {
        {"--model", &opt_.organismModelPath},
        {"--is-panel", &opt_.isPanelPath},
        {"--is-sites", &opt_.isSitesPath},
    };
    for (const auto& named : namedInputs) {
        if (named.second->empty()) continue;
        std::FILE* probe = std::fopen(named.second->c_str(), "rb");
        if (!probe) {
            error = std::string("cannot open ") + named.first + " file: " + *named.second;
            return false;
        }
        std::fclose(probe);
    }
    {
        const std::string probe = opt_.outDir + "/.tesseract_write_test";
        std::FILE* f = std::fopen(probe.c_str(), "w");
        if (!f) {
            error = "output directory is not writable: " + opt_.outDir;
            return false;
        }
        std::fclose(f);
        std::remove(probe.c_str());
    }

    // v1.8 decision ledger (src/ledger.h; TESSERACT_LEDGER, default OFF: no file is created and
    // every ledger::graph / ledger::join / ledger::note call in the engine returns at once).
    // Opened here, as soon as the output directory is known to be writable, so that every rung's
    // decisions land in <outdir>/decisions.tsv; closed when run() returns, on every path. It is
    // not opened under the developer fork batch: a stream open across fork() would be flushed
    // once per child.
    struct LedgerScope {
        bool on = false, closed = false;
        ~LedgerScope() { close(); }
        void close() {
            if (closed) return;
            closed = true;
            // v1.8 SC: the decision-matrix audit writes through the ledger, so it closes first.
            const std::string dmLine = dmaudit::close();
            if (!dmLine.empty()) std::fprintf(stderr, "%s\n", dmLine.c_str());
            const size_t rows = ledger::close();
            if (on) {
                const ledger::Closed& c = ledger::lastClosed();
                std::fprintf(stderr, "[ledger] rows=%zu file=%s", rows, c.path.c_str());
                if (c.gzipped) std::fprintf(stderr, " gzip bytes=%zu", c.bytes);
                if (!c.histogram.empty()) std::fprintf(stderr, " rules: %s", c.histogram.c_str());
                std::fprintf(stderr, "\n");
            }
        }
    } ledgerScope;
    const v18::Hooks v18hooks = v18::hooks();
    if (v18hooks.ledger && env::isSet("TESSERACT_DEV_FORK_BATCH")) {
        std::fprintf(stderr, "[ledger] off: TESSERACT_LEDGER is not honoured under TESSERACT_DEV_FORK_BATCH\n");
    } else if (ledger::open(opt_.outDir)) {
        ledgerScope.on = true;
        ledger::note("version", ts::kVersion);
        ledger::note("command", opt_.commandLine);
        for (const auto& flag : v18::effective()) ledger::note(flag.first, flag.second);
        // WP-R part C join guards: noted only when on, so a ledger without them is unchanged.
        for (const auto& flag : v18::joinGuardEffective())
            if (flag.second != "0") ledger::note(flag.first, flag.second);
        {   // v1.8 SC: the strand switches and tunables, noted only when a switch is on
            const v18::SelfcalFlags scn = v18::selfcalFlags();
            if (scn.any()) {
                ledger::note("TESSERACT_STRAND_BUBBLES", scn.bubbles ? "1" : "0");
                ledger::note("TESSERACT_STRAND_TIPS", scn.tips ? "1" : "0");
                ledger::note("TESSERACT_STRAND_EC", scn.ec ? "1" : "0");
                ledger::note("TESSERACT_STRAND_ABS_VETO", scn.absVeto ? "1" : "0");
                ledger::note("TESSERACT_STRAND_MODE", scn.additive ? "additive" : "veto");
                char nb[160];
                std::snprintf(nb, sizeof(nb), "floor=%g err=%g und=%g tip_cap=%g ec_cap=%g cap=%lld", scn.floorRatio, scn.errRatio,
                              scn.undRatio, scn.tipCap, scn.ecCap, scn.cap);
                ledger::note("selfcal_tunables", nb);
            }
        }
        // v1.8 evaluation-completion flags: likewise noted only when on.
        for (const auto& flag : v18::evalEffective())
            if (flag.second != "0") ledger::note(flag.first, flag.second);
    }
    {   // v1.8 SC: the decision-matrix audit (TESSERACT_DM=audit; needs the ledger)
        std::string dmNotice;
        dmaudit::open(opt_.outDir, &dmNotice);
        if (!dmNotice.empty()) std::fprintf(stderr, "%s\n", dmNotice.c_str());
    }

    // Check the model is a model before touching a single read. The full load happens after
    // the k-mer ladder, so that its hundreds of megabytes are not resident through the
    // memory-heaviest stage -- but that also means an unusable model went undiagnosed until
    // read loading, error correction and the whole ladder had already run. On a clinical
    // isolate that is minutes spent to be told the file was a truncated download.
    if (!opt_.organismModelPath.empty()) {
        std::string mErr;
        if (!OrganismModel::checkHeader(opt_.organismModelPath, mErr)) {
            error = mErr;
            return false;
        }
    }

    dev::ForkBatch diagnosticBatch;
    if (!diagnosticBatch.prepare(opt_, error)) return false;

    size_t staleRemoved = 0;
    const auto removeOldOutputs = [&] {
        for (const char* nm : {"contigs.fasta", "contigs.fasta.tmp", "contigs.first_layer.fasta", "contigs.first_layer.fasta.tmp", "report.json",
                               "scaffolds.fasta", "scaffolds.agp", "unitigs.fasta", "assembly_graph.gfa", "report.html", "replicons.tsv", "p2_edits.tsv",
                               "ends.tsv", "p2_self_qa.tsv", "p2_self_qa.contigs.tsv",
                               "p2_self_qa.missing_hi.tsv", "p2_self_qa.absent.bed",
                               // v1.8: the evaluation's files and the graph figure, written (if
                               // at all) after this point
                               "evaluation.tsv", "evaluation.contigs.tsv", "evaluation.junctions.tsv",
                               "base_certainty.tsv", "own_copies.tsv", "cut_at_n.tsv", "gaps.tsv", "thin_contigs.fasta", "second_copies.fasta", "evaluation.disputed.tsv", "evaluation.events.tsv", "evaluation.linkage.tsv", "graph.svg"}) {
            const std::string p = opt_.outDir + "/" + nm;
            if (std::remove(p.c_str()) == 0) ++staleRemoved;
        }
        // v1.8: decisions.tsv is this run's own when the ledger is on (it has been open since
        // the start of the run); otherwise an earlier run's must not survive either.
        if (!ledger::enabled() && std::remove((opt_.outDir + "/decisions.tsv").c_str()) == 0) ++staleRemoved;
        // v1.8 SC: the compressed ledger and the matrix audit's files, likewise
        if (!ledger::enabled() && std::remove((opt_.outDir + "/decisions.tsv.gz").c_str()) == 0) ++staleRemoved;
        if (!ledger::enabled() && std::remove((opt_.outDir + "/decisions.summary.tsv").c_str()) == 0) ++staleRemoved;
        if (!dmaudit::on()) {
            for (const char* nm : {"decisions.dm_cells.tsv", "dm_objects.tsv", "dm_objects.tsv.gz"})
                if (std::remove((opt_.outDir + "/" + nm).c_str()) == 0) ++staleRemoved;
        }
    };

    // The parts of the run behind this one, and what each leaves to the next (run_state.h). A run that goes on from a save point has all of it from there.
    Between at;
    Begun begun{total, p2state, p2provIn, p2prov, v18hooks, diagnosticBatch, staleRemoved, removeOldOutputs, {ledgerScope.on, [&] { ledgerScope.close(); }}};
    startNotes_();
    if (!opt_.continueFrom.empty()) {
        save::Point from;
        if (!resume_(at, removeOldOutputs, from, error)) return false;
        switch (from) {
            case save::Point::Corrected: return ladderSteps(begun, at, error);
            case save::Point::Graph: return graphSteps(begun, at, error);
            case save::Point::Polished: return lastSteps(begun, at, error);
            case save::Point::kPoints: break;
        }
        error = "no such save point";
        return false;
    }
    lookForOldPoints_(at);
    env::forgetAsked();                      // that was no step of the run

    if (opt_.verbose) std::fprintf(stderr, "[1/7] loading reads\n");
    reads_.setQualityTrim(opt_.qtrim);
    if (!reads_.load(opt_.libraries, opt_.threads, error)) return false;
    if (reads_.size() == 0) { error = "no reads were loaded"; return false; }
    noteMemory("the loading of the reads");
    report_.reads = reads_.size();
    report_.inputBases = reads_.totalBases();
    report_.maxReadLength = reads_.maxReadLength();
    report_.paired = reads_.paired();
    report_.qualityTrimmedBases = reads_.trimmedBases();
    // fix 27: which reads held a non-ACGT base in the input. Taken now, before correction masks
    // anything, because afterwards an ambiguity bit no longer says where it came from. Only
    // built when TESSERACT_FIX_GAPFILL_SKIP_INPUT_N is on.
    std::vector<uint8_t>& inputAmbiguousReads = at.inputAmbiguousReads;
    if (emitfix::enabled(emitfix::kGapfillSkipInputN)) {
        inputAmbiguousReads = readsWithInputAmbiguity(reads_, opt_.threads);
    }
    if (opt_.verbose) {
        std::fprintf(stderr, "      %s reads, %s bases, max length %u%s  [mode: %s]\n",
                     util::commify(static_cast<long long>(reads_.size())).c_str(),
                     util::commify(static_cast<long long>(reads_.totalBases())).c_str(),
                     reads_.maxReadLength(), reads_.paired() ? ", paired" : "",
                     runModeName(opt_.mode));
        if (opt_.metagenome) std::fprintf(stderr, "[meta] asked for with --meta: this sample is assembled as a metagenome\n");
        if (reads_.trimmedBases() > 0) {
            const double pct = 100.0 * static_cast<double>(reads_.trimmedBases()) /
                               static_cast<double>(reads_.trimmedBases() + reads_.totalBases());
            std::fprintf(stderr, "      quality trimmed %s bases from 3' ends (%.1f%%, below Q%d)\n",
                         util::commify(static_cast<long long>(reads_.trimmedBases())).c_str(),
                         pct, opt_.qtrim.meanQuality);
        }
    }

    // Load the QC report before the ladder is chosen -- choosing the ladder is one of the
    // decisions it informs, and after resolveKLadder() returns it is already too late.
    //
    // A named-but-unusable report is a hard error, not a warning. The whole point of
    // passing one is that the run behaves differently because of it; silently falling back
    // to the self-derived estimates would produce a run that looks QC-guided, is not, and
    // is indistinguishable in its output from one that is.
    if (!opt_.qcPath.empty()) {
        std::string qcError;
        if (!loadLibraryQC(opt_.qcPath, qc_, qcError)) { error = qcError; return false; }
        if (opt_.verbose) {
            std::fprintf(stderr,
                         "      QC: depth %.1fx, genome %.2f Mb, error rate %.4f%%, "
                         "insert %.0f bp%s\n",
                         qc_.readDepth, qc_.genomeSize / 1e6, qc_.errorRate * 100.0,
                         qc_.insertPeak, qc_.spectrumReliable ? "" : "  [spectrum flagged unreliable]");
        }
    }
    // fix 34: an output this run does not write must not survive from an earlier run into the
    // same directory -- a gap-free run would otherwise sit beside another assembly's
    // scaffolds.fasta/.agp. Every optional name goes; the ones this run writes are rewritten.
    // They go as soon as the inputs are read: a run that is stopped half way must not leave the
    // contigs and the report of another sample in the folder as if they were its own.
    removeOldOutputs();

    // TESSERACT_GAPFILL_ORIGINAL (opt-in, src/defaults.h): the gap filler's floor-1 checks read the
    // reads as sequenced, which needs a copy of every read taken before correction. Those paths matter
    // on thin libraries; on a deep one the copy would only cost memory (805 MB at 217x on a 2.7 Mb
    // genome), so it is dropped here, before the first k-mer is counted, when the estimated depth
    // exceeds kOriginalMaxDepth. The estimate is the QC report's depth when one was given, else
    // the loaded bases over 5 Mb (the engine has no genome size of its own). The quality-aware
    // polisher, when on, keeps the copy regardless.
    // TESSERACT_TIPS wants them at any depth, but only at the end of the ladder: read from the files again there.
    bool& reloadForTips = at.reloadForTips;
    if (reads_.paired() && env::integer("TESSERACT_MATE_JOIN", 0) != 0) mateWords_.find(reads_, opt_.threads);   // the qualities are all there now
    if (reads_.hasOriginalQualities() && !quality_consensus::enabled()) {
        const bool fromQc = !opt_.qcPath.empty() && qc_.readDepth > 0;
        const double depth = fromQc ? qc_.readDepth : static_cast<double>(reads_.totalBases()) / 5e6;
        const bool keep = depth <= defaults::kOriginalMaxDepth;
        // TESSERACT_LADDER_LEARN reads them during the ladder: kept hidden from every other stage until the ladder ends.
        if (!keep && env::integer("TESSERACT_LADDER_LEARN", 0) != 0) reads_.hideOriginals();
        else if (!keep) reads_.dropOriginals();
        readsplace::laySequenced(reads_);
        reloadForTips = !keep && env::integer("TESSERACT_TIPS", 0) != 0;
        std::fprintf(stderr, "[gapfill-original] depth=%.1f source=%s max=%.0f kept=%d\n", depth,
                     fromQc ? "qc" : "bases/5Mb", defaults::kOriginalMaxDepth, keep ? 1 : 0);
    }

    const std::vector<int>& ladder = at.ladder = resolveKLadder();
    stats_.kUsed = ladder;

    const int deepVisible = static_cast<int>(env::integer("TESSERACT_DEEP_VISIBLE", 0));
    size_t& thinnedPairs = at.thinnedPairs;        // pairs DEEP_NORM masked; the library guard asks
    std::vector<uint32_t>& thinned = at.thinned;   // TESSERACT_DEEP_VISIBLE=1: their reads, hidden rather than lost
    DeepHold& deepHold = at.deepHold;              // (deep_norm.h)
    if (opt_.correctReads && !ladder.empty()) {
        // Correcting against the smallest k: short k-mers stay above the
        // abundance cutoff even in thin coverage, so the trusted set covers the
        // genome densely enough to anchor almost every read.
        const int kc = ladder.front();
        if (opt_.verbose) {
            std::fprintf(stderr, "[2/7] read error correction (k=%d, trust cutoff %s, "
                         "graph cutoff %s)\n", kc,
                         opt_.trustCutoff ? std::to_string(opt_.trustCutoff).c_str() : "auto",
                         opt_.forcedCutoff ? std::to_string(opt_.forcedCutoff).c_str() : "auto");
        }
        util::Timer t;
        KmerCounter cc(kc, opt_.threads);
        cc.setMemoryLimit(opt_.maxMemoryBytes);
        cc.count(reads_, {}, 0);
        if (cc.exceededMemory()) {
            char message[256];
            std::snprintf(message, sizeof(message),
                          "ran out of the memory budget (%.3f GB) while counting %d-mers "
                          "for read error correction; raise --max-memory or run fewer "
                          "assemblies concurrently",
                          static_cast<double>(opt_.maxMemoryBytes) / 1073741824.0, kc);
            error = message;
            return false;
        }
        KmerTable trusted;
        // A read that witnesses a dropout must not be masked there by the corrector, so its weak
        // k-mers are trusted too; and only this count, of uncorrected reads, shows the error rate.
        cc.setWeakKmers(&reads_, weakKmerMode(), {});
        cc.extractSolid(opt_.trustCutoff, trusted);
        weakErrorRates_ = cc.weakErrorRates();
        if (!foretellMemory_(cc.stats(), error)) return false;
        // Before the thinning below: what it masks was sequenced, and TESSERACT_POLISH_LOCUS lets it vote.
        if (locus::mode() != 0) reads_.rememberInput();
        // Phase 2 (p2/plasmid): DEEP_NORM thinning of ultra-deep read pairs, off unless
        // TESSERACT_DEEP_NORM > 0 (deep_norm.h). Unset, nothing is computed and no read is
        // touched; the counter line is printed either way.
        {
            const DeepNormConfig dn = deepNormConfigFromEnv();
            const DeepNormStats dns = deepNormApply(reads_, trusted, kc, opt_.threads,
                                                    cc.stats().peakCoverage, dn, &thinned);
            // TESSERACT_DEEP_FLOW: molecules of their own are thinned as far as their side branches ask for (deep_own.h).
            thinnedPairs = dns.thinnedPairs;
            if (const long long flow = env::integer("TESSERACT_DEEP_FLOW", 0); flow != 0) {
                GraphLimits limits;
                limits.readLength = static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size());
                limits.bubble = opt_.bubbleCoverageLimit;
                limits.connector = env::real("TESSERACT_CHIMERA_FACTOR", limits.connector);
                limits.floor = env::real("TESSERACT_CHIMERA_FLOOR", limits.floor);
                limits.weak = env::real("TESSERACT_LOCAL_WEAK", limits.weak);
                std::vector<uint32_t> own;
                deepFlow(reads_, flow == 1, ladder, kc, trusted, cc.stats().histogram, limits, opt_.threads, opt_.maxMemoryBytes, thinned, own);
                ownDepth_.addLeftOut(reads_, own, trusted, kc, cc.stats().peakCoverage, opt_.threads);
                if (flow == 1) {
                    thinnedPairs = 0;
                    for (const uint32_t r : thinned) thinnedPairs += reads_.hasMate(r) && !(r & 1);
                }
            }
            // They were sequenced, so the depth that is printed counts them (label_depth.h).
            labelDepth_.addLeftOut(reads_, thinned, trusted, kc, cc.stats().peakCoverage, opt_.threads);
            if (deepVisible == 1) {
                deepHold.hide(reads_, thinned);
            } else {
                for (const uint32_t r : thinned) reads_.maskRange(r, 0, reads_.length(r));
                std::vector<uint32_t>().swap(thinned);
            }
            if (dn.enabled() && opt_.verbose) {
                // The line of the dn7 and b3b6d41 binaries, unchanged.
                std::fprintf(stderr, "  [deep_norm] sel=%.1f target=%.1f peak=%.1f "
                                     "candidates=%zu dropped=%zu\n",
                             dn.sel, dn.target, dns.peak, dns.candidates(), dns.dropped());
            }
            deepNormPrintCounts(stderr, dn, dns);
        }
        // Default-off experiment: preserve pairing and rescue only retained
        // ACGT bases independently corroborated by the overlapping mate.
        const bool mateRescue = env::on("TESSERACT_MATE_RESCUE", false);
        std::vector<uint32_t> maskedReadIds;
        onceWords_ = static_cast<int>(env::integer("TESSERACT_ONCE_WORDS", 0));
        if (const long long flow = env::integer("TESSERACT_DEPTH_FLOW", 0); flow != 0) {
            // Weighed in open ends, from this library alone (depth_flow.h).
            const depthflow::Forecast f = depthflow::forecast(cc.stats().histogram, reads_, trusted, kc, weakErrorRates_, opt_.threads);
            if (flow == 1 && f.start) {
                onceWords_ = 127;
                ::setenv("TESSERACT_THIN_LETTERS", "1", 0);
                ::setenv("TESSERACT_THIN_PLACES", "1", 0);
                ::setenv("TESSERACT_PEAK_VALLEY", "1", 0);
            }
            depthflow::log(f, flow, onceWords_);
        }
        JudgedMask judged;
        judged.on = onceWords_ > 0 && env::on("TESSERACT_JUDGED_MASK", false);
        judged.wrongBase = weakErrorRates_.all;
        judged.floor = std::max<uint32_t>(2, cc.stats().cutoff);
        const bool sharedErrors = env::on("TESSERACT_SHARED_ERRORS", false);
        LetterRates letters;
        if (judged.on || sharedErrors) letters = learnLetters(reads_, trusted, kc, opt_.threads, weakErrorRates_.all);
        judged.letters = &letters;
        std::vector<HiddenStretch> hidden;
        const bool lastWitness = judged.on && env::on("TESSERACT_LAST_WITNESS", false);
        if (lastWitness) judged.hidden = &hidden;
        report_.correction = correctReads(reads_, trusted, kc, opt_.threads, onceWords_ > 0 ? UINT32_MAX : opt_.minMaskRun,
                                          mateRescue ? &maskedReadIds : nullptr, judged);
        if (sharedErrors) {
            const SharedErrors se = rewriteSharedErrors(reads_, trusted, kc, opt_.threads, letters, judged.floor);
            std::fprintf(stderr, "  [shared-errors] places=%zu wrong=%zu letters=%zu versions=%.2e chance=%.4g hot=%.4g one_way=%.3f joins=%.3g beside=%d best_letter=%.2e worst_letter=%.2e seconds=%.1f\n",
                         se.places, se.wrong, se.letters, se.versions, se.chance, se.hot, se.oneWay, se.joins, letters.width, letters.least(), letters.most(), se.seconds);
        }
        trusted = KmerTable();                              // nobody asks it any more
        util::giveBackMemory();
        if (lastWitness) {
            KmerCounter visible(kc, opt_.threads);
            visible.setMemoryLimit(opt_.maxMemoryBytes);
            visible.count(reads_, {}, 0);
            LastWitness w;
            if (!visible.exceededMemory()) {
                KmerTable seen;
                visible.extractSolid(1, seen);
                w = giveBackLastWitness(reads_, hidden, seen, kc, opt_.threads, [&](size_t r, std::vector<double>& rate) { letters.of(reads_, r, rate); });
                report_.correction.basesMasked -= std::min(report_.correction.basesMasked, w.own + w.shown);
            }
            std::fprintf(stderr, "  [last-witness] stretches=%zu known=%zu elsewhere=%zu unread=%zu taken=%zu given=%zu own_letters=%zu shown_letters=%zu seconds=%.1f%s\n",
                         w.stretches, w.known, w.elsewhere, w.unread, w.taken, w.given, w.own, w.shown, w.seconds, visible.exceededMemory() ? " skipped=memory" : "");
        }
        if (mateRescue) {
            const MateRescueStats rescued = rescueMateOverlaps(reads_, maskedReadIds);
            // Report residual masking, so report.json reflects what the graph
            // actually receives rather than the earlier correction-only mask.
            report_.correction.basesMasked -= rescued.basesRescued;
            if (opt_.verbose) {
                std::fprintf(stderr,
                             "      mate rescue: %zu bases in %zu reads, %zu overlaps "
                             "from %zu masked pairs (%zu ambiguous)\n",
                             rescued.basesRescued, rescued.readsRescued,
                             rescued.overlapsAccepted, rescued.pairsExamined,
                             rescued.ambiguousOverlaps);
            }
        }
        if (mateWords_.any() && env::integer("TESSERACT_MATE_JOIN", 0) == 1) {
            const MateWords::Settled s = mateWords_.settle(reads_, opt_.threads);
            report_.correction.basesMasked -= std::min(report_.correction.basesMasked, s.givenBack);
            std::fprintf(stderr, "  [mate-letters] given_back=%zu changed=%zu open=%zu\n", s.givenBack, s.changed, s.open);
        }
        report_.correctionSeconds = t.elapsed();
        report_.correctionK = kc;
        report_.correctionRun = true;
        if (opt_.verbose) {
            std::fprintf(stderr,
                         "      %s bases corrected in %s reads (%s had no trusted anchor), %.1fs\n",
                         util::commify(static_cast<long long>(report_.correction.basesCorrected)).c_str(),
                         util::commify(static_cast<long long>(report_.correction.readsCorrected)).c_str(),
                         util::commify(static_cast<long long>(report_.correction.readsUncorrectable)).c_str(),
                         report_.correctionSeconds);
            // Masking removes bases from every later stage, so it has to be
            // visible: a run that silently drops a large share of the data
            // would otherwise look like a clean assembly at low coverage.
            if (report_.correction.basesMasked > 0) {
                std::fprintf(stderr, "      %s bases masked as unvouchable (%.2f%% of input)\n",
                             util::commify(
                                 static_cast<long long>(report_.correction.basesMasked)).c_str(),
                             100.0 * static_cast<double>(report_.correction.basesMasked) /
                                 static_cast<double>(reads_.totalBases()));
            }
        }
    } else {
        // 1.4-dev (A2): the fix 30 counter correctReads() prints on every call, idle form for a
        // run without read correction (--no-correct), so the flag's line is on every run.
        // p2/plasmid: DEEP_NORM runs inside read correction; idle form of its counter line.
        deepNormPrintCounts(stderr, deepNormConfigFromEnv(), DeepNormStats());
        std::fprintf(stderr, "  [ec_cap_mask] enabled=%d capTruncatedWalks=0 capStops=0 "
                             "basesMaskedAtCap=0\n",
                     fixflags::fixLevel("TESSERACT_FIX_EC_CAP_MASK") > 0 ? 1 : 0);
    }

    // If no rung is shorter than the longest read, every iteration below is
    // skipped and the run would finish "successfully" with an empty assembly.
    // Quality trimming makes that reachable from ordinary mistakes -- a
    // Phred+64 file read as Phred+33, or a --qtrim-quality above the data's
    // range -- so say what happened instead of writing an empty FASTA.
    // The minimum, not the first: -k takes its values in the order given, so
    // testing front() rejected "-k 127,21" while accepting the same set as
    // "-k 21,127", and called 127 the smallest k while doing it.
    const int smallest = ladder.empty() ? 0 : *std::min_element(ladder.begin(), ladder.end());
    if (ladder.empty() || smallest >= static_cast<int>(reads_.maxReadLength())) {
        char buf[512];
        if (reads_.trimmedBases() > 0) {
            std::snprintf(buf, sizeof(buf),
                          "after quality trimming the longest read is %u bp, shorter than the "
                          "smallest k (%d), so there is nothing to assemble. %s bases (%.1f%%) "
                          "were trimmed -- if that seems too many, the file may be Phred+64 "
                          "(TesserACT assumes Phred+33) or --qtrim-quality may be set too high; "
                          "--no-qtrim disables trimming entirely",
                          reads_.maxReadLength(), smallest,
                          util::commify(static_cast<long long>(reads_.trimmedBases())).c_str(),
                          100.0 * static_cast<double>(reads_.trimmedBases()) /
                              static_cast<double>(reads_.trimmedBases() + reads_.totalBases()));
        } else {
            std::snprintf(buf, sizeof(buf),
                          "the longest read is %u bp, shorter than the smallest k (%d), so there "
                          "is nothing to assemble; lower it with -k",
                          reads_.maxReadLength(), smallest);
        }
        error = buf;
        return false;
    }

    savePoint_(save::Point::Corrected, at, total.elapsed());
    return ladderSteps(begun, at, error);
}

// Between save::Point::Corrected and save::Point::Graph.
bool Assembler::ladderSteps(Begun& begun, Between& at, std::string& error) {
    const std::vector<int>& ladder = at.ladder;
    UnitigGraph& graph = at.graph;
    std::vector<std::string> carryOver;
    std::vector<std::string>& ladderReserve = at.ladderReserve;
    double meanCoverage = 0;

    // The last rung shorter than the reads is where the reported contigs come from,
    // so it is the rung whose coverage decides the carry weight for all of them.
    finalK_ = 0;
    for (int kk : ladder) {
        if (kk < static_cast<int>(reads_.maxReadLength())) finalK_ = kk;
    }
    firstK_ = finalK_;
    for (int kk : ladder) if (kk < firstK_) firstK_ = kk;

    int roadStep = 0;                                       // TESSERACT_ROUTE_LADDER
    for (const int kk : ladder) if (kk < finalK_ && kk <= knots::kLadderStep && kk >= knots::kLeastStep) roadStep = std::max(roadStep, kk);

    readsplace::laySequenced(reads_);                       // a save point has them in memory
    util::giveBackMemory();
    noteMemory("the correction of the reads");
    if (opt_.verbose) std::fprintf(stderr, "[3/7] de Bruijn iterations\n");
    for (size_t i = 0; i < ladder.size(); ++i) {
        const int k = ladder[i];
        if (k >= static_cast<int>(reads_.maxReadLength())) {
            if (opt_.verbose) {
                std::fprintf(stderr, "  k=%-3d skipped (not shorter than the reads)\n", k);
            }
            continue;
        }
        KIteration it;
        const double prevPeak = meanCoverage;   // peak from the previous, smaller k
        if (!iterate(k, carryOver, graph, meanCoverage, it, error, prevPeak)) return false;
        noteMemory("the graph building");
        report_.iterations.push_back(std::move(it));

        // TESSERACT_ROUTE_LADDER: the knots of this step are asked before the next one, which sees only the unitigs' text.
        if (k == roadStep && opt_.resolveRepeats && reads_.paired() && env::integer("TESSERACT_ROUTE_SOLVER", 0) != 0 && env::integer("TESSERACT_ROUTE_LADDER", 0) != 0) {
            const knots::Result r = askKnots(graph);
            knots::log(r, graph, static_cast<int>(env::integer("TESSERACT_ROUTE_LADDER", 0)));
            for (knots::Road& road : knots::roads(r, graph, static_cast<size_t>(finalK_))) roads_.push_back(std::move(road));
        }

        if (i + 1 < ladder.size()) {
            carryOver.clear();
            std::vector<double> covs;
            graph.toContigs(static_cast<size_t>(ladder[i + 1]) + 1, carryOver, covs);
            // Keep the substantial ones. Whatever the final graph fails to rebuild is
            // recovered from here; see rescueLadderContigs().
            if (opt_.ladderUnion) {
                for (const std::string& c : carryOver) {
                    if (c.size() >= opt_.ladderUnionMinLen) ladderReserve.push_back(c);
                }
            }
        }
    }
    if (reads_.originalsHidden()) reads_.dropOriginals();   // kept for TESSERACT_LADDER_LEARN alone; TIPS reads them again below
    reads_.dropConfidence();                                // only the rungs count weak words
    linkMates_.reset();
    linksGiven_ = {};
    util::giveBackMemory();

    savePoint_(save::Point::Graph, at, begun.total.elapsed());
    return graphSteps(begun, at, error);
}

// Between save::Point::Graph and save::Point::Polished.
bool Assembler::graphSteps(Begun& begun, Between& at, std::string& error) {
    util::Timer& total = begun.total;
    dev::ForkBatch& diagnosticBatch = begun.diagnosticBatch;
    UnitigGraph& graph = at.graph;
    const std::vector<std::string>& ladderReserve = at.ladderReserve;
    const std::vector<uint8_t>& inputAmbiguousReads = at.inputAmbiguousReads;
    const size_t& thinnedPairs = at.thinnedPairs;
    const bool& reloadForTips = at.reloadForTips;
    const int deepVisible = static_cast<int>(env::integer("TESSERACT_DEEP_VISIBLE", 0));

    const auto batchEntry = diagnosticBatch.enter(opt_, graph, reads_, total.elapsed(), error);
    if (batchEntry == dev::ForkBatch::Entry::Failed) return false;
    if (batchEntry == dev::ForkBatch::Entry::ParentComplete) {
        diagnosticBatchComplete_ = true;
        return true;
    }
    if (batchEntry == dev::ForkBatch::Entry::Child) {
        diagnosticForkChild_ = true;
        total.reset(); // A child reports only its own post-graph elapsed time.
    }

    // Experimental measurement only: no graph admission, sequence or link edits.
    // This is after the optional diagnostic fork so shared preprocessing remains
    // unchanged; its audited flag may vary independently between diagnostic arms.
    if (env::on("TESSERACT_OBSERVED_GRAPH_COVERAGE", false)) {
        const long long resident = util::currentMemoryBytes();
        if (resident <= 0 || opt_.maxMemoryBytes <= resident) {
            error = "observed coverage cannot reserve additional memory within --max-memory";
            return false;
        }
        ReadCoverageResult measured;
        util::Timer measurementTime;
        if (!measureObservedGraphCoverage(graph, reads_,
                static_cast<size_t>(opt_.maxMemoryBytes - resident), measured, error)) return false;
        // All allocation/counting checks have completed. This serial assignment
        // cannot fail part-way; zero-support carried nodes remain in the graph.
        for (size_t node = 0; node < graph.nodes.size(); ++node) {
            if (!graph.nodes[node].deleted) graph.nodes[node].coverage = measured.nodeDepths[node];
        }
        const auto& s = measured.stats;
        std::fprintf(stderr,
            "[observed graph coverage] %zu live nodes; %llu positions / %llu distinct targets; "
            "%llu matched / %llu valid corrected-read windows; %llu zero positions; "
            "%zu zero-depth nodes (%zu without valid kmers); %zu allocation bytes; %.3fs\n",
            s.liveNodes, static_cast<unsigned long long>(s.graphPositions),
            static_cast<unsigned long long>(s.distinctTargets),
            static_cast<unsigned long long>(s.matchedReadWindows),
            static_cast<unsigned long long>(s.readWindows),
            static_cast<unsigned long long>(s.zeroPositions), s.zeroDepthNodes,
            s.noValidKmerNodes, s.allocationBytes, measurementTime.elapsed());
    }

    // The reads as the steps on finished sequences go through them; packed in a file they stay there from one of these steps to the next.
    std::vector<std::shared_ptr<certainty::HeldPairs>>& onDisk = at.onDisk;

    // TESSERACT_ERROR_ISLANDS: loose pieces that are other sequence of this graph with misread letters go before anything is joined to them. Their
    // depth does not tell them from a thin place or a rare plasmid; that they are near copies does, and the reads (error_pieces.h).
    if (env::on("TESSERACT_ERROR_ISLANDS", false)) {
        std::vector<certainty::Library> files;
        for (const Library& lib : opt_.libraries) files.push_back({lib.r1, lib.r2, lib.interleaved});
        // Asked by whoever reads the library, some six times over: then they are unpacked once. Only as far as the steps before have needed more memory.
        const auto keep = [&](std::vector<certainty::Library>& of) {
            double letters = 0;
            for (const Unitig& u : graph.nodes) if (!u.deleted) letters += static_cast<double>(u.seq.size());
            if (!memplan::lean()) return keepReads(of, letters, seenThrice_, reads_, 0, "the pieces with errors");
            readsplace::begin(of, lateSample_(letters), "the pieces with errors");
            onDisk.clear();
            for (const certainty::Library& f : of) onDisk.push_back(f.packed() && f.packed()->inFile() ? f.held : nullptr);
        };
        errorpieces::log("graph", errorpieces::clearIslands(graph, files, reads_.maxReadLength(), opt_.threads, keep));
    }

    // OF (TESSERACT_DROPOUT_SINGLE=1; src/dropout_single.h): the bridges that rest on one fragment,
    // kept until contigs.fasta is written, where their weak bases are lower-cased.
    std::vector<dsingle::Junction>& singleJunctions = at.singleJunctions;
    std::vector<dsingle::Junction>& genomeJunctions = at.genomeJunctions;     // TESSERACT_STRAIN_PHASE: letters of which it is open which of two genomes has them
    // One fragment supports one join (dropout_bridge.h): shared by the stages that join dead ends while
    // TESSERACT_SINGLE_GUARD or TESSERACT_TIPS acts.
    std::set<uint64_t> spentFragments;
    std::set<uint64_t>* const oneJoin =
        env::integer("TESSERACT_SINGLE_GUARD", 0) == 1 || env::integer("TESSERACT_TIPS", 0) == 1 ? &spentFragments : nullptr;

    // TESSERACT_GAP_POSTERIOR (default 0): dead ends of the final graph that meet without a gap,
    // joined on the posterior of gap_posterior.h. Before the bridge, which would need two fragments.
    if (const int gapPosterior = static_cast<int>(env::integer("TESSERACT_GAP_POSTERIOR", 0)))
        closeGapsByPosterior(graph, reads_, opt_.threads, gapPosterior, oneJoin, &singleJunctions);
    if (reloadForTips) reads_.reloadOriginals(opt_.libraries, opt_.threads);

    // TESSERACT_DROPOUT_BRIDGE (default ON since 1.4.0, src/defaults.h; =0 turns it off; option package
    // option package BRIDGE): bridge facing dead ends
    // across read-coverage dropouts from reads that span them, once, on the final-rung
    // simplified graph, before the resolver. See dropout_bridge.h. 1.4-dev: both flags are
    // strict table flags (a malformed value stops the run at startup with exit 2, instead of
    // the package's own "disabled" line), and the counter line is printed on every run, with
    // enabled=0 and zeros when the bridge is off (OBJECTIVE A2).
    {
        const uint32_t minReads =
            static_cast<uint32_t>(env::integer("TESSERACT_DROPOUT_BRIDGE_MIN_READS", 2));
        const bool guardAsked = env::integer("TESSERACT_SINGLE_GUARD", 0) != 0;
        if ((guardAsked || env::integer("TESSERACT_DROPOUT_SINGLE", 0) != 0) && (!defaults::dropoutBridge() || minReads > 2))
            std::fprintf(stderr, "[dropout-single] warning: %s has no effect: %s\n",
                         guardAsked ? "TESSERACT_SINGLE_GUARD" : "TESSERACT_DROPOUT_SINGLE",
                         defaults::dropoutBridge() ? "TESSERACT_DROPOUT_BRIDGE_MIN_READS asks for more than two fragments"
                                                   : "the dropout bridge it extends is off (TESSERACT_DROPOUT_BRIDGE=0)");
        if (defaults::dropoutBridge()) {
            const bool bridgeTrace = env::on("TESSERACT_JOIN_TRACE", false);
            const DropoutBridgeStats bs = bridgeDropouts(graph, reads_, opt_.threads, minReads, bridgeTrace, &spentFragments);
            std::fprintf(stderr, "%s\n", formatDropoutBridgeStats(bs).c_str());
            if (!bs.error.empty()) { error = bs.error; return false; }
            singleJunctions.insert(singleJunctions.end(), bs.singleJunctions.begin(), bs.singleJunctions.end());
        } else {
            DropoutBridgeStats idle;
            idle.k = graph.k();
            idle.minReads = minReads;
            std::fprintf(stderr, "%s\n", formatDropoutBridgeStats(idle).c_str());
        }
    }

    // OV (TESSERACT_TIP_OVERLAP, default 0; src/tip_overlap.h): two dead ends whose tips overlap but
    // differ at a few bases, joined when the fragments that cross both tips settle every differing
    // base and exclude two repeat copies. 1 = decide, 2 = audit (measured, decided and logged; the
    // graph is not touched). Unset or 0: the stage is not entered and prints nothing.
    {
        const int tipOverlapMode = static_cast<int>(env::integer("TESSERACT_TIP_OVERLAP", 0));
        if (tipOverlapMode != 0) {
            const tipov::Stats ts = tipov::run(graph, reads_, opt_.threads, tipOverlapMode, tipov::kAlpha, tipov::kMinControls, false,
                                               env::integer("TESSERACT_TIPS", 0) == 1, oneJoin);
            if (!ts.error.empty()) { error = ts.error; return false; }
        }
        // TIPS (TESSERACT_TIPS, default 0): the same pairs, judged by the fragments that reach both flanks,
        // the base qualities and the library's own decoys. Bases it does not settle are marked with OF's.
        const int tipsMode = static_cast<int>(env::integer("TESSERACT_TIPS", 0));
        if (tipsMode != 0) {
            const tipov::Stats ts = tipov::run(graph, reads_, opt_.threads, tipsMode, tipov::kAlpha, tipov::kMinControls, true, false, oneJoin);
            if (!ts.error.empty()) { error = ts.error; return false; }
            singleJunctions.insert(singleJunctions.end(), ts.junctions.begin(), ts.junctions.end());
        }
        if (reads_.originalsHidden()) reads_.dropOriginals();   // reloaded for TIPS alone, and TIPS is done
    }

    // TESSERACT_CORE_WIRING (default 0): collapsed cores whose entry-to-exit pairing is proven by the
    // templates get one copy per pair before the resolver sees the graph. See core_wiring.h.
    const long long coreWiring = env::integer("TESSERACT_CORE_WIRING", 0);
    if (coreWiring != 0 && opt_.resolveRepeats) {
        util::Timer wiringTime;
        if (const char* prefix = env::text("TESSERACT_WIRING_DUMP"))
            if (!wiringdump::write(prefix, graph, reads_, weakErrorRates_.all, error)) return false;
        const corewire::Stats ws = corewire::run(graph, reads_, opt_.threads, coreWiring == 1,
                                                 env::on("TESSERACT_JOIN_TRACE", false),
                                                 env::on("TESSERACT_STRAIN_PHASE", false), &genomeJunctions, weakErrorRates_.all,
                                                 kMeta && env::on("TESSERACT_LOST_ARMS", false));
        if (ws.chains)
            std::fprintf(stderr, "[strain-phase] chains=%zu cores_split=%zu bridges=%zu cores_bridged=%zu letters_open=%zu copies_in_a_row=%zu\n",
                         ws.chains, ws.phased, ws.bridges, ws.bridged, ws.blanks, ws.inRow);
        std::fprintf(stderr,
            "[core-wiring] mode=%lld rounds=%d cores=%zu loops=%zu split=%zu copies=%zu merged=%zu windows=%d "
            "rate=%.3f rho=%.2f eta=%.4f max_insert=%d thin_paths=%zu contrary=%.0f of %.0f seconds=%.1f\n",
            coreWiring, ws.rounds, ws.cores, ws.loops, ws.split, ws.copies, ws.merged, ws.windows, ws.rate, ws.rho,
            ws.eta, ws.maxInsert, ws.thin, ws.contrary, ws.carried, wiringTime.elapsed());
    }

    // TESSERACT_SHARED_FLOW (default 0): which molecules pass through the pieces that several hold, by the flows (shared_flow.h). After core
    // wiring, on the pieces it left whole. The graph stays as it is; the passes are witnesses for the steps that join contig ends.
    std::vector<sharedflow::Witness> sharedPasses;
    if constexpr (kMeta) if (const long long sharedFlow = env::integer("TESSERACT_SHARED_FLOW", 0); sharedFlow != 0 && opt_.resolveRepeats) {
        sharedflow::Result r = sharedflow::run(graph, reads_, opt_.threads, env::on("TESSERACT_JOIN_TRACE", false) ? stderr : nullptr);
        std::fprintf(stderr, "%s mode=%lld\n", sharedflow::shown(r.stats).c_str(), sharedFlow);
        if (sharedFlow == 1) sharedPasses = std::move(r.passes);
    }

    const int finalK = at.finalK = graph.k();
    const size_t minLen = at.minLen = opt_.minContigLen ? opt_.minContigLen : static_cast<size_t>(2 * finalK);

    std::vector<std::string>& seqs = at.seqs;
    std::vector<double>& covs = at.covs;
    std::vector<GfaPath>& gfaPaths = at.gfaPaths;
    // Which contigs the layout stage placed on a chromosome track. Declared out
    // here because the classification that consumes it runs much later, after gap
    // closing and polishing have had their turn at the sequences.
    std::vector<char>& layoutMembers = at.layoutMembers;
    // fix 3 (resolver): what each scaffold gap must look like if it is still open after gap
    // filling; applied by restoreGapFlanks() below. Empty unless TESSERACT_FIX_GAP_FLANK.
    std::vector<GapFlankRecord> gapFlankRecords;

    if (opt_.resolveRepeats && reads_.paired()) {
        util::giveBackMemory();
        if (opt_.verbose) std::fprintf(stderr, "[4/7] paired-end repeat resolution\n");
        util::Timer t;
        PairedResolver resolver(graph, reads_, opt_.threads, opt_.minLinkSupport, opt_.tieRatio,
                                opt_.linkSupportPerX);
        resolver.setScaffolding(opt_.scaffold);
        resolver.setThinnedPairs(thinnedPairs, deepVisible);

        // The resolver's repeat test is depth-only and cannot tell a multi-copy plasmid
        // from a repeat. Only the exclusive-marker section of the model is read here --
        // not the adjacency tables or the layout tracks -- so the full model can still be
        // loaded after the ladder, where its size does not land on the memory peak.
        // Failure is not fatal: without it the resolver behaves exactly as before.
        std::unordered_map<uint64_t, uint8_t> exclusiveMarkers;
        uint32_t markerDenom = 0;
        if (!opt_.organismModelPath.empty()) {
            std::string mErr;
            if (OrganismModel::loadExclusiveMarkers(opt_.organismModelPath, exclusiveMarkers,
                                                    markerDenom, mErr)) {
                resolver.setExclusiveMarkers(&exclusiveMarkers, markerDenom);
                if (opt_.verbose) {
                    std::fprintf(stderr, "      %zu replicon-exclusive markers for the repeat test\n",
                                 exclusiveMarkers.size());
                }
            } else if (opt_.verbose) {
                std::fprintf(stderr, "      note: %s (repeat test falls back to depth alone)\n",
                             mErr.c_str());
            }
        }

        // OFF by default: measured, and it makes things worse.
        //
        // The reasoning that motivated it was sound as far as it went -- the fitted window
        // really is mean +/- 4 sd on a heavy-tailed sample, really does work out to about
        // [0, 859] against a mean of 262, and really does admit every candidate. Replacing
        // it with percentiles of the QC histogram narrowed it to [49, 459].
        //
        // On 50 held-out difficult strains that lost, decisively: NGA50 2 better / 20 worse
        // (p=0.001) and contig count 0 better / 45 worse (p=5e-9). Not one strain improved
        // its contiguity.
        //
        // The cause is a property of how the QC histogram is built. It measures fragments
        // by overlapping the two mates, so a fragment longer than the two reads combined
        // contributes nothing to it -- 10.8% of pairs here are recorded as "unknown", and
        // those are exactly the longest ones. Its 99th percentile is therefore the 99th
        // percentile of the SHORT subpopulation, and using it as a hard ceiling discards
        // the long-range links that span repeats, which is the whole reason to consult
        // pairs at all. A wide window admits junk; a truncated one rejects the evidence.
        //
        // Kept behind the flag rather than deleted: the lower bound is measured honestly
        // (short fragments all overlap) and may still be worth something on its own.
        const bool kQcInsert = env::on("TESSERACT_QC_INSERT", false);
        if (kQcInsert && qc_.loaded && qc_.insertUsable) {
            resolver.setInsertBounds(qc_.insertP1, qc_.insertP99);
            if (opt_.verbose) {
                std::fprintf(stderr,
                             "      insert window from QC: [%d, %d] bp "
                             "(peak %.0f, %zu observations)\n",
                             qc_.insertP1, qc_.insertP99, qc_.insertPeak,
                             qc_.insertObservations);
            }
        }
        resolver.buildSupport();
        const ResolveStats& rs = resolver.stats();
        if (opt_.verbose) {
            if (rs.insert.usable) {
                std::fprintf(stderr, "      insert size %.0f +/- %.0f from %s pairs\n",
                             rs.insert.mean, rs.insert.stddev,
                             util::commify(static_cast<long long>(rs.insert.observations)).c_str());
            } else {
                std::fprintf(stderr, "      insert size could not be estimated; "
                                     "using graph topology only\n");
            }
            std::fprintf(stderr, "      %s reads anchored, %s linking pairs, %s distinct links\n",
                         util::commify(static_cast<long long>(rs.readsMapped)).c_str(),
                         util::commify(static_cast<long long>(rs.pairsLinking)).c_str(),
                         util::commify(static_cast<long long>(rs.distinctLinks)).c_str());
        }
        // TESSERACT_ROUTE_SOLVER (default 0; 1 = act, 2 = log only): the knots of the final graph are solved here, before
        // the resolver's first choice among their roads. Why here, and what later steps may do: route_knots.h.
        const int routeMode = static_cast<int>(env::integer("TESSERACT_ROUTE_SOLVER", 0));
        knots::Result routes;
        if (routeMode != 0) {
            if (rs.libGuard.fired) {
                routes.idle = "library guard";
            } else {
                routes = askKnots(graph);
            }
            if (routeMode == 1) resolver.setWalks(routes.walks);
        }
        // TESSERACT_ARM_DENIED (default 0; 1 = log only, 2 = act; --meta alone): what the own fragments of an arm deny is not joined (arm_denied.h). The reads as sequenced: the
        // correction may have written over the very letters that tell a thin strain from a deep one. From the file beside the results, where they lie in one already.
        std::vector<certainty::Library> armReads;
        if constexpr (kMeta) if (const int armDenied = opt_.metagenome ? static_cast<int>(env::integer("TESSERACT_ARM_DENIED", 0)) : 0; armDenied != 0) {
            for (const Library& lib : opt_.libraries) {
                armReads.push_back({lib.r1, lib.r2, lib.interleaved});
                if (const size_t i = armReads.size() - 1; i < onDisk.size() && onDisk[i]) armReads.back().held = onDisk[i];
            }
            resolver.setArmDenied(armDenied, [&](const ownfrag::Take& take) {
                certainty::eachPair(armReads, opt_.threads, 0, [&](size_t, const certainty::Read& a, const certainty::Read& b, int worker) { take(a.seq, b.seq, worker); });
            }, memplan::reading(opt_.threads));
        }
        resolver.resolve(seqs, covs);
        if (routeMode != 0) {
            std::vector<knots::Path> made;
            for (const ResolvedPath& p : resolver.paths()) made.push_back({&p.oriented, &p.gaps});
            knots::compare(routes, graph, made);
            knots::log(routes, graph, routeMode);
            if (!roads_.empty()) knots::logRoads(roads_, seqs);
        }
        gapFlankRecords = resolver.gapFlankRecords();
        report_.resolve = resolver.stats();
        report_.resolveSeconds = t.elapsed();
        report_.resolveRun = true;
        report_.insertHistogram = resolver.insertHistogram();

        // Keep the graph walks alongside the sequences so short contigs drop
        // out of both together.
        const std::vector<ResolvedPath>& rp = resolver.paths();
        std::vector<std::string> keptSeqs;
        std::vector<double> keptCovs;
        for (size_t j = 0; j < seqs.size(); ++j) {
            if (seqs[j].size() < minLen) continue;
            keptSeqs.push_back(std::move(seqs[j]));
            keptCovs.push_back(covs[j]);
            GfaPath gp;
            if (j < rp.size()) {
                gp.oriented = rp[j].oriented;
                gp.gaps = rp[j].gaps;
            }
            gfaPaths.push_back(std::move(gp));
        }
        seqs.swap(keptSeqs);
        covs.swap(keptCovs);

        if (opt_.verbose) {
            std::fprintf(stderr, "      %s paths, %s joins, %.1fs\n",
                         util::commify(static_cast<long long>(report_.resolve.pathsBuilt)).c_str(),
                         util::commify(static_cast<long long>(report_.resolve.unitigsJoined)).c_str(),
                         report_.resolveSeconds);
            if (report_.resolve.scaffoldJoins) {
                std::fprintf(stderr, "      %s scaffold joins spanning %s gap bases\n",
                             util::commify(static_cast<long long>(report_.resolve.scaffoldJoins)).c_str(),
                             util::commify(static_cast<long long>(report_.resolve.gapBases)).c_str());
            }
        }
    } else {
        if (opt_.verbose) std::fprintf(stderr, "[4/7] collecting contigs\n");
        graph.toContigs(minLen, seqs, covs);
        // The resolver's counter lines, run=0, so they appear on every run (A2).
        printResolverCountersNotRun();
    }
    // EVAL_PLAN_P2 R2 (TESSERACT_P2_LIBGUARD, default off): the library guard's verdict, measured
    // by the resolver; the counter line prints on every run (zeros when the flag is off).
    const p2::EmitConfig p2cfg = p2::readConfig();
    {
        LibGuardStats& lg = report_.resolve.libGuard;
        if (!report_.resolveRun) {
            lg = LibGuardStats();
            lg.enabled = p2cfg.libGuard;
        }
        std::fprintf(stderr, "%s\n", p2::formatLibGuardCounters(lg).c_str());
        if (lg.fired && opt_.verbose) {
            std::fprintf(stderr,
                         "      library guard: %.1f%% of oriented pairs point outward, FR model fitted on %.1f%% "
                         "of pairs -- no pair-based joins or circle calls\n",
                         100.0 * lg.outwardFrac, 100.0 * lg.frFit);
        }
    }

    if (opt_.ladderUnion && !ladderReserve.empty()) {
        const size_t before = seqs.size();
        const size_t rescued = rescueLadderContigs(ladderReserve, seqs, covs);
        report_.ladderRescued = rescued;
        for (size_t i = before; i < seqs.size(); ++i) report_.ladderRescuedBases += seqs[i].size();
        if (opt_.verbose && rescued) {
            std::fprintf(stderr,
                         "      ladder union: %zu contigs (%s bp) resolved at a smaller k and "
                         "absent from the final graph\n",
                         rescued,
                         util::commify(static_cast<long long>(report_.ladderRescuedBases)).c_str());
        }
    }

    // What is left unjoined at this point is not weakly supported -- it is
    // unsupported. The repeats that break these contigs are longer than a
    // fragment, so no pair could have spoken to them either way. Where a model
    // of the organism is supplied, those junctions get asked of closed genomes
    // of the same species instead of guessed at from coverage.
    // A model named on the command line that cannot be read is fatal, not a
    // warning. It was only ever printed under --verbose, so a --quiet run
    // produced a vanilla assembly while the user believed the model had guided
    // it -- and the two differ in exactly the places the model exists to settle.
    if (!organismModel_.loaded() && !opt_.organismModelPath.empty()) {
        std::string err;
        if (!organismModel_.load(opt_.organismModelPath, err)) {
            error = err;
            return false;
        }
        // --organism names what the reads are; the model names what it was built
        // from. If they disagree the model is the wrong one for these reads, and
        // its joins would be placed from another species' gene order. Compared by canonical
        // name (N22): the 1.2 Klebsiella models were built as `klebsiella`, the 1.4 ones as
        // `kpneumoniae`, and either name selects either file.
        auto lower = [](std::string v) {
            for (char& c : v) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            return v;
        };
        if (!opt_.organism.empty() && !organismModel_.organism().empty() &&
            lower(canonicalOrganism(opt_.organism)) !=
                lower(canonicalOrganism(organismModel_.organism()))) {
            error = "--organism says '" + opt_.organism + "' but " + opt_.organismModelPath +
                    " was built for '" + organismModel_.organism() +
                    "'; use a model for this organism, or drop --organism";
            return false;
        }
    }
    if (!opt_.isPanelPath.empty() && !isPanel_.loaded()) {
        std::string err;
        if (!isPanel_.load(opt_.isPanelPath, err)) {
            error = err;
            return false;
        } else if (opt_.verbose) {
            std::fprintf(stderr, "      insertion-sequence panel: %s copies, %s k-mers\n",
                         util::commify(static_cast<long long>(isPanel_.copies())).c_str(),
                         util::commify(static_cast<long long>(isPanel_.size())).c_str());
        }
    }
    if (!opt_.isSitesPath.empty() && isPanel_.siteCount() == 0) {
        std::string err;
        // Fatal for the same reason --model is: a site table the user asked
        // for and TesserACT could not read changes where contigs are placed.
        if (!isPanel_.loadSites(opt_.isSitesPath, err)) {
            error = err;
            return false;
        } else if (opt_.verbose) {
            std::fprintf(stderr, "      insertion sites: %s recurrent loci\n",
                         util::commify(static_cast<long long>(isPanel_.siteCount())).c_str());
        }
    }
    // Organism Model 2.0, C1 (SEAM): evidence index, junction gate and ledger. Created only when a
    // TESSERACT_OM2_* flag is set; with none set it stays null and no om2 code runs.
    std::unique_ptr<om2::SeamContext>& om2seam = at.om2seam;
    if (organismModel_.loaded() && !seqs.empty()) {
        om2seam = om2::SeamContext::create(graph, seqs, reads_, report_.resolve.insert, opt_.threads);
    }
    if (organismModel_.loaded() && !seqs.empty()) {
        if (opt_.verbose) {
            std::fprintf(stderr, "[4b/7] %s model joining (%u genomes, %u plasmid sets)\n",
                         organismModel_.organism().c_str(),
                         organismModel_.genomes(Replicon::Chromosome),
                         organismModel_.genomes(Replicon::Plasmid));
        }
        std::vector<uint32_t> joinSource;
        report_.organism = joinByModel(organismModel_, seqs, covs, finalK, opt_.verbose,
                                      isPanel_.loaded() ? &isPanel_ : nullptr, &joinSource,
                                      om2seam.get());
        // joinByModel rebuilds the contig vector: chains become one entry and
        // the survivors come back in a different order. gfaPaths is parallel to
        // it and has to be permuted with it, or a P line names one contig and
        // walks another. A contig built by joining has no single walk, so it
        // gets none.
        if (!joinSource.empty()) {
            std::vector<GfaPath> permuted(joinSource.size());
            for (size_t i = 0; i < joinSource.size(); ++i) {
                const uint32_t from = joinSource[i];
                if (from != UINT32_MAX && from < gfaPaths.size()) permuted[i] = gfaPaths[from];
            }
            gfaPaths.swap(permuted);
        }
        report_.organismRun = true;
        report_.organismName = organismModel_.organism();
        report_.organismGenomes = organismModel_.genomes(Replicon::Chromosome);
        report_.organismPlasmids = organismModel_.genomes(Replicon::Plasmid);
        report_.organismExcluded = organismModel_.excluded();

        // Then lay the result out against the panel chromosome it most resembles, when
        // the model carries layout tracks. Adjacency answers one junction at a time and
        // needs to be right about every one of them; over 666 isolates that reached 23%
        // of chromosomes closed at 90% or better, against 95.6% for the layout, with
        // fewer misassemblies and a longer NGA50.
        //
        // Order runs join-then-layout because joining first makes the pieces longer, so
        // each carries more markers to be placed by. What the layout cannot place is kept
        // exactly as it was: in this cohort that residue is 70% plasmid by base, which is
        // the part a clinical read-out actually wants to look at.
        if (organismModel_.trackCount() > 0 && opt_.layout && seqs.size() > 1) {
            report_.layout = layoutByModel(organismModel_, seqs, covs, finalK, opt_.verbose,
                                           om2seam.get());
            // gfaPaths cannot survive a layout that ran: a scaffold is several contigs with
            // N between them and has no single walk through the graph. Dropping it is
            // correct; permuting it would name one contig and describe another.
            //
            // Only when it ran, though. layoutByModel returns early -- no located markers,
            // no track sharing 200 of them, nothing placeable -- without touching `seqs`,
            // and on those runs the walks are still in exact correspondence. Clearing
            // regardless cost every P record in assembly_graph.gfa, with both --emit-gfa and
            // --layout on by default and nothing said about it: report.json recorded
            // `layout.run = false`, which reads as "the layout changed nothing".
            //
            // The test is `run && scaffolds`, not a change in contig count: a layout in which
            // every scaffold holds one contig reorders without changing the count. `scaffolds`
            // is incremented only inside the flush that builds the new vector, so it is
            // nonzero exactly when that vector was rebuilt.
            if (report_.layout.run && report_.layout.scaffolds > 0) gfaPaths.clear();
            // layoutByModel emits its scaffolds first and appends everything it could not
            // place, so the leading `scaffolds` entries are the chromosome. Recorded here
            // because the later stages preserve contig count and order but the output sort
            // does not.
            layoutMembers.assign(seqs.size(), 0);
            for (size_t i = 0; i < report_.layout.scaffolds && i < layoutMembers.size(); ++i) {
                layoutMembers[i] = 1;
            }
        }
    }

    // [4b2/7] Organism Model 2.0, C4 (om2_clonal.cpp): clonal-anchored closure. Default off
    // (TESSERACT_OM2_CLONAL): unset, nothing below runs and only the counter line is printed (at the
    // end of the run). On, the isolate's nearest panel relatives propose joins between the records the
    // earlier stages left apart, C1 judges each one, and C2 fills them from this isolate's graph.
    const om2::ClonalOptions om2ClonalOpt = om2::ClonalOptions::fromEnv();
    std::unique_ptr<om2::ClonalEngine>& om2Clonal = at.om2Clonal;
    om2::ClonalStats& om2ClonalStats = at.om2ClonalStats;
    om2ClonalStats.enabled = om2ClonalOpt.enabled;
    if (om2ClonalOpt.enabled) {
        if (organismModel_.loaded() && organismModel_.trackCount() > 0 && !seqs.empty()) {
            om2Clonal.reset(new om2::ClonalEngine(organismModel_, om2ClonalOpt));
            om2Clonal->selectNearest(graph);
            bool om2NrpLoaded = false;
            if (!om2ClonalOpt.nrpPath.empty()) {
                std::string nerr;
                om2NrpLoaded = om2Clonal->loadPlasmids(om2ClonalOpt.nrpPath, om2::md5File(opt_.organismModelPath), nerr);
                if (!om2NrpLoaded) std::fprintf(stderr, "[om2-clonal] plasmid sidecar refused: %s\n", nerr.c_str());
            }
            om2::ClonalInputs om2Ci{organismModel_, graph, om2seam.get(), opt_.verbose, opt_.outDir};
            bool om2ClonalChanged = false;
            om2ClonalStats = om2::runClonalStage(om2Ci, *om2Clonal, seqs, covs, layoutMembers, om2ClonalChanged);
            om2ClonalStats.nrpLoaded = om2NrpLoaded;
            om2ClonalStats.plasmidTracks = om2Clonal->plasmidTracks();
            // A joined or split record has no single graph walk (as after the layout).
            if (om2ClonalChanged) gfaPaths.clear();
        } else {
            om2ClonalStats.skip = "no_model_tracks";
        }
    } else if (om2ClonalOpt.anyFlagSet) {
        std::fprintf(stderr, "[om2-clonal] note: a TESSERACT_OM2_CLONAL_* option is set but TESSERACT_OM2_CLONAL "
                             "is not; the stage is off\n");
    }

    // [4c/7] Organism Model 2.0, C2 (om2_close.cpp): repeat bridging, data-driven fills, labelled
    // allocation and circularisation. Default off (TESSERACT_OM2_CLOSE): unset, the stage returns
    // without touching the assembly, and only its counter line is printed.
    // Integration (model code): with C1 judging, C2 attaches its fills to C1's rows (located in `seqs`
    // by C1) instead of recording the gaps again, and C1's verdicts gate its bridges. C2's own rows
    // (wraps, and N-runs no C1 row owns) and the repeat-variant rows are kept for the writer (C3).
    const om2::CloseOptions om2CloseOpt = om2::CloseOptions::fromEnv();
    om2::Ledger& om2CloseLedger = at.om2CloseLedger;
    std::vector<om2::RepeatVariant>& om2Variants = at.om2Variants;
    om2::CloseStats& om2CloseStats = at.om2CloseStats;
    {
        std::vector<std::vector<om2::RunOwner>> om2Runs;
        om2::CloseInputs om2In{graph, reads_, report_.resolve.insert, opt_.outDir, opt_.organismModelPath,
                               opt_.threads, opt_.verbose};
        if (om2CloseOpt.enabled && om2seam && om2seam->gating()) {
            om2Runs = om2seam->runOwners(seqs);
            om2In.c1 = &om2seam->ledgerForUpdate();
            om2In.c1Runs = &om2Runs;
        }
        if (om2CloseOpt.enabled) om2In.variants = &om2Variants;
        om2CloseStats = om2::runCloseStage(om2In, om2CloseOpt, seqs, om2CloseLedger);
        om2::logCloseCounters(om2CloseStats);
    }

    // Scaffolding wrote the joins it trusts as Ns. Those Ns are a statement
    // about the graph, not about the data: the reads that cross the join are
    // still in memory. Closing them here, before polishing, means the bases
    // that come back are polished with everything else.
    std::vector<fillcheck::Tip> disputedTips;   // TESSERACT_WEAK_KMER (fill_check.h)
    noteMemory("the repeat resolution");
    if (opt_.gapFill && !seqs.empty()) {
        util::giveBackMemory();
        if (opt_.verbose) std::fprintf(stderr, "[5/7] scaffold gap closing\n");
        // Organism Model 2.0 C1e: with a SEAM context the ledger maps every gap to its junction,
        // and in act mode the filler skips the gaps the ledger does not allow.
        std::vector<uint8_t> om2Allow;
        size_t om2Blocked = 0;
        const bool om2Mask = om2seam && om2seam->beforeCloseGaps(seqs, om2Allow);
        // R2 (TESSERACT_GAPFILL_THREAD_WORD, TESSERACT_GAPFILL_DOMINANCE_CAL; src/gapfill_thread.h):
        // the gap filler gets the graph's k and the library's control windows -- single-copy
        // unitig sequence by depth alone (within 0.5-1.5 of the single-copy depth), spread
        // evenly as tandem::controlSlots() does. Not the tandem certificate's own slots: that
        // filter also asks for anchorable(), so its look-through and repeat guards do not
        // apply here. Built only when one of the two flags is set.
        GapFillThreadContext gapThreadCtx;
        const bool gapCopyOn = env::integer("TESSERACT_GAPFILL_COPY", 0) != 0;
        const bool gapThreadOn = env::integer("TESSERACT_GAPFILL_THREAD_WORD", 0) != 0 ||
                                 env::integer("TESSERACT_GAPFILL_DOMINANCE_CAL", 0) != 0 || gapCopyOn;
        if (gapThreadOn) {
            gapThreadCtx.assemblyK = graph.k();
            const double single = report_.resolveRun && report_.resolve.theta > 0 ? report_.resolve.theta : graph.medianCoverage();
            const size_t window = 2 * 300 + static_cast<size_t>(gapthread::kMaxVirtualGap);
            std::vector<uint8_t> singleCopy(graph.nodes.size(), 0);
            if (single > 0)
                for (size_t u = 0; u < graph.nodes.size(); ++u)
                    singleCopy[u] = !graph.nodes[u].deleted && graph.nodes[u].coverage >= 0.5 * single &&
                                    graph.nodes[u].coverage <= 1.5 * single;
            for (const auto& slot : tandem::controlSlots(graph, singleCopy, window, gapthread::kControlSlots))
                gapThreadCtx.controls.push_back(graph.nodes[slot.first].seq.substr(slot.second, window));
            if (gapCopyOn) {   // gapfill_copy.h
                const size_t wide = 2 * gapcopy::kFlankMax + static_cast<size_t>(gapcopy::kControlGap);
                for (const auto& slot : tandem::controlSlots(graph, singleCopy, wide, gapcopy::kControls))
                    gapThreadCtx.copyControls.push_back(graph.nodes[slot.first].seq.substr(slot.second, wide));
                gapThreadCtx.insertMean = report_.resolve.insert.usable ? report_.resolve.insert.mean : 0;
                gapThreadCtx.insertSd = report_.resolve.insert.usable ? report_.resolve.insert.stddev : 0;
                gapThreadCtx.copyJunctions = &singleJunctions;
                gapThreadCtx.spentFragments = oneJoin;
            }
        }
        // TESSERACT_WEAK_KMER closes dropouts, which brings thin contig ends next to deep relatives:
        // a fill must then not overwrite the thin locus' own bases (fill_check.h).
        fillcheck::Context fillCheck;
        fillCheck.mode = weakKmerMode();
        if (fillCheck.mode > 0) {
            fillCheck.errorRate = weakErrorRates_.all;
            fillCheck.tips = &disputedTips;
            fillCheck.known = fillcheck::locate(seqs, gapFlankRecords);
        }
        const GapFillStats gs = gapThreadOn || fillCheck.mode > 0
            ? closeGaps(seqs, reads_, opt_.threads, 31, 300,
                        inputAmbiguousReads.empty() ? nullptr : &inputAmbiguousReads,
                        om2Mask ? &om2Allow : nullptr, om2Mask ? &om2Blocked : nullptr,
                        gapThreadOn ? &gapThreadCtx : nullptr, &fillCheck)
            : om2Mask
            ? closeGaps(seqs, reads_, opt_.threads, 31, 300,
                        inputAmbiguousReads.empty() ? nullptr : &inputAmbiguousReads, &om2Allow, &om2Blocked)
            : closeGaps(seqs, reads_, opt_.threads, 31, 300,
                        inputAmbiguousReads.empty() ? nullptr : &inputAmbiguousReads);
        if (om2seam) om2seam->afterCloseGaps(seqs, om2Blocked);
        report_.gapFill = gs;
        report_.gapFillRun = true;
        if (opt_.verbose && gs.gapsSeen) {
            std::fprintf(stderr,
                         "      %s/%s gaps closed (%s ambiguous, %s unspanned), "
                         "%s Ns -> %s bases, %.1fs (thin=%zu budget=%zu seedgone=%zu tgtgone=%zu depth=%.0f floor=%.1f)\n",
                         util::commify(static_cast<long long>(gs.gapsClosed)).c_str(),
                         util::commify(static_cast<long long>(gs.gapsSeen)).c_str(),
                         util::commify(static_cast<long long>(gs.gapsAmbiguous)).c_str(),
                         util::commify(static_cast<long long>(gs.gapsNoPath)).c_str(),
                         util::commify(static_cast<long long>(gs.nBasesRemoved)).c_str(),
                         util::commify(static_cast<long long>(gs.basesInserted)).c_str(),
                         gs.seconds, gs.gapsThinPool, gs.gapsOutOfBudget,
                         gs.seedBelowFloor, gs.targetBelowFloor, gs.meanLocalDepth, gs.meanFloor);
        }
    }
    // Counter lines of the gap-filler fixes, on every run (OBJECTIVE amendment A2).
    logGapFillCounters(report_.gapFillRun ? report_.gapFill : gapFillIdleStats());
    // Organism Model 2.0 C1 counter lines, on every run (zeros without TESSERACT_OM2_*).
    om2::SeamContext::printCounters(om2seam.get(), stderr);

    // fix 3 (resolver): gaps the filler left open get back the k-1 bases the resolver's
    // layout left out -- after gap filling, before polishing. Called on every run: it
    // prints its counter line even with no records.
    std::vector<GapNotes>& gapNotes = at.gapNotes;           // what is known of the gaps of every sequence
    restoreGapFlanks(seqs, gapFlankRecords, &gapNotes);
    if (!disputedTips.empty())
        std::fprintf(stderr, "[gapfill-check-tips] tips=%zu masked_bases=%zu\n", disputedTips.size(),
                     fillcheck::maskTips(seqs, disputedTips));
    // How much of the pileup has to back a base before it replaces what the
    // graph produced.
    //
    // This is deliberately close to unanimity, and the consequence is that the
    // stage corrects nothing at all on a clean bacterial isolate -- it covers
    // 99.9998% of assembly positions at 64x and changes zero bases. That looks
    // like a threshold set too high, and it was tested as one. It is not.
    //
    // Lowering it to 0.70 on a panel isolate made 15 corrections and took
    // mismatches against the closed reference from 0.49 to 0.80 per 100 kbp:
    // every correction it bought was wrong. The positions where the pileup
    // disagrees with the contig are collapsed repeats, where the reads come
    // from several copies at once and the majority belongs to whichever copy is
    // commonest -- not to the locus being polished. Near-unanimity is what
    // keeps the stage from rewriting one repeat copy into another.
    //
    // So polishing is a guard, not a corrector: it earns its 3 seconds by
    // confirming the graph consensus already matches the reads, and it should
    // stay silent. Tunable for experiments; do not lower it on this evidence.
    const double kPolishFraction = env::real("TESSERACT_POLISH_FRACTION", 0.90);

    if (opt_.polish && !seqs.empty()) {
        util::giveBackMemory();
        if (opt_.verbose) std::fprintf(stderr, "[6/7] consensus polishing\n");
        util::Timer t;
        for (int pass = 0; pass < opt_.polishPasses; ++pass) {
            const PolishStats ps = polishContigs(seqs, reads_, opt_.threads, 31, 15, kPolishFraction);
            report_.polish.readsUsed = ps.readsUsed;
            report_.polish.basesChanged += ps.basesChanged;
            report_.polish.positionsCovered = ps.positionsCovered;
            report_.polish.lowCoveragePositions = ps.lowCoveragePositions;
            report_.polish.meanDepth = ps.meanDepth;
            if (opt_.verbose) {
                std::fprintf(stderr,
                             "      pass %d: %s reads used, mean depth %.1fx, %s bases corrected\n",
                             pass + 1, util::commify(static_cast<long long>(ps.readsUsed)).c_str(),
                             ps.meanDepth,
                             util::commify(static_cast<long long>(ps.basesChanged)).c_str());
            }
            if (ps.basesChanged == 0) break;   // converged
        }
        if (const int locusMode = locus::mode()) {
            reads_.sortReplaced();
            const locus::Stats ls = locus::run(seqs, reads_, opt_.threads, locusMode);
            locus::logStats(ls);
            std::fprintf(stderr, "[polish-locus] input bases kept for this pass: %.1f MB\n",
                         static_cast<double>(reads_.rememberedBytes()) / 1048576.0);
            reads_.forgetInput();
            if (locusMode == 1) report_.polish.basesChanged += ls.changed;
        }
        report_.polishSeconds = t.elapsed();
        report_.polishRun = true;
    }
    // polishContigs prints the fix 2 [polish-n] line on every call; a run that never calls it
    // prints the zero line here, so the counter is present on every run.
    if (!(opt_.polish && !seqs.empty() && opt_.polishPasses > 0)) logPolishNIdle();

    if (opt_.mapPolisher != Mapper::None) util::makeDirs(opt_.outDir);
    // The k-mer polisher is blind wherever a base is wrong consistently across
    // every read covering it: those wrong k-mers are themselves solid. A real
    // alignment is independent evidence about every position, so it runs last.
    if (opt_.mapPolisher != Mapper::None && !seqs.empty()) {
        if (opt_.verbose) {
            std::fprintf(stderr, "[6b/7] alignment polishing (%s)\n",
                         mapperName(opt_.mapPolisher));
        }
        MapPolishOptions mp;
        mp.mapper = opt_.mapPolisher;
        mp.mapperDir = opt_.mapperDir;
        mp.workDir = opt_.outDir;
        mp.threads = opt_.threads;
        mp.verbose = opt_.verbose;
        for (const Library& lib : opt_.libraries) {
            if (lib.r1.empty()) continue;
            if (lib.r2.empty()) { (lib.interleaved ? mp.interleaved : mp.single).push_back(lib.r1); continue; }
            mp.reads1.push_back(lib.r1);
            mp.reads2.push_back(lib.r2);
        }
        std::vector<std::vector<std::pair<size_t, size_t>>> runs;
        for (const std::string& s : seqs) runs.push_back(runsOfN(s));
        report_.mapPolish = mapPolish(seqs, mp);
        for (size_t i = 0; i < seqs.size(); ++i) notesFollow(gapNotes[i], runs[i], seqs[i]);
        // Printed even under --quiet. Unlike a model, a failed polish leaves
        // the contigs correct rather than differently shaped, so it is not
        // fatal -- but the user did ask for it, and silence is how they end up
        // believing it happened.
        if (!report_.mapPolish.error.empty()) {
            std::fprintf(stderr, "      warning: alignment polishing skipped: %s\n",
                         report_.mapPolish.error.c_str());
        }
    }

    // TESSERACT_THIN_CORES (thin_cores.h): a way through a stretch two places share, of which each has lost
    // one arm, is cut when molecules tie the arms the other way. After every joiner, so that none puts it back.
    if (const int coresMode = thinp::thinCoresMode(); coresMode > 0 && !seqs.empty()) {
        util::Timer t;
        thinp::CoreStats cst;
        const std::vector<thinp::Core> cores = thinp::judgeCores(seqs, reads_, opt_.threads, cst);
        size_t cut = 0;
        for (const thinp::Core& c : cores) {
            cut += !c.keep;
            std::fprintf(stderr, "  [thin_core] record=%u from=%u to=%u length=%zu in=%zu out=%zu across=%d expected=%.1f rival=%d "
                                 "one_copy=%.1f unrelated=%.1f log_odds=%.1f %s\n", c.record, c.from, c.to, seqs[c.record].size(), c.in.size(), c.out.size(),
                         c.across, c.expected, c.rival, c.oneCopy, c.unrelated, c.logOdds, c.loop ? "loop" : !c.keep ? "cut" : c.open ? "open" : "keep");
        }
        if (coresMode == 1 && cut) {
            std::vector<size_t> origin, start;
            const size_t had = seqs.size();
            thinp::cutCores(seqs, cores, origin, minLen, &start);
            const std::vector<GapNotes> all = std::move(gapNotes);
            gapNotes.clear();
            for (size_t i = 0; i < seqs.size(); ++i) gapNotes.push_back(notesWithin(all[origin[i]], start[i], start[i] + seqs[i].size()));
            if (!layoutMembers.empty()) layoutMembers.resize(had, 0);
            for (size_t i = had; i < seqs.size(); ++i) {
                covs.push_back(covs[origin[i]]);
                if (!layoutMembers.empty()) layoutMembers.push_back(layoutMembers[origin[i]]);
                // The walk of a cut record belongs to neither half.
                if (origin[i] < gfaPaths.size()) gfaPaths[origin[i]] = GfaPath();
            }
        }
        std::fprintf(stderr, "[thin-cores] mode=%d arms=%zu cores=%zu cut=%zu placed_reads=%zu pairs=%zu stray=%zu stray_rate=%.2e "
                             "median=%d longest=%d seconds=%.1f\n", coresMode, cst.arms, cores.size(), cut, cst.placedReads, cst.pairs,
                     cst.strayPairs, cst.stray, cst.median, cst.longest, t.elapsed());
    }

    savePoint_(save::Point::Polished, at, total.elapsed());
    return lastSteps(begun, at, error);
}

// Everything behind save::Point::Polished. What it needs from the parts before is in `at`.
bool Assembler::lastSteps(Begun& begun, Between& at, std::string& error) {
    util::Timer& total = begun.total;
    p2::EmitBState& p2state = begun.p2state;
    p2::ProvenanceInput& p2provIn = begun.p2provIn;
    p2::ProvenanceJob& p2prov = begun.p2prov;
    const v18::Hooks& v18hooks = begun.v18hooks;
    dev::ForkBatch& diagnosticBatch = begun.diagnosticBatch;
    const size_t& staleRemoved = begun.staleRemoved;
    const auto& removeOldOutputs = begun.removeOldOutputs;
    auto& ledgerScope = begun.ledgerScope;
    const std::vector<int>& ladder = at.ladder;
    std::vector<uint32_t>& thinned = at.thinned;
    DeepHold& deepHold = at.deepHold;
    UnitigGraph& graph = at.graph;
    const size_t minLen = at.minLen;
    const int finalK = at.finalK;
    std::vector<std::string>& seqs = at.seqs;
    std::vector<double>& covs = at.covs;
    std::vector<GfaPath>& gfaPaths = at.gfaPaths;
    std::vector<char>& layoutMembers = at.layoutMembers;
    std::vector<GapNotes>& gapNotes = at.gapNotes;
    std::vector<dsingle::Junction>& singleJunctions = at.singleJunctions;
    std::vector<dsingle::Junction>& genomeJunctions = at.genomeJunctions;
    std::unique_ptr<om2::SeamContext>& om2seam = at.om2seam;
    std::unique_ptr<om2::ClonalEngine>& om2Clonal = at.om2Clonal;
    om2::ClonalStats& om2ClonalStats = at.om2ClonalStats;
    om2::Ledger& om2CloseLedger = at.om2CloseLedger;
    std::vector<om2::RepeatVariant>& om2Variants = at.om2Variants;
    om2::CloseStats& om2CloseStats = at.om2CloseStats;
    const int deepVisible = static_cast<int>(env::integer("TESSERACT_DEEP_VISIBLE", 0));
    const p2::EmitConfig p2cfg = p2::readConfig();
    const om2::CloseOptions om2CloseOpt = om2::CloseOptions::fromEnv();

    // The reads as sequenced, for the steps from here to the late ones.
    std::vector<certainty::Library> files;
    for (const Library& lib : opt_.libraries) files.push_back({lib.r1, lib.r2, lib.interleaved});
    util::giveBackMemory();
    if ((thinplaces::mode() > 0 || copybases::mode() || certainty::mode() || certainty::bestLetter()) && !seqs.empty()) {
        double letters = 0;
        for (const std::string& s : seqs) letters += static_cast<double>(s.size());
        if (!memplan::lean()) keepReads(files, letters, seenThrice_, reads_, util::totalMemoryBytes(), "the last steps");
        else {
            for (size_t i = 0; i < at.onDisk.size() && i < files.size(); ++i) files[i].held = at.onDisk[i];
            at.onDisk.clear();
            readsplace::leave(1e8 + 5 * letters + 50 * lateSample_(letters).single);           // the sequences three times, a row for a letter in doubt
            readsplace::begin(files, lateSample_(letters), "the last steps");
        }
    }

    // TESSERACT_LONE_PIECES (short_pieces.h): the records of one molecule, which the next step takes from the contigs.
    shortpieces::Lone lone;
    const bool keepLone = kMeta && env::integer("TESSERACT_LONE_PIECES", 0) == 1 && certainty::smallLetters() != 0;

    // TESSERACT_BEST_LETTER (base_certainty.h): where few reads meet, the graph took one letter or the other by chance; the qualities of
    // the reads as sequenced tell which one it is. Before the thin places are judged, so that no end is cut for letters that are known.
    certainty::Judgement judgedNow;               // of `seqs` as they are, for the next step
    std::vector<certainty::Rewritten> bettered;   // the letters it writes, here and below, for their rows (written_letters.h)
    if constexpr (kMeta) if (certainty::bestLetter() && !seqs.empty()) certainty::writeBetter(seqs, files, opt_.threads, &judgedNow, thinplaces::mode() > 0, &bettered);
    certainty::holdTrust(judgedNow.stats.trust);   // from here on the text holds letters that the judge wrote

    // TESSERACT_THIN_PLACES (thin_places.h; set by TESSERACT_DEPTH_FLOW): what single molecules made is asked once more. Before the
    // records are named and classified; the last joining steps still see the ends it leaves.
    if (const int placesMode = thinplaces::mode(); placesMode > 0 && !seqs.empty()) {
        thinplaces::Stats pst;
        pst.mode = placesMode;
        std::vector<const std::string*> segments;               // TESSERACT_CUT_FILLS: a cut in a filled gap takes the filling with it
        if constexpr (kMeta) if (env::integer("TESSERACT_CUT_FILLS", 0) == 1) for (const Unitig& n : graph.nodes) if (!n.deleted) segments.push_back(&n.seq);
        const thinplaces::Result left = thinplaces::run(seqs, files, opt_.threads, minLen, pst, judgedNow.made ? &judgedNow : nullptr, segments.empty() ? nullptr : &segments);
        judgedNow = certainty::Judgement();
        thinplaces::log(pst, left);
        const size_t had = placesMode == 1 ? seqs.size() : 0;
        thinplaces::forget();
        if (had) thinplaces::remember(seqs, left);
        if (had && !layoutMembers.empty()) layoutMembers.resize(had, 0);
        for (size_t i = 0; i < had; ++i) {
            for (const thinplaces::Span& b : left.blank[i]) for (size_t x = b.from; x < b.to; ++x) seqs[i][x] = 'N';
            const auto& keep = left.keep[i];
            if (keep.size() == 1 && keep[0].from == 0 && keep[0].to == seqs[i].size()) continue;
            const std::string whole = std::move(seqs[i]);
            const GapNotes all = std::move(gapNotes[i]);
            seqs[i] = whole.substr(keep[0].from, keep[0].to - keep[0].from);
            gapNotes[i] = notesWithin(all, keep[0].from, keep[0].to);
            for (size_t j = 1; j < keep.size(); ++j) {
                seqs.push_back(whole.substr(keep[j].from, keep[j].to - keep[j].from));
                gapNotes.push_back(notesWithin(all, keep[j].from, keep[j].to));
                covs.push_back(covs[i]);
                if (!layoutMembers.empty()) layoutMembers.push_back(layoutMembers[i]);
            }
            // The walk of a cut record belongs to neither half; one that only lost a few bases at an end keeps it.
            if (keep.size() > 1 && i < gfaPaths.size()) gfaPaths[i] = GfaPath();
        }
        size_t kept = 0;
        for (size_t i = 0; i < seqs.size() && had; ++i) {          // records of one molecule go; at least one record stays
            if (i < had && left.alone[i] && left.aloneCount() < had) {
                if (keepLone) lone.add(std::move(seqs[i]), covs[i]);
                continue;
            }
            if (kept != i) {
                seqs[kept] = std::move(seqs[i]);
                gapNotes[kept] = std::move(gapNotes[i]);
                covs[kept] = covs[i];
                if (i < gfaPaths.size()) gfaPaths[kept] = std::move(gfaPaths[i]); else if (kept < gfaPaths.size()) gfaPaths[kept] = GfaPath();
                if (!layoutMembers.empty()) layoutMembers[kept] = layoutMembers[i];
            }
            ++kept;
        }
        if (had) {
            seqs.resize(kept);
            gapNotes.resize(kept);
            covs.resize(kept);
            if (gfaPaths.size() > kept) gfaPaths.resize(kept);
            if (!layoutMembers.empty()) layoutMembers.resize(kept);
        }
    }

    // ---- order and name -------------------------------------------------
    // ---- what molecule is each contig on -----------------------------------
    // Runs last, on the finished sequences, because everything before it can still change
    // them: the gap closer rewrites Ns into bases and the polisher corrects them, and a
    // classification made earlier would describe contigs that no longer exist.
    //
    // Read pairs are re-anchored here rather than carried from the resolver. The
    // resolver's evidence is keyed on unitigs, and the mapping from unitigs to final
    // contigs is destroyed by joining -- a joined contig has no single graph walk. Anchoring
    // again costs one pass over the reads and lands every distance directly in the frame
    // the answer is reported in.
    RepliconAssignment replicons;
    {
        std::unique_ptr<ContigEndLinks> links, allLinks;
        // R2: a library the guard rejected gives no pair-based circle or plasmid-grouping call.
        if (reads_.pairCount() > 0 && report_.resolve.insert.usable && seqs.size() > 1 &&
            !report_.resolve.libGuard.fired) {
            if (opt_.verbose) std::fprintf(stderr, "      anchoring pairs onto final contigs\n");
            links.reset(new ContigEndLinks(seqs, reads_, report_.resolve.insert,
                                           opt_.threads));
            if (!thinned.empty()) {           // TESSERACT_DEEP_VISIBLE=1: every pair, to nominate circles only
                deepHold.release(reads_);
                allLinks.reset(new ContigEndLinks(seqs, reads_, report_.resolve.insert, opt_.threads));
                deepHold.hide(reads_, thinned);
            }
        }
        // TESSERACT_REPLICON_TRUE_DEPTH: the plasmid call asks how many copies there are, so it gets the
        // printed depth too. On the graph's depth a thinned plasmid stands just above its bar, or under it.
        std::vector<double> asked = covs;
        if (env::integer("TESSERACT_REPLICON_TRUE_DEPTH", 0) == 1)
            for (size_t i = 0; i < seqs.size(); ++i) asked[i] = labelDepth_(seqs[i], covs[i]);
        else if (ownDepth_.any())             // TESSERACT_DEEP_FLOW thins to little more than one copy; its molecules get theirs back
            for (size_t i = 0; i < seqs.size(); ++i) asked[i] = ownDepth_(seqs[i], covs[i]);
        replicons = assignReplicons(seqs, asked, layoutMembers, organismModel_,
                                    links ? links.get() : nullptr, opt_.verbose, allLinks.get());
    }

    // ---- order the output as a genome, not as a length ranking ---------------
    // Sorting by length alone scatters the answer: a chromosomal fragment lands between two
    // plasmids, and the contigs of one plasmid land wherever their sizes put them. The file
    // is the deliverable, so it is ordered the way it is read -- chromosome first, then each
    // plasmid molecule whole and contiguous, then what could not be called.
    //
    // Group numbers are renumbered here so that `_plas_1` is the largest molecule in the
    // isolate and file order agrees with the numbering. They were previously handed out in
    // whatever order the contigs happened to be visited, which is stable but arbitrary.
    // Renumbering happens before `report_.replicons` is stored, so the report, the GFA and
    // the FASTA all quote the same number.
    {
        std::unordered_map<uint32_t, size_t> groupBases;
        for (size_t i = 0; i < seqs.size() && i < replicons.calls.size(); ++i) {
            if (replicons.calls[i].group > 0) groupBases[replicons.calls[i].group] += seqs[i].size();
        }
        std::vector<std::pair<size_t, uint32_t>> byBases;   // (-bases, old group)
        byBases.reserve(groupBases.size());
        for (const auto& kv : groupBases) byBases.emplace_back(kv.second, kv.first);
        ::steady::sort(byBases.begin(), byBases.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first > b.first;
            return a.second < b.second;   // total order; unordered_map iteration is not one
        });
        std::unordered_map<uint32_t, uint32_t> renumber;
        for (size_t r = 0; r < byBases.size(); ++r) renumber[byBases[r].second] = static_cast<uint32_t>(r + 1);
        for (RepliconCall& rc : replicons.calls) {
            if (rc.group > 0) rc.group = renumber[rc.group];
        }
    }
    report_.replicons = replicons;

    // Rank of the block a contig belongs to. Chromosome, then plasmids, then unassigned;
    // within the plasmids, every grouped molecule (in the new numbering) before the
    // singletons, whose molecule is unknown and which therefore belong to no block.
    const size_t nGroups = replicons.plasmidGroups;
    auto blockOf = [&](size_t i) -> size_t {
        if (i >= replicons.calls.size()) return nGroups + 2;
        const RepliconCall& rc = replicons.calls[i];
        switch (rc.cls) {
            case RepliconClass::Chromosome: return 0;
            case RepliconClass::Plasmid:    return rc.group > 0 ? rc.group : nGroups + 1;
            default:                        return nGroups + 2;
        }
    };

    // Inside the chromosome block, a laid-out contig keeps its layout order. The layout
    // stage places contigs along a panel chromosome and emits its scaffolds in track
    // order, so for those entries the index IS the position on the reconstructed
    // chromosome -- the one ordering in this pipeline that was actually paid for. Sorting
    // them by length would put a 1.9 Mb piece ahead of the 2.4 Mb piece that precedes it
    // on the genome. It changes nothing when the chromosome closes in a single scaffold,
    // which is the common case (49 of 50 clinical isolates), and it is exactly right in
    // the isolates where it did not, which are the ones a reader is looking at.
    //
    // Gated on the chromosome block rather than on `layoutMembers` alone: a laid-out
    // contig shorter than the classifier's floor is left unassigned, and phase must never
    // disagree with the block it sits in.
    auto phaseOf = [&](size_t i) -> int {
        return (blockOf(i) == 0 && i < layoutMembers.size() && layoutMembers[i]) ? 0 : 1;
    };

    std::vector<size_t> order(seqs.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    ::steady::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        const size_t ba = blockOf(a), bb = blockOf(b);
        if (ba != bb) return ba < bb;
        const int pa = phaseOf(a), pb = phaseOf(b);
        if (pa != pb) return pa < pb;
        if (pa == 0) return a < b;      // track order
        // Length alone is not a total order and std::sort is not stable, so
        // equal-length contigs would be numbered by whatever order they arrived
        // in. The sequence breaks the tie and makes the naming reproducible.
        if (seqs[a].size() != seqs[b].size()) return seqs[a].size() > seqs[b].size();
        return seqs[a] < seqs[b];
    });

    // ---- drop contigs that are exact substrings of a longer contig -----------
    // Measured over 185 *S. aureus* isolates against each isolate's own closed genome:
    // 6.2% of our contigs (3.5 per isolate) are exact substrings of a longer contig of the
    // same assembly, and contigs wholly contained in another carry 47% of our QUAST
    // duplication excess. SPAdes emits 0 of 1554. The cause is repeat resolution: once a
    // low-copy repeat is resolved into its flanking chains the standalone repeat unitig is
    // still emitted, so the same bases are written twice -- QUAST counts them twice in the
    // numerator of the duplication ratio and once in the denominator.
    //
    // Dropping such a contig cannot lose sequence: it is, literally, still present inside
    // the longer contig. Only EXACT containment qualifies. Near-copies that share a core
    // but differ are real variant sequence and are left alone, which is why this is a
    // substring test and not a k-mer containment test.
    std::vector<char> contained(seqs.size(), 0);
    size_t containedN = 0, containedBases = 0;
    DedupStats dedup;
    if (opt_.dedupContained && seqs.size() > 1) {
        util::Timer dt;
        // A plasmid call, and a contig whose own two ends the pairs joined, are results and not
        // merely sequence. Deleting one because its bases also appear inside the chromosome
        // would remove a finding from the report, so these are never dropped however redundant
        // their sequence is.
        std::vector<char> protectedCall(seqs.size(), 0);
        for (size_t idx = 0; idx < seqs.size(); ++idx) {
            protectedCall[idx] =
                idx < replicons.calls.size() &&
                (replicons.calls[idx].cls == RepliconClass::Plasmid || replicons.calls[idx].circular);
        }
        // fix 37: the release longest-first substring test, unchanged in every decision, with an
        // exact negative prefilter in front of each find (up to 180 s on one isolate before).
        contained = markContained(seqs, protectedCall, nullptr, &dedup, opt_.threads);
        containedN = dedup.dropped;
        containedBases = dedup.droppedBases;
        if (opt_.verbose && containedN) {
            std::fprintf(stderr,
                         "      %zu contigs (%zu bp) dropped as exact substrings of a longer contig, %.1fs\n",
                         containedN, containedBases, dt.elapsed());
        }
    }
    std::fprintf(stderr, "[dedup] queried=%zu exact_searches=%zu dropped=%zu dropped_bp=%zu\n",
                 dedup.queried, dedup.exactSearches, dedup.dropped, dedup.droppedBases);

    std::vector<std::string> outSeqs, outNames;
    std::vector<GapNotes> outGaps;            // what is known of the gaps of each
    // Kept beside each scaffold so the gap split at the write can rebuild a name in the
    // documented format. The replicon tag has to stay at the END of the name: aligners
    // and scorers ignore anything after the first space, which is why the call was put
    // in the name rather than after it.
    std::vector<std::string> outTags;
    std::vector<double> outCovs;
    std::vector<GfaPath> outPaths;
    // Per written scaffold: its walk (empty when it has none) and whether it is a protected
    // call (plasmid or circular). Read by the emission split post-processing and AGP/GFA v2.
    std::vector<GfaPath> outPathOf;
    std::vector<char> outProtected;
    // Their place in the file (blockOf, phaseOf): TESSERACT_ONE_PLACE orders the scaffolds it joined by the same rule.
    std::vector<size_t> outBlock;
    std::vector<int> outPhase;
    outSeqs.reserve(order.size());
    outNames.reserve(order.size());

    // The pieces of a second, thin organism go to thin_contigs.fasta (thin_organism.h). Decided here, before a name is
    // given, so that every output speaks of the same records. The graph file keeps all of them.
    thinorganism::Result thinDna;
    std::vector<std::string> thinSeqs, thinNames;
    if (env::integer("TESSERACT_THIN_ORGANISM", 0) == 1) {
        std::vector<thinorganism::Piece> unitigs(graph.nodes.size());
        for (size_t u = 0; u < graph.nodes.size(); ++u) {
            const Unitig& n = graph.nodes[u];
            unitigs[u].seq = &n.seq;
            unitigs[u].depth = n.coverage;
            unitigs[u].gone = n.deleted;
            unitigs[u].looseEnd = n.ends[0].empty() || n.ends[1].empty();
            for (const auto& side : n.ends) for (const Link& l : side) unitigs[u].next.push_back(l.to);
        }
        std::vector<thinorganism::Record> all(seqs.size());
        for (size_t i = 0; i < seqs.size(); ++i) {
            all[i].seq = &seqs[i];
            all[i].depth = covs[i];
            all[i].gone = contained[i] != 0;
            all[i].named = i < replicons.calls.size() &&
                           (replicons.calls[i].cls == RepliconClass::Plasmid || replicons.calls[i].circular);
            if (i < gfaPaths.size()) for (const uint64_t o : gfaPaths[i].oriented) all[i].walk.push_back(static_cast<uint32_t>(o >> 1));
        }
        thinDna = thinorganism::judge(all, unitigs);
        std::fprintf(stderr, "[thin-organism] certain=%d main_depth=%.1f main_bases=%zu thin_records=%zu thin_bases=%zu thin_depth=%.1f thin_parts=%zu\n",
                     thinDna.certain ? 1 : 0, thinDna.mainDepth, thinDna.mainBases, thinDna.records, thinDna.bases, thinDna.thinDepth, thinDna.parts);
    }
    for (size_t rank = 0; rank < order.size(); ++rank) {
        const size_t i = order[rank];
        if (contained[i]) continue;
        if (i < thinDna.move.size() && thinDna.move[i]) {
            for (size_t at = 0; at < seqs[i].size();) {          // contigs, as in contigs.fasta: cut at every gap
                const size_t end = std::min(seqs[i].find_first_of("Nn", at), seqs[i].size());
                if (end - at >= minLen) {
                    char nm[96];
                    std::snprintf(nm, sizeof(nm), "THIN_%zu_length_%zu_cov_%.4f", thinNames.size() + 1, end - at,
                                  labelDepth_(seqs[i].substr(at, end - at), covs[i]));
                    thinNames.emplace_back(nm);
                    thinSeqs.push_back(seqs[i].substr(at, end - at));
                }
                at = end + 1;
            }
            continue;
        }
        // The replicon tag goes on the end of the existing name so nothing that parses
        // the old format breaks. `chr` and `plas` are the call; the trailing number on a
        // plasmid is a GROUP, present only when read pairs tied several contigs to the
        // same molecule, and absent rather than invented when they did not. `circular`
        // means this contig's own two ends are joined by pairs -- a finished molecule,
        // which for a plasmid is the difference between a contig and a result.
        char tag[48];
        tag[0] = '\0';
        if (i < replicons.calls.size()) {
            const RepliconCall& rc = replicons.calls[i];
            const char* cls = rc.cls == RepliconClass::Chromosome ? "chr"
                            : rc.cls == RepliconClass::Plasmid    ? "plas"
                                                                  : "unk";
            if (rc.cls == RepliconClass::Plasmid && rc.group > 0) {
                std::snprintf(tag, sizeof(tag), "_%s_%u%s", cls, rc.group,
                              rc.circular ? "_circular" : "");
            } else {
                std::snprintf(tag, sizeof(tag), "_%s%s", cls,
                              rc.circular ? "_circular" : "");
            }
        }
        char name[224];
        // Numbered by what is actually written, not by position in `order`: a dropped
        // contained contig must not leave a hole in the NODE numbering.
        const double printedDepth = labelDepth_(seqs[i], covs[i]);
        std::snprintf(name, sizeof(name), "NODE_%zu_length_%zu_cov_%.4f%s",
                      outNames.size() + 1, seqs[i].size(), printedDepth, tag);
        outNames.emplace_back(name);
        outTags.emplace_back(tag);
        outCovs.push_back(covs[i]);

        ContigRecord rec;
        rec.length = seqs[i].size();
        rec.coverage = printedDepth;
        size_t gc = 0, ns = 0;
        for (char c : seqs[i]) {
            if (c == 'G' || c == 'C') ++gc;
            else if (c == 'N') ++ns;
        }
        const size_t called = seqs[i].size() - ns;
        rec.gcPercent = called ? 100.0 * static_cast<double>(gc) / static_cast<double>(called) : 0;
        rec.gapBases = ns;
        report_.contigs.push_back(rec);

        if (i < gfaPaths.size() && !gfaPaths[i].oriented.empty()) {
            GfaPath gp = gfaPaths[i];
            gp.name = name;
            outPaths.push_back(std::move(gp));
        }
        outPathOf.push_back(i < gfaPaths.size() ? gfaPaths[i] : GfaPath());
        outProtected.push_back(i < replicons.calls.size() &&
                               (replicons.calls[i].cls == RepliconClass::Plasmid || replicons.calls[i].circular));
        outBlock.push_back(blockOf(i));
        outPhase.push_back(phaseOf(i));
        outSeqs.push_back(std::move(seqs[i]));
        outGaps.push_back(std::move(gapNotes[i]));
    }
    report_.command = opt_.commandLine;
    report_.finalize();

    // ---- write outputs --------------------------------------------------
    if (!util::makeDirs(opt_.outDir)) {
        error = "cannot create output directory " + opt_.outDir;
        return false;
    }
    util::giveBackMemory();
    noteMemory("the polishing");
    if (opt_.verbose) std::fprintf(stderr, "[7/7] writing output\n");
    removeOldOutputs();   // again: a child of the developer fork batch writes to a folder of its own
    std::fprintf(stderr, "[outputs] stale_removed=%zu\n", staleRemoved);
    // TESSERACT_COPY_BASES: where a record shows the letter of another repeat copy, the letter of its own is written.
    // Lengths stay; like the masked bases below, the graph and the statistics keep the text as assembled.
    if (const int copyMode = copybases::mode()) {
        std::vector<copybases::Change> changes;
        const copybases::Stats cs = copybases::run(outSeqs, files, opt_.threads, copyMode == 1, changes);
        copybases::log(cs, changes, copyMode == 1);
    }
    // TESSERACT_BASE_CERTAINTY: every written base is judged by the reads as sequenced. The records are not
    // touched: a base the reads speak against becomes N only in the text that contigs.fasta and
    // scaffolds.fasta receive. In the records it would be a gap, and splitAtGaps() cuts at every N. The graph
    // and all statistics keep the written base; lengths and coordinates are the same everywhere.
    // base_certainty.tsv lists the written base, the most probable one and the probability of an error.
    std::vector<certainty::Site> uncertain;
    std::vector<std::string> judgedSeqs;   // the records the sites refer to
    // How letters are written of which it is open which of two genomes has them: like any other at the odds that the wiring asks of every pairing, small
    // when they are as reliable as the other small ones of this sample (those that one read shows), else N. Without TESSERACT_BEST_LETTER always N.
    double genomeSure = -1, genomeSmall = -1;
    // Files beside the assembly that could not be written: the run goes on, so that nothing else is lost, and fails at its end.
    std::vector<std::string> unwritten;
    certainty::Calibration learned;        // what the letters of this library are worth
    if (const int certaintyMode = certainty::mode()) {
        certainty::Judgement last;
        if constexpr (kMeta) if (certaintyMode == 1 && certainty::bestLetter()) certainty::writeBetter(outSeqs, files, opt_.threads, &last, false, &bettered);   // what the steps in between wrote
        if (last.made) uncertain.swap(last.sites);
        const certainty::Stats cs = last.made ? last.stats : certainty::run(outSeqs, files, opt_.threads, certaintyMode, uncertain);
        certainty::logStats(cs);
        learned = cs.calibration;
        if (certaintyMode == 1 && certainty::bestLetter()) {
            genomeSure = 1.0 / (1.0 + wiring::Settings{}.lambda);
            genomeSmall = certainty::smallLetters() == 2 ? 1 : certainty::smallLetters() == 1 ? cs.lone : 0;
        }
        if (certaintyMode == 1) judgedSeqs = outSeqs;
        else {
            for (const certainty::Site& u : uncertain) if (u.action != certainty::Action::Unseen)   // those are counted above
                std::fprintf(stderr, "[base-certainty] would-%s record=%u position=%u written=%c best=%c error_probability=%.4g fragments=%u for_written=%u for_best=%u\n",
                             u.action == certainty::Action::Mask ? "mask" : u.action == certainty::Action::Doubt ? "list-doubtful" : "leave-mixed",
                             u.record, u.position, u.written, u.best, u.wrong, u.fragments, u.forWritten, u.forBest);
            uncertain.clear();
        }
    }

    const bool agpGfaV2 = emitfix::enabled(emitfix::kAgpGfaV2);
    AgpGfaStats agpStats;
    agpStats.enabled = agpGfaV2;

    // A gap is an assertion of adjacency with no sequence behind it. Emitting it as N
    // inside contigs.fasta states in the delivered file something the reads never showed,
    // and it is invisible to anyone who does not know to split first -- QUAST has to be
    // told (-s) before it scores honestly, and bench/run_benchmark.sh forgets to, which
    // is precisely how a scaffold-against-contig table gets published.
    //
    // So contigs.fasta is now what its name claims: contigs, split at every gap, zero N.
    // The ordered, oriented form is kept whole in scaffolds.fasta and scaffolds.agp
    // records order, orientation and gap length, so the scaffolding is not lost -- it is
    // simply no longer asserted as sequence.
    //
    // The split happens HERE, at the write, and nowhere earlier. Replicon assignment and
    // polishing reason over scaffold-scale sequence (replicon.cpp's 500 bp classifiable
    // floor, and its circularity test against the longest chromosome), so splitting
    // sooner would change replicon calls, plasmid grouping and file order. Every stage
    // still sees exactly what it saw before.
    size_t gapBasesTotal = 0;
    for (const std::string& sq : outSeqs) {
        for (char c : sq) if (c == 'N' || c == 'n') ++gapBasesTotal;
    }

    // EVAL_PLAN_P2 R3/F5, the joining steps and the trimmed ends edit records and their names after the split, so the
    // scaffold files are written behind all of them.
    auto writeScaffoldFiles = [&]() -> bool {
        const std::string scafPath = opt_.outDir + "/scaffolds.fasta";
        if (uncertain.empty()) {
            if (!writeFasta(scafPath, outSeqs, outNames, 80, error)) return false;
        } else {
            std::vector<std::string> text = outSeqs;
            for (size_t i = 0; i < text.size(); ++i) certainty::applyMask(text[i], outNames[i], judgedSeqs, uncertain, i, 0, nullptr, certainty::fileLetters());
            if (!writeFasta(scafPath, text, outNames, 80, error)) return false;
        }
        if (opt_.verbose) std::fprintf(stderr, "      %s\n", scafPath.c_str());

        const std::string agpPath = opt_.outDir + "/scaffolds.agp";
        std::FILE* agp = agpGfaV2 ? nullptr : std::fopen(agpPath.c_str(), "w");
        if (agp) {
            std::fprintf(agp, "##agp-version\t2.1\n");
            std::fprintf(agp, "# TesserACT -- order and orientation of contigs.fasta.\n");
            std::fprintf(agp, "# An N row is an adjacency the assembly asserts without\n"
                              "# sequence; it is not evidence of the intervening bases.\n");
            for (size_t i = 0; i < outSeqs.size(); ++i) {
                const std::string& sq = outSeqs[i];
                size_t part = 0, pos = 0, piece = 0;
                while (pos < sq.size()) {
                    size_t e = pos;
                    while (e < sq.size() && sq[e] != 'N' && sq[e] != 'n') ++e;
                    if (e > pos) {
                        ++part; ++piece;
                        std::fprintf(agp, "%s\t%zu\t%zu\t%zu\tW\t%s_%zu\t1\t%zu\t+\n",
                                     outNames[i].c_str(), pos + 1, e, part,
                                     outNames[i].c_str(), piece, e - pos);
                    }
                    size_t g = e;
                    while (g < sq.size() && (sq[g] == 'N' || sq[g] == 'n')) ++g;
                    if (g > e) {
                        ++part;
                        std::fprintf(agp,
                                     "%s\t%zu\t%zu\t%zu\tN\t%zu\tscaffold\tyes\talign_genus\n",
                                     outNames[i].c_str(), e + 1, g, part, g - e);
                    }
                    pos = g > e ? g : e;
                }
            }
            std::fclose(agp);
            if (opt_.verbose) std::fprintf(stderr, "      %s\n", agpPath.c_str());
        }
        return true;
    };
    const int onePlace = oneplace::mode(), endSolver = endstage::mode();
    late::Modes lateModes = late::modes();
    if (!opt_.metagenome) lateModes.floor = 0;                // several genomes that share a piece: a question of mixtures

    // ---- split at every gap -------------------------------------------------
    std::vector<EmitPiece> pieces = splitAtGaps(outSeqs, outTags, outCovs, outGaps);
    const std::string firstLayerPath = opt_.outDir + "/contigs.first_layer.fasta";
    if (memplan::lean()) keepContigs(firstLayerPath, pieces, judgedSeqs, uncertain, [&](const EmitPiece& p) { return labelDepth_(p.seq, p.cov); });
    // Up to the end of the record stage nobody looks at the letters in doubt.
    certainty::SitesAway doubtsAway(&uncertain);

    // fix 25 (TESSERACT_FIX_SPLIT_POSTPROCESS): a piece is a record too. Its coverage comes from
    // its own stretch of the walk, a multi-piece scaffold's _circular tag is not the piece's,
    // and the exact-containment test every whole record met applies to it, as --min-contig does when it was given.
    {
        SplitPostStats sp;
        sp.enabled = emitfix::enabled(emitfix::kSplitPostprocess);
        // Without --min-contig a piece goes only when another record holds it: the scaffold shows its letters, so contigs.fasta has to.
        splitPostprocess(pieces, outSeqs, outPathOf, &graph, outProtected, opt_.minContigLen, sp, opt_.threads);
        logSplitPost(sp);
    }

    // ---- trim the second copy of a repeat shared by two contig ends ----------
    // Applied to the split contigs, because those are what is scored and what a reader
    // uses. The overlap is removed from the SHORTER partner only, so the longer contig --
    // the one with more context around the repeat -- keeps it, and the assembly still
    // contains every base it did before, once.
    // fix 10 (TESSERACT_FIX_BOUNDARY_SAFE_TRIM): that last claim was false -- the victim lost
    // its k-1 flank-to-overlap k-mers, and equal-length partners were both cut. fix 22
    // (TESSERACT_FIX_TRIM_COPY_GUARD): the victim was chosen by length, blind to how many
    // copies the segment has; see trimTerminalOverlaps().
    std::vector<size_t> live;
    for (size_t i = 0; i < pieces.size(); ++i) if (!pieces[i].drop) live.push_back(i);
    std::vector<std::string> splitSeqs;
    splitSeqs.reserve(live.size());
    for (size_t i : live) splitSeqs.push_back(pieces[i].seq);
    size_t trimmedN = 0, trimmedBases = 0;
    TrimConfig trimCfg;
    trimCfg.minOverlap = std::max<size_t>(opt_.trimTerminalOverlap, static_cast<size_t>(finalK));
    trimCfg.k = finalK;
    trimCfg.boundarySafe = emitfix::enabled(emitfix::kBoundarySafeTrim);
    trimCfg.copyGuard = emitfix::enabled(emitfix::kTrimCopyGuard);
    trimCfg.threads = opt_.threads;
    TrimStats trimStats;
    if (opt_.trimTerminalOverlap > 0 && splitSeqs.size() > 1) {
        util::Timer tt;
        const std::vector<std::string> preTrim = trimCfg.copyGuard ? splitSeqs : std::vector<std::string>();
        const EndEvidenceFn evidence = [&](const std::vector<EndQuery>& q) {
            return gatherEndEvidence(preTrim, q, reads_, report_.resolve.insert, opt_.threads);
        };
        std::vector<size_t> cutFront, cutBack;
        trimStats = trimTerminalOverlaps(splitSeqs, trimCfg, cutFront, cutBack,
                                         trimCfg.copyGuard ? &evidence : nullptr);
        trimmedN = trimStats.trimmed;
        trimmedBases = trimStats.trimmedBases;
        for (size_t j = 0; j < live.size(); ++j) {
            EmitPiece& p = pieces[live[j]];
            p.cutFrontSeq = p.seq.substr(0, cutFront[j]);
            p.cutBackSeq = p.seq.substr(p.seq.size() - cutBack[j]);
            p.seq = splitSeqs[j];
        }
        if (opt_.verbose && trimmedN) {
            std::fprintf(stderr,
                         "      %zu terminal repeat overlaps trimmed (%zu bp, min %zu), %.1fs\n",
                         trimmedN, trimmedBases, trimCfg.minOverlap, tt.elapsed());
        }
    }
    logTrimCounters(trimCfg, trimStats);
    report_.trimmedOverlaps = trimmedN;
    report_.trimmedOverlapBases = trimmedBases;

    // ---- EVAL_PLAN_P2 W1 emit-A: F5 spike-in labels and R3 exact / verified circles ----------
    // On the records as they will be written (after the split and the terminal trim), the frame
    // the backward finishing prototype measured. Default off; the counter lines print on every run.
    p2::RecordStageResult p2res;
    if (p2cfg.recordStage()) {
        p2::RecordStageIn rin;
        rin.cfg = p2cfg;
        rin.pieces = &pieces;
        rin.scaffolds = &outSeqs;
        rin.scaffoldTags = &outTags;
        rin.scaffoldPaths = &outPathOf;
        rin.graph = &graph;
        rin.reads = &reads_;
        rin.ladder = ladder;
        rin.threads = opt_.threads;
        rin.ungroupVerified = deepVisible == 1;
        if (memplan::lean()) util::giveBackMemory();
        readsplace::again(files, memplan::Work::Circles, "the circles");
        p2res = p2::applyRecordStage(rin);
        for (size_t j = 0; j < live.size(); ++j) splitSeqs[j] = pieces[live[j]].seq;
        for (size_t sc : p2res.scaffoldsChanged) {
            char name[224];
            const double printedDepth = labelDepth_(outSeqs[sc], outCovs[sc]);
            std::snprintf(name, sizeof(name), "NODE_%zu_length_%zu_cov_%.4f%s", sc + 1, outSeqs[sc].size(),
                          printedDepth, outTags[sc].c_str());
            outNames[sc] = name;
            if (sc < report_.contigs.size()) {
                ContigRecord& rec = report_.contigs[sc];
                size_t gc = 0, ns = 0;
                for (char c : outSeqs[sc]) {
                    if (c == 'G' || c == 'C') ++gc;
                    else if (c == 'N') ++ns;
                }
                rec.length = outSeqs[sc].size();
                rec.coverage = printedDepth;
                const size_t called = rec.length - ns;
                rec.gcPercent = called ? 100.0 * static_cast<double>(gc) / static_cast<double>(called) : 0;
                rec.gapBases = ns;
            }
        }
        if (!p2res.scaffoldsChanged.empty()) report_.finalize();
        if (opt_.verbose && p2cfg.circ != p2::CircMode::Off) {
            std::fprintf(stderr, "      circles (%s): %zu candidates, %zu written circular, %zu linear\n",
                         p2::circModeName(p2cfg.circ), p2res.st.candidates, p2res.st.writtenCircular,
                         p2res.st.writtenLinear);
        }
        if (opt_.verbose && p2cfg.spikein && p2res.st.spikein) {
            std::fprintf(stderr, "      %zu phiX174 spike-in record(s) labelled _spikein\n", p2res.st.spikein);
        }
    }
    std::fprintf(stderr, "%s\n", p2::formatCircCounters(p2cfg, p2res.st).c_str());
    std::fprintf(stderr, "%s\n", p2::formatSpikeinCounters(p2cfg, p2res.st).c_str());
    doubtsAway.backOrEnd();

    // TESSERACT_END_SOLVER (end_stage.h) and TESSERACT_ONE_PLACE (one_place.h): the last joining steps, on the contigs as
    // they would be written now. Behind them the late steps (late_steps.h) ask the finished contigs once more. Every table below is
    // made from the records they leave.
    oneplace::Applied placed;
    late::Done late;
    // The depths of the records are those of the graph; the late steps leave them as they are printed.
    const auto printedDepthOf = [&](const std::string& seq, double depth) { return late.wrote() ? depth : labelDepth_(seq, depth); };
    // Bases that only the graph shows: short pieces of repeats behind the contigs (short_pieces.h). They are records of
    // contigs.fasta alone; the scaffolds, the tables and the contig statistics describe the contigs before them. With
    // --min-contig the user has said how short a record may be, so nothing shorter is written.
    std::vector<std::string> shortSeqs;
    std::vector<double> shortCov;
    const bool shortPieces = env::integer("TESSERACT_SHORT_PIECES", 0) == 1 && opt_.minContigLen == 0;
    const auto walkedSegments = [&] {             // segments that a contig walks through
        std::vector<char> walked(graph.nodes.size(), 0);
        for (const GfaPath& w : outPathOf)
            for (const uint64_t o : w.oriented) if ((o >> 1) < walked.size()) walked[o >> 1] = 1;
        return walked;
    };
    // TESSERACT_SHORT_ERRORS: a piece that a contig shows but for letters that a few reads misread is no sequence of the sample (error_pieces.h).
    const bool shortErrors = env::on("TESSERACT_SHORT_ERRORS", false);
    errorpieces::Asked shortAsked;
    std::vector<char> notOurs;                    // by segment: another organism's, or misread letters
    // Which of shortSeqs to write; shown[i] is the text of pieces[order[i]].
    const auto pickShort = [&](const std::vector<std::string>& shown, const std::vector<size_t>& order, const std::vector<char>& walked) {
        std::vector<char> inWalk(lone.text.size(), 0);
        std::vector<size_t> segment(lone.text.size(), graph.nodes.size());       // a record of one molecule is no segment
        shortSeqs = lone.text;
        shortCov = lone.depth;
        notOurs.assign(graph.nodes.size(), 0);
        for (size_t u = 0; u < graph.nodes.size(); ++u) {
            const Unitig& n = graph.nodes[u];
            if (n.deleted || n.seq.size() >= minLen) continue;
            if (u < thinDna.foreign.size() && thinDna.foreign[u]) { notOurs[u] = 1; continue; }   // the thin organism's
            segment.push_back(u);
            shortSeqs.push_back(n.seq);
            shortCov.push_back(n.coverage);
            inWalk.push_back(walked[u]);
        }
        if (shortErrors) {
            std::vector<certainty::Library> again;                        // behind the late steps nothing is held any more
            if (files.empty()) for (const Library& lib : opt_.libraries) again.push_back({lib.r1, lib.r2, lib.interleaved});
            const std::vector<char> wrong = errorpieces::misread(shown, circlesOf(pieces, order), shortSeqs, inWalk, files.empty() ? again : files, learned, reads_.maxReadLength(), opt_.threads, shortAsked);
            for (size_t i = 0; i < wrong.size(); ++i) {
                if (!wrong[i]) continue;
                inWalk[i] = 1;
                if (segment[i] < notOurs.size()) notOurs[segment[i]] = 1;
            }
        }
        return shortpieces::missing(shown, shortSeqs, inWalk, opt_.threads);
    };
    // The late steps can take minutes. Whoever stops the program there finds the letters of the contigs as they were, short pieces too; the file
    // goes when contigs.fasta is written. Circles are checked by the late steps, so no name says "circular" yet.
    const auto keepFirstLayer = [&](std::vector<std::string> texts, const std::vector<late::Piece>& behind) {
        std::vector<std::string> names;
        for (const EmitPiece& p : pieces) {
            if (p.drop) continue;
            const std::string tag = p2::writtenTag(p2::dropCircular(p.tag));
            char name[256];
            std::snprintf(name, sizeof(name), "NODE_%zu_length_%zu_cov_%.4f%s", names.size() + 1, p.seq.size(), labelDepth_(p.seq, p.cov), tag.c_str());
            names.emplace_back(name);
        }
        for (const late::Piece& p : behind) {
            texts.push_back(p.text);
            names.push_back("NODE_" + std::to_string(names.size() + 1) + "_length_" + std::to_string(p.text.size()) + "_short");
        }
        std::string why;
        const std::string to = memplan::lean() ? firstLayerPath + ".tmp" : firstLayerPath;       // one that keepContigs() has written stays until the new one is whole
        bool good = names.size() == texts.size() && writeFasta(to, texts, names, 80, why);
        if (good && to != firstLayerPath && std::rename(to.c_str(), firstLayerPath.c_str()) != 0) { good = false; why = std::strerror(errno); }
        if (!good && to != firstLayerPath) std::remove(to.c_str());               // half a file is none
        if (!good) std::fprintf(stderr, "[late] the contigs before the late steps are not on disk: %s%s%s\n", why.c_str(), util::saved().empty() ? "" : "; those before the joining steps stay in ", util::saved().c_str());
        else std::fprintf(stderr, "[late] the contigs before the late steps (circles not named yet) are in %s until these are done\n", firstLayerPath.c_str());
    };
    std::vector<late::Piece> behind;  // the short pieces, as chosen before the late steps
    util::giveBackMemory();
    if ((onePlace != 0 || endSolver != 0 || lateModes.any()) && !splitSeqs.empty()) {
        const bool pairs = !report_.resolve.libGuard.fired;    // no call from the pairs of such a library
        if (!pairs) {
            if (endSolver != 0) std::fprintf(stderr, "[end-solver] mode=%d idle=library guard\n", endSolver);
            if (onePlace != 0) std::fprintf(stderr, "[one-place] mode=%d idle=library guard\n", onePlace);
        }
        {
            const TextsAway splitAway(textsOf(splitSeqs));     // --meta: those of the pieces are read from here on, and these made anew where a step has written
            oneplace::Records rec;
            rec.pieces = &pieces;
            rec.scaffolds = &outSeqs;
            rec.tags = &outTags;
            rec.covs = &outCovs;
            rec.paths = &outPathOf;
            rec.blocks = &outBlock;
            rec.phases = &outPhase;
            rec.groups = nGroups;
            rec.recordStage = p2cfg.recordStage() ? &p2res : nullptr;
            rec.uncertain = &uncertain;
            rec.judged = &judgedSeqs;
            rec.graph = &graph;
            rec.links = opt_.scaffold;
            if (pairs && endSolver) placed = endstage::run(rec, files, opt_.threads, endSolver, onePlace);
            else if (pairs && onePlace) placed = oneplace::run(rec, files, opt_.threads, onePlace);
            if (lateModes.any()) {
                const std::vector<std::string> shown = oneplace::written(rec).texts;
                std::vector<size_t> order;                                // that of oneplace::written()
                for (size_t i = 0; i < pieces.size(); ++i) if (!pieces[i].drop) order.push_back(i);
                if (shortPieces) {
                    certainty::SitesAway doubts(&uncertain);           // `shown` has all that is asked for here
                    TextsAway letters(textsOf(rec));
                    util::giveBackMemory();
                    for (const size_t i : pickShort(shown, order, walkedSegments()))
                        behind.push_back({shortSeqs[i], late::shown(labelDepth_(shortSeqs[i], shortCov[i]))});
                }
                keepFirstLayer(shown, behind);
                late::Task task;
                task.records = &rec;
                task.placed = &placed;
                task.behind = &behind;
                task.pieces = shortPieces;
                task.out = notOurs;
                task.label = &labelDepth_;
                task.libraries = files;
                task.threads = opt_.threads;
                task.least = minLen;
                task.pairs = pairs;
                task.price = evidencestage::price();
                task.readLetters = reads_.size() ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0;
                task.reach = report_.resolve.insert.usable ? static_cast<int>(report_.resolve.insert.mean + 4 * report_.resolve.insert.stddev) : 1000;
                late = late::run(task, lateModes);
                report_.mosaicJson = mosaic::json(late.opened);
                report_.mosaicHtml = mosaic::html(late.opened);
                report_.secondLayerJson = secondlayer::json(late.layer);
                report_.secondLayerHtml = secondlayer::html(late.layer) + lastlinks::html(late.links);
                report_.lastLinksJson = secondlayer::json(late.links);
                report_.secondLayerLinks = late.layer.links;
                report_.secondCopyJson = secondcopy::json(late.copy);
                report_.secondCopyHtml = secondcopy::html(late.copy);
            }
        }
    }
    // TESSERACT_OWN_COPY (default 0, own_copy.h): a piece that several molecules share is written to every one of them. The last step
    // that adds letters: the trim above and every step before would take the second copy of a piece for a mistake.
    const bool ownCopy = kMeta && env::on("TESSERACT_OWN_COPY", false);
    if (!ownCopy) files.clear();         // and what they hold in memory
    // Nothing behind this point moves a record. The walks are still looked up in the scaffolds as they were (contigPathsV2).
    std::vector<std::string> walkedTexts;
    const auto leaveOutEmpty = [&] {             // a scaffold that gave all its letters up, with everything that is listed by scaffold
        const std::vector<size_t> kept = dropEmptyScaffolds(pieces, outSeqs, uncertain);
        keepOnly(kept, outSeqs);
        keepOnly(kept, outTags);
        keepOnly(kept, outCovs);
        keepOnly(kept, outPathOf);
        keepOnly(kept, outBlock);
        keepOnly(kept, outPhase);
        keepOnly(kept, judgedSeqs);
        keepOnly(kept, walkedTexts);
    };
    if (agpGfaV2 && std::any_of(pieces.begin(), pieces.end(), [](const EmitPiece& p) { return p.drop ? p.drop == 2 : p.cutFrontSeq.size() + p.cutBackSeq.size() > 0; })) {
        walkedTexts = outSeqs;
        if (giveUpHeldTwice(pieces, outSeqs, judgedSeqs, uncertain, opt_.threads) == 0) walkedTexts.clear();
        leaveOutEmpty();
    }
    const auto numberScaffolds = [&] {           // the names, the table and the live pieces again, after a change
        live.clear();
        splitSeqs.clear();
        for (size_t i = 0; i < pieces.size(); ++i) if (!pieces[i].drop) { live.push_back(i); splitSeqs.push_back(pieces[i].seq); }
        outNames.clear();
        outPaths.clear();
        report_.contigs.clear();
        gapBasesTotal = 0;
        for (size_t s = 0; s < outSeqs.size(); ++s) {
            char name[224];
            const double printedDepth = printedDepthOf(outSeqs[s], outCovs[s]);
            std::snprintf(name, sizeof(name), "NODE_%zu_length_%zu_cov_%.4f%s", s + 1, outSeqs[s].size(), printedDepth, outTags[s].c_str());
            outNames.emplace_back(name);
            ContigRecord rec;
            rec.length = outSeqs[s].size();
            rec.coverage = printedDepth;
            size_t gc = 0, ns = 0;
            for (char c : outSeqs[s]) {
                if (c == 'G' || c == 'C') ++gc;
                else if (c == 'N') ++ns;
            }
            const size_t called = rec.length - ns;
            rec.gcPercent = called ? 100.0 * static_cast<double>(gc) / static_cast<double>(called) : 0;
            rec.gapBases = ns;
            gapBasesTotal += ns;
            report_.contigs.push_back(rec);
            if (!outPathOf[s].oriented.empty()) {
                outPaths.push_back(outPathOf[s]);
                outPaths.back().name = name;
            }
        }
        report_.finalize();
    };
    if (placed.joins + placed.links > 0 || late.wrote() || !walkedTexts.empty()) numberScaffolds();
    // Letters of which it is open which of two genomes has them: among the letters in doubt, before the first file is written. And behind the last
    // step that asks the reads about open letters again (oneplace::renew): they show both and would settle on one.
    if (!genomeJunctions.empty()) {
        std::vector<std::string> contigs;
        std::vector<const EmitPiece*> of;
        for (const EmitPiece& p : pieces) if (!p.drop) { of.push_back(&p); contigs.push_back(p.seq); }
        std::vector<certainty::GenomeLetter> letters = dsingle::genomeLetters(contigs, genomeJunctions, opt_.threads);
        for (certainty::GenomeLetter& l : letters) {
            const EmitPiece& p = *of[l.record];
            l.record = p.scaffold;
            l.position += p.objBegin + p.cutFrontSeq.size();
        }
        if (uncertain.empty()) judgedSeqs = outSeqs;
        const certainty::GenomeLetters n = certainty::addGenomeLetters(uncertain, letters, genomeSure, genomeSmall);
        std::fprintf(stderr, "[two-genomes] junctions=%zu letters=%zu capital=%zu small=%zu open=%zu wrong_at_most=%.4f/%.4f\n",
                     genomeJunctions.size(), n.capital + n.low + n.open, n.capital, n.low, n.open, genomeSure, genomeSmall);
    }
    // Every letter that writeBetter() wrote has a row, and a row of two genomes the reads of the judge where the wiring heard none (written_letters.h). While the reads are there.
    // Not yet in the list: what is in doubt there decides below which records are written.
    std::vector<certainty::Site> named;
    if constexpr (kMeta) if (certainty::bestLetter() && certainty::mode() == 1 && !judgedSeqs.empty()) named = certainty::nameRewritten(bettered, uncertain, judgedSeqs, files, opt_.threads);
    std::vector<certainty::Rewritten>().swap(bettered);
    const auto listNamed = [&] {
        certainty::sortSites(uncertain);
        certainty::addSites(uncertain, std::move(named));
        named.clear();
    };
    owncopy::Result own;
    std::vector<certainends::Result::Place> heldByEnds;      // TESSERACT_CERTAIN_ENDS 2: pieces that stand whole in another record now
    if constexpr (kMeta) if (ownCopy) {
        std::vector<char> ring(pieces.size(), 0);       // taken for a circle, whether it was proven or not
        for (const p2::RecordRow& row : p2res.rows) if (row.piece < ring.size() && row.oldTag.find("_circular") != std::string::npos) ring[row.piece] = 1;
        certainty::SitesAway away(&uncertain);           // nobody asks for the letters in doubt here
        if (memplan::lean()) util::giveBackMemory();     // of the judgements before
        const owncopy::Reads everyRead = [&](const std::function<void(const std::string&, int)>& take) {
            certainty::eachPair(files, opt_.threads, 0, [&](size_t, const certainty::Read& a, const certainty::Read& b, int worker) {
                take(a.seq, worker);
                if (!b.seq.empty()) take(b.seq, worker);
            });
        };
        const certainends::Fragments everyFragment = [&](const std::function<void(const std::string&, const std::string&, int)>& take) {
            certainty::eachPair(files, opt_.threads, 0, [&](size_t, const certainty::Read& a, const certainty::Read& b, int worker) { take(a.seq, b.seq, worker); });
        };
        const owncopy::Room room = [&](double bytes, const char* step) { readsplace::again(files, bytes + memplan::reading(opt_.threads), 0, step); };
        owncopy::Own ownFragments;                       // TESSERACT_ARM_DENIED
        if (opt_.metagenome && report_.resolve.insert.usable) {
            ownFragments.mode = static_cast<int>(env::integer("TESSERACT_ARM_DENIED", 0));
            ownFragments.reach = static_cast<size_t>(std::max(0, report_.resolve.insert.maxPlausible));
            ownFragments.fragments = everyFragment;
        }
        try {
            own = owncopy::toRecords(graph, pieces, thinDna.foreign, minLen, everyRead, opt_.threads, ring, static_cast<int>(env::integer("TESSERACT_OWN_COPY_FORKS", 0)), room, ownFragments);
        } catch (const std::bad_alloc&) {                // the records stay as they were
            own = {};
            for (EmitPiece& p : pieces) { p.ownFront.clear(); p.ownBack.clear(); p.ownFrontWalk.clear(); p.ownBackWalk.clear(); p.ownExact = true; }
            util::leftOut("own copies", "not enough memory");
        }
        owncopy::logStats(own.stats);
        // TESSERACT_CERTAIN_ENDS (certain_ends.h): where the graph has one way only the records go on, but for those that say nothing any more beside own copies.
        if (const int further = certainends::mode(); further && certainty::fileLetters() == 2) try {
            std::vector<char> closed = ring;
            for (size_t i = 0; i < own.spare.size(); ++i) if (own.spare[i]) closed[i] = 1;
            certainends::Stats stats;
            const certainends::Share share = [&](double once, double all, double largest, const char* step) {
                constexpr size_t kLeast = size_t{1} << 29;
                once += memplan::reading(opt_.threads);
                readsplace::again(files, once, all, step);
                double have = static_cast<double>(util::roomBelowPeak(kLeast, once));
                if (all > have) have = std::max(have, static_cast<double>(util::roomFree(kLeast, once)));      // rather more than ever before than all reads again and again
                return memplan::roomInTurns(have, all, largest);
            };
            heldByEnds = certainends::toRecords(graph, pieces, own, thinDna.foreign, minLen, 1 / (1 + evidencestage::price()), everyFragment, opt_.threads, closed, share, further == 2, stats);
            certainends::log(stats, further);
        } catch (const std::bad_alloc&) {
            util::leftOut("certain ends", "not enough memory");
        }
        files.clear();
        away.backOrEnd();
        // With the copies some records say nothing any more. One with a letter in doubt, or that the checks of the ends changed, stays, and one
        // that has to its other side a gap where the molecules come in. The scaffold gives up what is the end of an arm: with these letters
        // scaffolds.agp would use the contig of the arm twice.
        if (agpGfaV2 && !own.spare.empty()) {
            std::unordered_map<size_t, std::vector<size_t>> at;         // scaffold -> such pieces of it
            size_t asked = 0, gone = 0;
            for (size_t i = 0; i < own.spare.size(); ++i) if (own.spare[i]) {
                ++asked;
                const EmitPiece& p = pieces[i];
                const bool outer = own.spare[i] == 1 ? p.objBegin == 0 : p.objEnd == outSeqs[p.scaffold].size();
                if (!outer || p.cutFrontSeq.size() + p.cutBackSeq.size() > 0 || (p.scaffold < judgedSeqs.size() && judgedSeqs[p.scaffold].size() != outSeqs[p.scaffold].size())) own.spare[i] = 0;
                else at[p.scaffold].push_back(i);
            }
            for (const certainty::Site& y : uncertain)
                if (const auto it = at.find(y.record); it != at.end())
                    for (const size_t i : it->second) if (y.position >= pieces[i].objBegin && y.position < pieces[i].objEnd) own.spare[i] = 0;
            for (const p2::RecordRow& row : p2res.rows) if (row.piece < own.spare.size() && row.edit != "none") own.spare[row.piece] = 0;
            const size_t shared = static_cast<size_t>(graph.k()) - 1;
            for (size_t i = 0; i < own.spare.size(); ++i) if (own.spare[i]) {
                EmitPiece& p = pieces[i];
                p.drop = 4;
                ++gone;
                (own.spare[i] == 1 ? p.cutFrontSeq : p.cutBackSeq) = own.spare[i] == 1 ? p.seq.substr(0, shared) : p.seq.substr(p.seq.size() - shared);
            }
            if (gone > 0) {
                p2res.rows.erase(std::remove_if(p2res.rows.begin(), p2res.rows.end(), [&](const p2::RecordRow& row) { return row.piece < pieces.size() && pieces[row.piece].drop == 4; }), p2res.rows.end());
                std::vector<std::string> before = outSeqs;
                listNamed();                         // the places move with those of the others
                if (giveUpHeldTwice(pieces, outSeqs, judgedSeqs, uncertain, opt_.threads, lateModes.floor == 2) > 0 && walkedTexts.empty()) walkedTexts = std::move(before);
                leaveOutEmpty();
                numberScaffolds();
            }
            std::fprintf(stderr, "[own-copy] records that are only a shared piece, and every owner has it: %zu, left out %zu\n", asked, gone);
        }
    }
    // A record that went on (certain_ends.h) holds all of these, and their molecules. As above: none with a letter in doubt, and none that the checks of the ends changed.
    if constexpr (kMeta) if (!heldByEnds.empty()) {
        std::vector<char> stays(pieces.size(), !agpGfaV2);
        std::vector<char> inDoubt(outSeqs.size(), 0);
        for (const certainty::Site& y : uncertain) if (y.record < inDoubt.size()) inDoubt[y.record] = 1;
        for (const p2::RecordRow& row : p2res.rows) if (row.piece < stays.size() && row.edit != "none") stays[row.piece] = 1;
        for (const size_t i : placed.editPieces) stays[i] = 1;
        for (size_t i = 0; i < pieces.size(); ++i) {
            const EmitPiece& p = pieces[i];
            if (stays[i] || p.drop || p.piecesInScaffold != 1 || p.cutFrontSeq.size() + p.cutBackSeq.size() > 0 || inDoubt[p.scaffold] ||
                (p.scaffold < judgedSeqs.size() && judgedSeqs[p.scaffold].size() != outSeqs[p.scaffold].size())) heldByEnds[i].in = SIZE_MAX;
        }
        const size_t gone = certainends::leaveOut(pieces, own.made, outSeqs, heldByEnds);
        own.rows.erase(std::remove_if(own.rows.begin(), own.rows.end(), [&](const owncopy::Row& w) { return !w.made && pieces[w.contig].drop; }), own.rows.end());
        if (gone > 0) {
            p2res.rows.erase(std::remove_if(p2res.rows.begin(), p2res.rows.end(), [&](const p2::RecordRow& row) { return row.piece < pieces.size() && pieces[row.piece].drop == 4; }), p2res.rows.end());
            std::vector<std::string> before = outSeqs;
            listNamed();
            if (giveUpHeldTwice(pieces, outSeqs, judgedSeqs, uncertain, opt_.threads) > 0 && walkedTexts.empty()) walkedTexts = std::move(before);
            numberScaffolds();
        }
        std::fprintf(stderr, "[certain-ends] contigs that stand whole in another one with all their strains, left out: %zu\n", gone);
    }
    if (!named.empty()) listNamed();
    // TESSERACT_SECOND_LOOK (base_certainty.h): the small letters are asked once more, of all reads on the text with these letters. TESSERACT_BEST_LETTER
    // (--meta) has weighed the reads and asked until nothing changed: what a further look changes there is chance, or the letter of the other strain.
    // The small letters of bridges are asked with them, and every other one gets its row when the contigs are written.
    certainty::SecondLook secondLook;
    const bool everySmall = env::on("TESSERACT_SECOND_LOOK", false) && certainty::smallLetters() == 2 && !certainty::bestLetter() && !judgedSeqs.empty();
    if (everySmall) {
        std::vector<certainty::Library> reads;
        for (const Library& lib : opt_.libraries) reads.push_back({lib.r1, lib.r2, lib.interleaved});
        weakletters::Found weak = weakletters::find(pieces, judgedSeqs, uncertain, singleJunctions, opt_.threads);
        secondLook = certainty::lookAgain(uncertain, judgedSeqs, reads, opt_.threads, weak.letters, std::move(weak.tips));
        certainty::logSecondLook(secondLook);
        report_.lookedAgain = secondLook.small + secondLook.open;
        report_.lookChanged = secondLook.changed;
        report_.lookFilled = secondLook.filled;
    }
    // TESSERACT_GENE_WITNESS (gene_witness.h): where one molecule shows one letter and one another, a gene may say which of the two is the misread one.
    // Here every site is final, and nothing has been written yet.
    size_t& byGene = report_.byGene = 0;
    if (const int witness = genes::mode(); witness && certainty::fileLetters() == 2 && !uncertain.empty()) {
        const genes::Chosen c = genes::choose(uncertain, judgedSeqs, witness == 2, opt_.threads);
        genes::log(c, witness);
        byGene = c.byStop + c.byCodon;
    }
    // TESSERACT_GENE_VETO (gene_veto.h): a small letter that would end a gene in its middle, and is likelier wrong than right, is N. The last word on the
    // letters: whatever chooses among them stands above. --meta (TESSERACT_BEST_LETTER) always shows a letter.
    size_t& brokenGenes = report_.brokenGenes = 0;
    if (genes::vetoes() && certainty::fileLetters() == 2 && !certainty::bestLetter() && !uncertain.empty()) {
        const genes::Veto v = genes::takeBack(uncertain, judgedSeqs, opt_.threads);
        genes::log(v);
        brokenGenes = v.broken.size();
    }
    // TESSERACT_CUT_AT_N (cut_at_n.h): a letter in doubt parts two contigs then, as a gap does, and is counted as one.
    const bool cutAtN = env::on("TESSERACT_CUT_AT_N", false);
    // TESSERACT_PLASMID_BY_CIRCLE (p2_emit.h): from here on nothing asks for the plasmid call, the names are only written.
    if (p2::plasmidByCircle()) {
        const p2::PlasmidNames n = p2::nameByCircle(pieces, outTags, outNames, outBlock, outPaths);
        std::fprintf(stderr, "[plasmid-names] a proven circle is called plasmid, depth alone is not: %zu contigs keep the name, %zu are called unknown instead\n", n.circles, n.renamed);
    }
    live = oneplace::fileOrder(pieces, outBlock, outPhase, &p2res);
    // --uncertain-letters N (certainty::allN()): every letter that would be small is an N. Here nothing asks for letters any more, and no file is written yet: what the steps
    // below would make small gets into the list of the letters in doubt, and all files, tables and counts follow from that. The other small letters are there already.
    std::vector<owncopy::OpenRow> alsoOpen;      // those that only contigs.fasta has: in the copies at its ends
    if (certainty::allN()) {
        certainty::allNCounts() = {};
        std::vector<std::string> texts, names;
        p2::EmitBRecords ask;
        for (const size_t i : live) { texts.push_back(pieces[i].ownFront + pieces[i].seq + pieces[i].ownBack); ask.covs.push_back(pieces[i].cov); }
        for (const owncopy::Made& m : own.made) { texts.push_back(m.text); ask.covs.push_back(m.depth); }
        for (size_t j = 0; j < texts.size(); ++j) names.push_back(std::to_string(j));
        // The weak ends, as the reads as sequenced tell them. contigs.fasta gets them N, so there is nothing for the same question below to lower.
        p2::EmitBState tips;
        tips.opt.ends = p2state.opt.endsAudit();
        tips.opt.lowercase = p2state.opt.lowercase;
        p2state.opt.ends = tips.opt.ends;
        p2state.opt.lowercase = false;
        std::vector<std::string> marked;
        std::vector<size_t> rawTips;
        for (const dsingle::Junction& y : singleJunctions)
            if (!y.outLeft.empty()) { ask.stretches.push_back(y.outLeft); ask.stretches.push_back(y.outRight); }
        if (tips.opt.lowercase || (tips.opt.ends && !ask.stretches.empty())) {
            std::vector<std::string> audited = texts;
            std::vector<size_t> at(pieces.size(), 0);
            for (size_t j = 0; j < live.size(); ++j) at[live[j]] = j;
            for (const secondlayer::Letter& t : late.blanks()) audited[at[t.piece]][pieces[t.piece].ownFront.size() + t.at] = 'N';
            ask.seqs = &audited;
            ask.names = &names;
            ask.reads = &reads_;
            ask.insert = report_.resolve.insert;
            ask.threads = opt_.threads;
            ask.libraries = opt_.libraries;
            ask.tipsOnly = true;
            if (!ask.stretches.empty()) ask.stretchTips = &rawTips;
            certainty::SitesAway away;
            if (memplan::lean()) {
                away.lay(&uncertain);
                util::giveBackMemory();
                ask.room = [&](double bytes, const char* what) { readsplace::again(files, bytes + memplan::reading(opt_.threads), 0, what); };
            }
            p2::runEmitBRecords(ask, tips, marked);
            away.backOrEnd();
            size_t next = 0;
            for (dsingle::Junction& y : singleJunctions)
                if (!y.outLeft.empty() && next + 1 < rawTips.size()) {
                    y.tipLeft = std::max(y.tipLeft, rawTips[next]);
                    y.tipRight = std::max(y.tipRight, rawTips[next + 1]);
                    next += 2;
                }
        }
        if (marked.empty()) marked = texts;
        const auto open = [&](size_t of, bool made, std::string& text, size_t at, size_t inRecord) {
            alsoOpen.push_back({of, made, true, std::string("\t") + std::to_string(inRecord) + "\tmasked\t" + text[at] + "\tNA\tNA\t0\t0\t0", inRecord, 'N'});
            text[at] = 'N';
        };
        std::vector<std::string> inScaffold;
        for (size_t j = 0; j < texts.size(); ++j) {
            const bool made = j >= live.size();
            const size_t of = made ? j - live.size() : live[j], front = made ? 0 : pieces[of].ownFront.size(), size = made ? 0 : pieces[of].seq.size();
            for (size_t q = 0; q < marked[j].size(); ++q) {
                if (marked[j][q] < 'a' || marked[j][q] > 'z') continue;
                if (made) open(of, true, own.made[of].text, q, q);
                else if (q < front) open(of, false, pieces[of].ownFront, q, q);
                else if (q >= front + size) open(of, false, pieces[of].ownBack, q - front - size, q);
            }
            if (!made) inScaffold.push_back(marked[j].substr(front, size));
        }
        if (judgedSeqs.empty()) judgedSeqs = outSeqs;
        const weakletters::Hidden more = weakletters::hidden(pieces, live, judgedSeqs, singleJunctions, std::move(inScaffold), opt_.threads);
        const size_t had = uncertain.size();
        certainty::addWeak(uncertain, judgedSeqs, more.letters, secondLook);
        for (const auto& [j, q] : more.beside) {
            const size_t at = pieces[live[j]].ownFront.size() + q;
            alsoOpen.push_back({live[j], false, true, std::string("\t") + std::to_string(at) + "\tmasked\t" + pieces[live[j]].seq[q] + "\tNA\tNA\t0\t0\t0", at, 'N'});
        }
        std::fprintf(stderr, "[all-n] weak_ends_and_bridges=%zu listed_now=%zu in_own_copies=%zu not_in_a_scaffold=%zu\n", more.letters.size() + alsoOpen.size(), uncertain.size() - had,
                     alsoOpen.size() - more.beside.size(), more.beside.size());
    }
    std::vector<std::string> openScaffolds;      // as scaffolds.fasta shows them
    if (cutAtN) {
        openScaffolds = outSeqs;
        gapBasesTotal = 0;
        for (size_t s = 0; s < outSeqs.size(); ++s) {
            std::string& text = openScaffolds[s];
            certainty::applyMask(text, outNames[s], judgedSeqs, uncertain, s, 0, nullptr, certainty::fileLetters());
            ContigRecord& rec = report_.contigs[s];
            rec.gapBases = static_cast<size_t>(std::count(text.begin(), text.end(), 'N'));
            size_t gc = 0;
            for (const char c : text) gc += c == 'G' || c == 'C' || c == 'g' || c == 'c';
            if (rec.length > rec.gapBases) rec.gcPercent = 100.0 * static_cast<double>(gc) / static_cast<double>(rec.length - rec.gapBases);
            gapBasesTotal += rec.gapBases;
        }
        report_.finalize();
    }
    if (gapBasesTotal > 0 && !writeScaffoldFiles()) return false;
    splitSeqs.clear();
    for (const size_t i : live) splitSeqs.push_back(pieces[i].seq);
    // The records as the file shows them: `splitSeqs`, or a text made from it, between the copies.
    std::vector<std::pair<std::string, std::string>> ownSides;      // the copies of every record; the check of the ends may make letters lower case
    for (size_t j = 0; j < live.size() && ownCopy; ++j) ownSides.emplace_back(pieces[live[j]].ownFront, pieces[live[j]].ownBack);
    const auto grown = [&](std::vector<std::string> texts) {
        for (size_t j = 0; j < ownSides.size(); ++j) texts[j] = ownSides[j].first + texts[j] + ownSides[j].second;
        for (const owncopy::Made& m : own.made) texts.push_back(m.text);
        return texts;
    };
    std::vector<std::string> splitNames;
    splitNames.reserve(splitSeqs.size());
    for (size_t j = 0; j < live.size(); ++j) {
        EmitPiece& p = pieces[live[j]];
        char nm[256];
        std::snprintf(nm, sizeof(nm), "NODE_%zu_length_%zu_cov_%.4f%s",
                      j + 1, p.length(), printedDepthOf(p.seq, p.cov), p.tag.c_str());
        p.name = nm;
        splitNames.emplace_back(nm);
    }
    std::vector<std::string> ownNames;
    for (const owncopy::Made& m : own.made) {
        char nm[256];
        std::snprintf(nm, sizeof(nm), "NODE_%zu_length_%zu_cov_%.4f_own", splitNames.size() + ownNames.size() + 1, m.text.size(), labelDepth_(m.text, m.depth));
        ownNames.emplace_back(nm);
    }
    // The open letters of the copies: N until the records are written. Small letters 2 shows the likelier one there.
    std::vector<owncopy::OpenRow> ownOpen;
    if constexpr (kMeta) ownOpen = owncopy::openRows(own, pieces, ownNames, certainty::fileLetters() == 2);
    for (owncopy::OpenRow& y : alsoOpen) { y.row = (y.made ? ownNames[y.of] : pieces[y.of].name) + y.row; ownOpen.push_back(std::move(y)); }
    const auto ownLetters = [&](std::vector<std::string>& texts) {
        std::vector<size_t> inFile(pieces.size(), 0);
        for (size_t j = 0; j < live.size(); ++j) inFile[live[j]] = j;
        size_t n = 0;
        for (const owncopy::OpenRow& y : ownOpen) {
            texts[y.made ? live.size() + y.of : inFile[y.of]][y.at] = y.letter == 'N' ? 'N' : static_cast<char>(y.letter - 'A' + 'a');
            n += y.letter != 'N';
        }
        if constexpr (kMeta) for (const owncopy::Row& w : own.rows) if (!w.concluded.empty()) { n += owncopy::concludedSmall(w, texts[w.made ? live.size() + w.contig : inFile[w.contig]]); }
        return n;
    };
    const auto allNames = [&] { std::vector<std::string> n = splitNames; n.insert(n.end(), ownNames.begin(), ownNames.end()); return n; };
    const std::vector<std::string> grownRecords = ownCopy ? grown(splitSeqs) : std::vector<std::string>();
    const std::vector<std::string>& records = ownCopy ? grownRecords : splitSeqs;
    const auto rowOf = [](const std::string& text, double depth) {
        ContigRecord rec;
        rec.length = text.size();
        rec.coverage = depth;
        size_t gc = 0;
        for (const char c : text) { if (c == 'G' || c == 'C' || c == 'g' || c == 'c') ++gc; else if (c == 'N') ++rec.gapBases; }
        if (rec.length > rec.gapBases) rec.gcPercent = 100.0 * static_cast<double>(gc) / static_cast<double>(rec.length - rec.gapBases);
        return rec;
    };
    // Without the N: `cuts` tells every text and table below in pieces. What is asked of the records before they are written still speaks of whole ones.
    cutn::Cuts cuts;
    std::vector<std::string> cutTexts;           // of the pieces, as written but for small letters
    std::vector<size_t> cutFrom;                 // the record that each of them comes from
    if (cutAtN) {
        std::vector<std::string> shown = splitSeqs;
        for (size_t j = 0; j < live.size(); ++j) {
            const EmitPiece& p = pieces[live[j]];
            certainty::applyMask(shown[j], splitNames[j], judgedSeqs, uncertain, p.scaffold, p.objBegin + p.cutFrontSeq.size(), nullptr, certainty::fileLetters());
        }
        shown = grown(std::move(shown));
        ownLetters(shown);
        cuts = cutn::Cuts(shown, allNames(), minLen, opt_.minContigLen == 0);
        cutTexts = cuts.parts(shown);
        for (const cutn::Piece& p : cuts.pieces()) if (p.written) cutFrom.push_back(p.contig);
        cutn::log(cuts.counts(), minLen);
        report_.cutAtN = cuts.counts();
    }
    const auto depthOfRecord = [&](size_t j) { return j < live.size() ? printedDepthOf(splitSeqs[j], pieces[live[j]].cov) : labelDepth_(records[j], own.made[j - live.size()].depth); };
    if (gapBasesTotal == 0) {   // no scaffold file is written: the table of the report shows the contigs, with their depths and in their order
        report_.contigs.clear();
        for (size_t j = 0; j < records.size() && !cutAtN; ++j) report_.contigs.push_back(rowOf(records[j], depthOfRecord(j)));
        for (size_t j = 0; j < cutTexts.size(); ++j) report_.contigs.push_back(rowOf(cutTexts[j], depthOfRecord(cutFrom[j])));
        for (ContigRecord& r : report_.contigs) r.gapBases = 0;      // the N of a copy are letters in doubt, as those in base_certainty.tsv: no gap
        report_.finalize();
    }
    // fix 17: the contig statistics describe the records contigs.fasta holds.
    computeContigStats(cutAtN ? cutTexts : records, cutAtN ? openScaffolds : outSeqs, report_);
    if (lateModes.layer) secondlayer::toLedger(late.layer, pieces, finalK, [&](const std::string& name, size_t from, size_t to) { return cuts.place(name, from, to); });
    if (lateModes.links) secondlayer::toLedger(late.links, pieces, finalK, [&](const std::string& name, size_t from, size_t to) { return cuts.place(name, from, to); }, "last_links");

    // The short pieces are chosen here because the self-check has to know what the file holds.
    std::vector<size_t> pick;
    certainty::SitesAway sitesAway;          // --meta: from the choice of the short pieces to the end of the self-check nobody asks for the letters in doubt
    if (shortPieces) {
        // The solver for ends leaves a letter open where the reads hold two versions of a repeat. The file shows N there:
        // a piece that holds one of them is not shown by the letter that stands under the N.
        std::vector<std::string> shown;
        if (endSolver == 1 || late.wrote()) {
            shown = splitSeqs;
            for (size_t j = 0; j < live.size(); ++j) {
                const EmitPiece& p = pieces[live[j]];
                certainty::applyMask(shown[j], splitNames[j], judgedSeqs, uncertain, p.scaffold, p.objBegin + p.cutFrontSeq.size(), nullptr, certainty::kForSteps);
                // with N also where contigs.fasta will show a small letter: a letter in doubt is no reason to leave a piece out
            }
        }
        if (memplan::lean()) {                    // the words of all pieces lie in a table then
            sitesAway.lay(&uncertain);
            util::giveBackMemory();
            size_t letters = 0;
            if (late.wrote()) for (const late::Piece& p : behind) letters += p.text.size();
            else {
                for (const std::string& s : lone.text) letters += s.size();
                for (const Unitig& n : graph.nodes) if (!n.deleted && n.seq.size() < minLen) letters += n.seq.size();
            }
            readsplace::again(files, shortpieces::kWordBytes * static_cast<double>(letters) + memplan::reading(opt_.threads), 0, "the choice of the short pieces");
        }
        if (late.wrote()) {                       // the late steps have chosen them
            shortSeqs.clear();
            shortCov.clear();
            for (const late::Piece& p : behind) { shortSeqs.push_back(p.text); shortCov.push_back(p.depth); }
            pick = shortpieces::missing(shown, shortSeqs, {}, opt_.threads);
        } else pick = pickShort(shown.empty() ? splitSeqs : shown, live, walkedSegments());
        if (shortErrors) { errorpieces::log("short", shortAsked); fired::add(fired::ShortErrors, shortAsked.errors); }
        if (!own.rows.empty()) {                  // and the copies hold some of those
            std::vector<std::string> picked;
            for (const size_t i : pick) picked.push_back(shortSeqs[i]);
            std::vector<size_t> still;
            for (const size_t i : shortpieces::missing(grown(shown.empty() ? splitSeqs : std::move(shown)), picked, {}, opt_.threads)) still.push_back(pick[i]);
            pick.swap(still);
        }
        // Records wholly in small letters: of N alone they would say nothing. The others are those of the run without the option.
        if (certainty::allN()) pick.erase(std::remove_if(pick.begin(), pick.end(), [&](size_t i) { return lone.holds(shortSeqs[i]); }), pick.end());
    }
    // Phase 2 emit-B (default off): ends.tsv and lower-case unsupported tips, k-mer self-QA and the
    // detection report, from one pass over the raw read files. Runs on the records exactly as they
    // are written; with TESSERACT_P2_TIPS_LOWERCASE only the bytes written to contigs.fasta change
    // case -- splitSeqs, the pieces, the AGP, the GFA and every statistic keep the upper-case records.
    std::vector<std::string> p2Written;
    bool p2Replaced = false;
    if (p2state.opt.needsReadPass()) {
        p2::EmitBRecords pr;
        pr.outDir = opt_.outDir;
        pr.seqs = &splitSeqs;
        // Where the second layer leaves a letter open, the records hold a placeholder: nobody should look for it in the reads.
        std::vector<std::string> audited;
        std::vector<size_t> recordOf(pieces.size(), 0);
        for (size_t j = 0; j < live.size(); ++j) recordOf[live[j]] = j;
        const std::vector<secondlayer::Letter> blanks = late.blanks();
        if (!blanks.empty()) {
            audited = splitSeqs;
            for (const secondlayer::Letter& t : blanks) audited[recordOf[t.piece]][t.at] = 'N';
            pr.seqs = &audited;
        }
        if (ownCopy) {                            // the ends of a record are those of its copies
            audited = grown(audited.empty() ? splitSeqs : std::move(audited));
            pr.seqs = &audited;
        }
        std::vector<std::string> auditedNames = allNames(), whole;
        if (cutAtN) {                             // and those of a contig that is cut are those of its pieces
            whole = audited.empty() ? splitSeqs : audited;
            audited = cuts.parts(whole);
            auditedNames = cuts.names();
            pr.seqs = &audited;
        }
        pr.names = &auditedNames;
        for (const size_t i : pick) pr.shortPieces.push_back(shortSeqs[i]);
        for (size_t j : live) pr.covs.push_back(pieces[j].cov);
        for (const owncopy::Made& m : own.made) pr.covs.push_back(m.depth);
        if (cutAtN) {
            const std::vector<double> covs = std::move(pr.covs);
            pr.covs.clear();
            for (const size_t j : cutFrom) pr.covs.push_back(covs[j]);
        }
        pr.reads = &reads_;
        pr.insert = report_.resolve.insert;
        pr.threads = opt_.threads;
        pr.libraries = opt_.libraries;
        std::vector<size_t> rawTips;
        for (const dsingle::Junction& y : singleJunctions)
            if (!y.outLeft.empty()) { pr.stretches.push_back(y.outLeft); pr.stretches.push_back(y.outRight); }
        if (!pr.stretches.empty()) pr.stretchTips = &rawTips;
        if (memplan::lean()) {                    // the words of all contigs are counted
            if (!shortPieces) sitesAway.lay(&uncertain);
            util::giveBackMemory();
            pr.room = [&](double bytes, const char* step) { readsplace::again(files, bytes + memplan::reading(opt_.threads), 0, step); };
        }
        p2Replaced = p2::runEmitBRecords(pr, p2state, p2Written);
        if (p2Replaced && cutAtN) p2Written = cuts.joined(p2Written, std::move(whole));
        if (!p2state.fileError.empty()) unwritten.push_back(p2state.fileError);
        for (size_t j = 0; j < ownSides.size() && p2Replaced; ++j) {
            std::string& t = p2Written[j];
            const size_t f = ownSides[j].first.size(), n = splitSeqs[j].size();
            ownSides[j] = {t.substr(0, f), t.substr(f + n)};
            t = t.substr(f, n);
        }
        if (p2Replaced && ownCopy) {
            for (size_t i = 0; i < own.made.size(); ++i) own.made[i].text = p2Written[live.size() + i];
            p2Written.resize(live.size());
        }
        if (p2Replaced)   // back to the letters of the records; the mask below writes the N
            for (const secondlayer::Letter& t : blanks) p2Written[recordOf[t.piece]][t.at] = splitSeqs[recordOf[t.piece]][t.at];
        size_t at = 0;
        for (dsingle::Junction& y : singleJunctions)
            if (!y.outLeft.empty() && at + 1 < rawTips.size()) {
                y.tipLeft = std::max(y.tipLeft, rawTips[at]);
                y.tipRight = std::max(y.tipRight, rawTips[at + 1]);
                at += 2;
            }
    }

    if (memplan::lean()) util::giveBackMemory();             // of the self-check, before the list of letters in doubt comes back
    sitesAway.backOrEnd();

    // Phase 2 (EVAL_PLAN_P2 s5.2): ONE per-record edit log for every W1 feature that edits a record
    // -- emit-A's R3 / F5 rows, then emit-B's lower-case tip rows -- written here, by this one writer,
    // before contigs.fasta (the lower-case tips are never written without their log). Coordinates are
    // 0-based, half-open, in the record as assembled before that edit. With those flags off no edit
    // log is written.
    // OF (TESSERACT_DROPOUT_SINGLE=1): the bases a one-fragment bridge inserted that no second read
    // and no base quality vouches for, and the flank bases its one read contradicts, are written in
    // lower case, the way an unsupported tip is -- only the bytes of contigs.fasta change -- and
    // every such bridge gets a row in the edit log.
    std::vector<std::string> singleEditRows;
    if (!singleJunctions.empty()) {
        if (!p2Replaced) { p2Written = splitSeqs; p2Replaced = true; }
        const dsingle::MarkStats ms = dsingle::markWeak(splitSeqs, splitNames, singleJunctions, p2Written, singleEditRows, opt_.threads);
        std::fprintf(stderr,
                     "[dropout-single-mark] junctions=%zu located=%zu not_located=%zu ambiguous=%zu tolerated=%zu inserted_bases=%zu "
                     "lowercased=%zu flank_lowercased=%zu\n",
                     ms.junctions, ms.located, ms.notLocated, ms.ambiguous, ms.tolerated, ms.insertedBases, ms.weakBases, ms.flankBases);
        if (ms.tipBases > 0) std::fprintf(stderr, "[single-guard-mark] tip_lowercased=%zu\n", ms.tipBases);
    }
    std::vector<std::string> p2EditRows;
    if (p2cfg.recordStage() || p2state.opt.lowercase || !singleEditRows.empty() || !placed.editRows.empty()) {
        if (p2cfg.recordStage()) p2EditRows = p2::formatEditRows(p2res, pieces);
        const std::vector<std::string> joinRows = oneplace::editRows(placed, pieces);      // the joins, by their place in the joined record
        p2EditRows.insert(p2EditRows.end(), joinRows.begin(), joinRows.end());
        if constexpr (kMeta) if (ownCopy) {       // in the record as written: behind the copy at its front
            std::unordered_map<std::string, size_t> before;
            for (const size_t i : live) before[pieces[i].name] = pieces[i].ownFront.size();
            for (std::string& row : singleEditRows) row = owncopy::moved(row, before);
            for (size_t i = p2EditRows.size() - joinRows.size(); i < p2EditRows.size(); ++i) p2EditRows[i] = owncopy::moved(p2EditRows[i], before);
        }
        p2EditRows.insert(p2EditRows.end(), p2state.edits.begin(), p2state.edits.end());
        p2EditRows.insert(p2EditRows.end(), singleEditRows.begin(), singleEditRows.end());
        if (cutAtN) p2EditRows = cuts.edits(p2EditRows);
        if (!p2::writeEditLog(opt_.outDir + "/p2_edits.tsv", p2EditRows, error)) return false;
    }
    std::vector<std::string> cutAway;            // rows of letters that no piece holds
    if (!uncertain.empty() || !ownOpen.empty() || everySmall || !heldByEnds.empty()) {
        if (!p2Replaced) { p2Written = splitSeqs; p2Replaced = true; }
        std::vector<std::string> rows, madeRows;
        std::vector<std::vector<size_t>> ownOf(ownOpen.empty() ? 0 : pieces.size());
        for (size_t i = 0; i < ownOpen.size(); ++i) { if (ownOpen[i].made) madeRows.push_back(ownOpen[i].row); else ownOf[ownOpen[i].of].push_back(i); }
        size_t concludedLetters = 0;             // small, and in own_copies.tsv
        for (const owncopy::Row& w : own.rows) concludedLetters += static_cast<size_t>(std::count(w.concluded.begin(), w.concluded.end(), 1));
        const auto addOwn = [&](size_t piece, bool front) {
            if (!ownOf.empty()) for (const size_t i : ownOf[piece]) if (ownOpen[i].front == front) rows.push_back(ownOpen[i].row);
        };
        const auto shownSmall = [](const std::vector<owncopy::OpenRow>& v) { return static_cast<size_t>(std::count_if(v.begin(), v.end(), [](const owncopy::OpenRow& y) { return y.letter != 'N'; })); };
        const size_t ownSmall = shownSmall(ownOpen);
        size_t written = 0, lowered = (certainty::allN() ? alsoOpen.size() : ownSmall) + concludedLetters;
        if constexpr (kMeta) if (certainty::allN()) lowered += shownSmall(owncopy::openRows(own, pieces, ownNames, true));
        const std::string tablePath = opt_.outDir + "/base_certainty.tsv";
        std::FILE* f = std::fopen(tablePath.c_str(), "w");
        // Rows of two genomes and rows of letters that a gene chose, or took back, have one field more (certainty::applyMask), each in a column of its own; the others get a "." there.
        const auto fields = [](const std::string& r) { return std::count(r.begin(), r.end(), '\t'); };
        const std::string header = certainty::tableHeader();
        const bool two = !genomeJunctions.empty();
        bool fine = f && std::fprintf(f, "%s%s%s\n", header.c_str(), two ? "\tother_genome" : "", byGene || brokenGenes ? "\treads_and_gene" : "") > 0;
        size_t tableRows = 0;
        const auto put = [&] {                   // contig by contig: the rows of a large metagenome would need gigabytes
            for (const std::string& r : rows) {
                const bool chosen = (byGene && r.find("\tgene_") != std::string::npos) || (brokenGenes && r.find("\tbreaks_gene\t") != std::string::npos);
                const size_t end = chosen ? r.rfind('\t') : r.size();
                fine = fine && std::fprintf(f, "%s%s%s\n", r.substr(0, end).c_str(), two && (chosen || fields(r) == fields(header)) ? "\t." : "", chosen ? r.substr(end).c_str() : byGene || brokenGenes ? "\t." : "") > 0;
            }
            tableRows += rows.size();
            rows.clear();
        };
        for (size_t j = 0; j < live.size(); ++j) {
            const EmitPiece& p = pieces[live[j]];
            addOwn(live[j], true);
            const size_t before = rows.size();
            written += certainty::applyMask(p2Written[j], splitNames[j], judgedSeqs, uncertain, p.scaffold,
                                            p.objBegin + p.cutFrontSeq.size(), &rows, certainty::fileLetters(), &lowered, p.ownFront.size());
            if (everySmall) lowered += certainty::weakEndRows(p2Written[j], splitNames[j], judgedSeqs, secondLook, p.scaffold, p.objBegin + p.cutFrontSeq.size(), rows, before, p.ownFront.size());
            addOwn(live[j], false);
            if (!cutAtN && memplan::lean()) put();
        }
        rows.insert(rows.end(), madeRows.begin(), madeRows.end());
        written += ownOpen.size() - ownSmall;
        if (!ownCopy && !ownOpen.empty()) ownLetters(p2Written);
        if (cutAtN) {
            rows = cuts.bases(rows, cutAway);
            written -= std::min(written, cuts.counts().open);
        }
        put();
        if (certainty::allN()) certainty::allNCounts() = {written + (cutAtN ? cuts.counts().open : 0), lowered};
        std::fprintf(stderr, "[base-certainty] written_n=%zu table_rows=%zu\n", written, tableRows);
        if (certainty::allN()) std::fprintf(stderr, "[base-certainty] all_n=%zu letters are N that would be in lower case without --uncertain-letters N\n", lowered);
        else if (certainty::smallLetters()) std::fprintf(stderr, "[base-certainty] small_letters=%zu written in lower case instead of N (mode %d)\n", lowered, certainty::smallLetters());
        if (f && std::fclose(f) != 0) fine = false;
        if (!fine) unwritten.push_back("write failed on " + tablePath);
    }
    if constexpr (kMeta) if (ownCopy) {
        p2Written = grown(p2Replaced ? std::move(p2Written) : splitSeqs);
        ownLetters(p2Written);
        p2Replaced = true;
        splitNames = allNames();
        std::ofstream f(opt_.outDir + "/own_copies.tsv", std::ios::binary);
        f << cuts.copies(owncopy::table(own, pieces, ownNames));
        f.close();
        if (!f) unwritten.push_back("write failed on " + opt_.outDir + "/own_copies.tsv");
    }
    const size_t recordCount = splitNames.size();
    if (cutAtN) {
        const std::vector<std::string> whole = p2Replaced ? std::move(p2Written) : splitSeqs;
        if (!cuts.fits(whole)) { error = "--cut-at-n: the contigs are not open where they were to be cut"; return false; }
        std::ofstream f(opt_.outDir + "/cut_at_n.tsv", std::ios::binary);
        f << cuts.table(whole, cutAway, certainty::tableHeader());
        f.close();
        if (!f) unwritten.push_back("write failed on " + opt_.outDir + "/cut_at_n.tsv");
        p2Written = cuts.parts(whole);
        p2Replaced = true;
        splitNames = cuts.names();
    }
    if (p2Replaced) p2::keepTipsSmall(p2Written, splitNames, p2EditRows);        // a letter that was corrected inside a tip
    // Under another name until it is whole: a run that ends here leaves no cut file that looks like an assembly.
    const std::string contigPath = opt_.outDir + "/contigs.fasta", contigPart = contigPath + ".tmp";
    if (!writeFasta(contigPart, p2Replaced ? p2Written : splitSeqs, splitNames, 80, error)) { std::remove(contigPart.c_str()); return false; }
    if (std::string why; late.copy.wrote()) {
        std::vector<std::string> texts;
        for (const secondcopy::Left& x : late.copy.whole) texts.push_back(x.text);
        if (certainty::allN()) for (std::string& t : texts) for (char& c : t) if (c >= 'a' && c <= 'z') c = 'N';
        if (!writeFasta(opt_.outDir + "/second_copies.fasta", texts, secondcopy::names(late.copy), 80, why)) unwritten.push_back(why);
    }
    if (std::string why; !thinSeqs.empty() && !writeFasta(opt_.outDir + "/thin_contigs.fasta", thinSeqs, thinNames, 80, why)) unwritten.push_back(why);
    if (!pick.empty()) {
        std::FILE* f = std::fopen(contigPart.c_str(), "ab");
        if (!f) { error = "cannot write " + contigPart; std::remove(contigPart.c_str()); return false; }
        size_t bases = 0;
        bool fine = true;
        size_t loneWritten = 0, loneBases = 0;
        for (size_t i = 0; i < pick.size(); ++i) {
            const std::string& text = shortSeqs[pick[i]];
            const bool one = lone.holds(text);
            const std::string q = one ? shortpieces::small(text) : text;
            bases += q.size();
            if (one) { ++loneWritten; loneBases += q.size(); }
            fine = std::fprintf(f, ">NODE_%zu_length_%zu_cov_%.4f_short\n", recordCount + i + 1, q.size(), printedDepthOf(text, shortCov[pick[i]])) > 0 && fine;
            for (size_t at = 0; at < q.size(); at += 80) fine = std::fprintf(f, "%s\n", q.substr(at, 80).c_str()) > 0 && fine;
        }
        if (std::fclose(f) != 0 || !fine) { error = "cannot write " + contigPart; std::remove(contigPart.c_str()); return false; }
        std::fprintf(stderr, "[short-pieces] considered=%zu written=%zu bases=%zu\n", shortSeqs.size(), pick.size(), bases);
        if (keepLone) std::fprintf(stderr, "[lone-pieces] records=%zu written=%zu bases=%zu\n", lone.text.size(), loneWritten, loneBases);
    }
    {
        const std::vector<std::string>& written = p2Replaced ? p2Written : splitSeqs;
        std::vector<size_t> bySize(written.size());
        for (size_t j = 0; j < bySize.size(); ++j) bySize[j] = j;
        std::stable_sort(bySize.begin(), bySize.end(), [&](size_t a, size_t b) { return written[a].size() > written[b].size(); });
        if (bySize.size() > 50) bySize.resize(50);
        for (const size_t j : bySize)
            report_.longest.push_back({splitNames[j], rowOf(written[j], depthOfRecord(cutAtN ? cutFrom[j] : j))});
    }
    if (std::rename(contigPart.c_str(), contigPath.c_str()) != 0) { error = "cannot write " + contigPath; return false; }
    util::saved("");
    if (lateModes.any() || memplan::lean()) std::remove(firstLayerPath.c_str());
    std::vector<EmitPiece> cutPieces;
    p2::RecordStageResult cutStage;
    if (cutAtN) cutStage = cutn::molecules(cuts, p2res, pieces, live, p2Written, cutPieces);
    const p2::RecordStageResult& molecules = cutAtN ? cutStage : p2res;
    const std::vector<EmitPiece>& moleculePieces = cutAtN ? cutPieces : pieces;
    for (const std::string& line : p2::formatCircleLr(molecules, moleculePieces)) std::fprintf(stderr, "%s\n", line.c_str());
    if (p2cfg.recordStage()) {
        std::string p2err;
        if (!p2::writeRepliconsTsv(opt_.outDir + "/replicons.tsv", molecules, moleculePieces, p2err)) {
            error = p2err;
            return false;
        }
    }
    // emit-A's members of the report.json "p2" block (r2, r3, f5); merged into the one block below.
    const std::string p2aMembers = p2::reportJsonMembers(p2cfg, report_.resolve.libGuard,
                                                         p2cfg.recordStage() ? &molecules : nullptr,
                                                         p2cfg.recordStage() ? &moleculePieces : nullptr);
    if (opt_.verbose) {
        if (gapBasesTotal > 0) {
            std::fprintf(stderr,
                         "      %s  (%zu contigs, split at %zu gap bases; "
                         "scaffolded form in scaffolds.fasta)\n",
                         contigPath.c_str(), splitNames.size(), gapBasesTotal);
        } else {
            std::fprintf(stderr, "      %s\n", contigPath.c_str());
        }
    }

    if (opt_.emitUnitigs) {
        std::vector<std::string> us;
        std::vector<double> ucov;
        graph.toContigs(static_cast<size_t>(finalK), us, ucov);
        std::vector<std::string> un;
        un.reserve(us.size());
        for (size_t i = 0; i < us.size(); ++i) {
            char nm[160];
            std::snprintf(nm, sizeof(nm), "UNITIG_%zu_length_%zu_cov_%.4f",
                          i + 1, us[i].size(), labelDepth_(us[i], ucov[i]));
            un.emplace_back(nm);
        }
        const std::string up = opt_.outDir + "/unitigs.fasta";
        if (!writeFasta(up, us, un, 80, error)) return false;
        if (opt_.verbose) std::fprintf(stderr, "      %s\n", up.c_str());
    }

    // fix 26 (TESSERACT_FIX_AGP_GFA_V2): the AGP names the records contigs.fasta holds, with
    // their final coordinates, and tiles every base the trim or dedup took from a piece with
    // the record still holding it. A gap that the read pairs left says so and how long it is (gap_note.h);
    // one of which nothing is recorded comes from a model that joined or laid out contigs, when one ran.
    if (agpGfaV2 && gapBasesTotal > 0) {
        const std::string agpPath = opt_.outDir + "/scaffolds.agp";
        const bool modelGaps = report_.organismRun || report_.layout.run;
        std::vector<GapRow> gapTable;
        if (!writeAgpV2(agpPath, outSeqs, outNames, pieces, modelGaps ? "align_genus" : "paired-ends",
                        agpStats, error, opt_.threads, &gapTable, ownNames)) {
            return false;
        }
        const auto called = [&](const std::string& contig, size_t from, size_t to) {
            const std::string at = cuts.place(contig, from, to);
            return at.substr(0, at.rfind(':'));
        };
        if (!writeGapTable(opt_.outDir + "/gaps.tsv", gapTable, outNames, pieces, graph, called, error, opt_.threads)) return false;
        if (cutAtN && !cuts.agp(agpPath, outNames, openScaffolds, error)) return false;
        if (opt_.verbose) std::fprintf(stderr, "      %s\n", agpPath.c_str());
    }
    // v1.8: what the evaluation and the graph figure are handed (both default off). The path
    // stays empty when no GFA is written; the P lines are copied only when the evaluation is on.
    std::string gfaWritten;
    std::vector<GfaPath> gfaPathsWritten;
    if (opt_.emitGfa) {
        const std::string gp = opt_.outDir + "/assembly_graph.gfa";
        // fix 26: one P-line per written contig whose own gap-free walk spells it exactly, named
        // as in contigs.fasta; the release wrote scaffold walks under scaffold names, with
        // gap steps the gap filler had since closed.
        std::vector<GfaPath> pathsV2 =
            agpGfaV2 ? contigPathsV2(walkedTexts.empty() ? outSeqs : walkedTexts, outPathOf, graph, pieces, agpStats) : std::vector<GfaPath>();
        if constexpr (kMeta) if (agpGfaV2) for (GfaPath& p : owncopy::madePaths(own, ownNames)) { pathsV2.push_back(std::move(p)); ++agpStats.pEmitted; }
        if (cutAtN) {                             // a walk spells whole segments: a piece of a contig has none
            const size_t had = pathsV2.size();
            pathsV2.erase(std::remove_if(pathsV2.begin(), pathsV2.end(), [&](const GfaPath& p) { return cuts.cut(p.name); }), pathsV2.end());
            agpStats.pEmitted -= had - pathsV2.size();
            agpStats.pDropped += had - pathsV2.size();
        }
        if (!writeGfa(gp, graph, agpGfaV2 ? pathsV2 : outPaths, report_.gfaSegments, report_.gfaLinks, error, &labelDepth_)) {
            return false;
        }
        gfaWritten = gp;
        if (v18hooks.evaluate) gfaPathsWritten = agpGfaV2 ? pathsV2 : outPaths;
        if (opt_.verbose) {
            std::fprintf(stderr, "      %s  (%s segments, %s links)\n", gp.c_str(),
                         util::commify(static_cast<long long>(report_.gfaSegments)).c_str(),
                         util::commify(static_cast<long long>(report_.gfaLinks)).c_str());
        }
    }

    logAgpGfa(agpStats);

    // Organism Model 2.0 C1: the junction ledger, located in the scaffolds as written.
    if (om2seam && om2seam->gating()) {
        std::string om2err;
        if (!om2seam->writeTsv(opt_.outDir + "/om2_seams.tsv", outSeqs, outNames, om2err))
            std::fprintf(stderr, "      warning: %s\n", om2err.c_str());
    }

    // Organism Model 2.0, C3 (default OFF: TESSERACT_OM2_OUTPUT, TESSERACT_OM2_AGP_EVIDENCE). The
    // genome/ owner view is written from the records above, which it only reads; the counter line
    // prints on every run. C1's junction ledger and C2's fills attach at `ledger`/`variants`.
    {
        om2::SurfaceInput si;
        si.outDir = opt_.outDir;
        si.scaffoldsFile = gapBasesTotal > 0;
        si.seqs = si.scaffoldsFile ? &outSeqs : ownCopy ? &p2Written : &splitSeqs;
        si.names = si.scaffoldsFile ? &outNames : &splitNames;
        si.modelRan = report_.organismRun || report_.layout.run;
        if (report_.organismRun) { si.modelPath = opt_.organismModelPath; si.modelName = report_.organismName; }
        // Integration (model code): one ledger for the writer, index = junction id: C1's rows (with
        // C2's fills attached), then C2's own rows. Handed over only when an om2 stage acted or the
        // writer was asked for: C1 in audit mode records and never acts, so its admissions are not
        // applied (every C1 row reads as admitted to scaffolds) and alone it hands nothing over.
        om2::Ledger om2All;
        std::vector<std::vector<om2::RunOwner>> om2Owner;
        om2::DnaaSketch om2Dnaa;
        const bool om2C1 = om2seam && om2seam->gating();
        const bool om2C1Act = om2C1 && om2seam->config().act();
        if (om2C1Act || om2CloseStats.enabled || om2::outputEnabled() || om2::agpEvidenceEnabled()) {
            if (om2C1) {
                om2All.j = om2seam->ledger().j;
                if (!om2C1Act) for (om2::Junction& j : om2All.j) j.admit = om2::Admit::Scaffold;
                om2Owner = om2seam->runOwners(*si.seqs);
                si.runOwner = &om2Owner;
            }
            om2All.j.insert(om2All.j.end(), om2CloseLedger.j.begin(), om2CloseLedger.j.end());
            for (int w = 0; w < 64; ++w) om2All.rotateOffset[w] = om2CloseLedger.rotateOffset[w];
            if (!om2All.j.empty()) si.ledger = &om2All;
            if (!om2Variants.empty()) si.variants = &om2Variants;
            if (om2CloseStats.dnaaLoaded) {
                std::string derr;
                if (om2Dnaa.load(om2CloseOpt.dnaa, om2::md5File(opt_.organismModelPath), derr)) {
                    si.originLocator = [&om2Dnaa](const std::string& rec) -> int64_t {
                        const om2::DnaaSketch::Hit h = om2Dnaa.locate(rec);
                        if (!h.found) return -1;
                        return h.reverse ? -2 - h.offset : h.offset;
                    };
                }
            }
            if (!om2CloseOpt.rrnPrior.empty()) si.sidecars.emplace_back("rrn_prior", om2CloseOpt.rrnPrior);
            if (!om2CloseOpt.dnaa.empty()) si.sidecars.emplace_back("dnaa", om2CloseOpt.dnaa);
            // the C1 and C2 counter lines, as printed, for the report.json om2 block
            char* cbuf = nullptr;
            size_t clen = 0;
            if (std::FILE* mf = open_memstream(&cbuf, &clen)) {
                om2::SeamContext::printCounters(om2seam.get(), mf);
                std::fclose(mf);
                const std::string lines(cbuf ? cbuf : "", clen);
                std::free(cbuf);
                size_t at = 0;
                while (at < lines.size()) {
                    size_t e = lines.find('\n', at);
                    if (e == std::string::npos) e = lines.size();
                    const std::string ln = lines.substr(at, e - at);
                    if (ln.rfind("[om2-evidence]", 0) == 0) si.stageCounters.emplace_back("om2_evidence", ln);
                    if (ln.rfind("[om2-seam]", 0) == 0) si.stageCounters.emplace_back("om2_seam", ln);
                    at = e + 1;
                }
            }
            si.stageCounters.emplace_back("om2_close", om2::formatCloseCounters(om2CloseStats));
        }
        // C4: the clonal annotator (junction labels, nearest relatives in closure.txt). Only when the
        // clonal stage ran; otherwise si.clonal stays null and the writer is exactly C3's.
        std::unique_ptr<om2::ClonalSurface> om2ClonalSurface;
        if (om2Clonal) {
            om2ClonalSurface.reset(new om2::ClonalSurface(*om2Clonal, om2seam.get(), om2ClonalStats));
            si.clonal = om2ClonalSurface.get();
        }
        const om2::SurfaceStats os = om2::writeSurface(si, report_.om2Json);
        om2::logSurfaceCounters(os);
        if (!os.ok) { error = os.error; return false; }
        // 1.5 layout-only view: scaffolds.fasta was cut at the junctions this isolate does not confirm,
        // so report.json and report.html restate their record table from the records as written.
        if (os.layoutOnly && !os.scaffoldParts.empty() && si.scaffoldsFile) {
            std::vector<ContigRecord> parts;
            parts.reserve(os.scaffoldParts.size());
            for (const auto& pr : os.scaffoldParts) {
                const std::string& q = (*si.seqs)[pr.first];
                ContigRecord rec;
                rec.length = pr.second.second - pr.second.first;
                rec.coverage = pr.first < report_.contigs.size() ? report_.contigs[pr.first].coverage : 0;
                size_t gc = 0, ns = 0;
                for (size_t i = pr.second.first; i < pr.second.second && i < q.size(); ++i) {
                    const char c = q[i];
                    if (c == 'G' || c == 'C') ++gc;
                    else if (c == 'N') ++ns;
                }
                const size_t called = rec.length - ns;
                rec.gcPercent = called ? 100.0 * static_cast<double>(gc) / static_cast<double>(called) : 0;
                rec.gapBases = ns;
                parts.push_back(rec);
            }
            report_.contigs.swap(parts);
            report_.finalize();
        }
    }
    // Organism Model 2.0 C4 counter line, on every run (zeros without TESSERACT_OM2_CLONAL).
    om2::logClonalCounters(om2ClonalStats);

    // Phase 2 emit-B: the provenance manifest, the report.json "p2" block (always written; enabled=0
    // and zero counters when every flag is off) and the counter lines (always printed).
    if (p2state.opt.provenance) {
        if (!p2prov.started()) p2prov.start(p2provIn);
        p2state.provenanceJson = p2prov.finishJson(opt_.threads, stats_.kUsed);
        p2state.provFiles = p2prov.filesHashed();
        p2state.provBytes = p2prov.bytesHashed();
    }
    report_.p2Json = p2::p2BlockJson(p2state, p2aMembers, p2cfg.any());
    // v1.8 SC: the strand formula of this library (empty unless a strand switch ran).
    report_.selfcalJson = selfcal::reportJson();
    report_.selfcalHtml = selfcal::reportHtml();
    {
        AssemblyReport::P2Html& h = report_.p2;
        h.selfQa = p2state.sqa.ran;
        if (h.selfQa) {
            h.alarm = p2state.sqa.alarm;
            h.verdict = p2::selfQaVerdict(p2state.sqa);
            h.completeness = p2state.sqa.completeness;
            h.qvRead0 = p2state.sqa.qvRead0;
            h.missingGt10x = p2state.sqa.missingBpEst(p2::kSqaBins - 1);
            h.missing3to10 = p2state.sqa.missingBpEst(p2::kSqaBins - 2);
            h.spikeSolid = p2state.sqa.spikeSolid;
            h.spikeRef = p2state.sqa.spikeRef;
        }
        h.ends = p2state.endsRan;
        if (h.ends) {
            h.endRows = p2state.ends.ends;
            h.endsAudited = p2state.ends.audited;
            h.tipEnds = p2state.ends.tipEnds;
            h.tipBases = p2state.ends.tipBases;
            h.lowercasedBases = p2state.ends.lowercasedBases;
        }
        h.detect = p2state.det.ran;
        if (h.detect && !p2state.det.scores.empty()) {
            h.detectBest = p2state.det.scores[0].name;
            h.detectBestScore = p2state.det.best();
            h.detectCall = p2state.det.accepted() ? p2state.det.scores[0].name : std::string("none");
        }
        h.provenance = p2state.opt.provenance;
    }
    p2::logEmitBCounters(p2state, stderr);

    // v1.8 hooks, both default OFF and report-only: contigs.fasta, scaffolds.* and the GFA are
    // already written above and neither hook touches them.
    //   evaluate::run         TESSERACT_EVALUATE=1          -> report_.evaluation (report.json
    //                                                          "evaluation", report.html section)
    //   report_graph::render  TESSERACT_GRAPH_FIGURE_CMD    -> report_.graphFigureHtml (report.html
    //                                                          section, <outdir>/graph.svg)
    // Off, each returns an empty result at once and both reports are the release's byte for
    // byte. They run before the timing below is taken, so the reported wall time and peak memory
    // include them, and before report.json / report.html, which read `report_`.
    {
        ledger::flush();   // the evaluation's join layer reads decisions.tsv from disk
        evaluate::Input ev;
        ev.outDir = opt_.outDir;
        ev.contigsPath = contigPath;
        ev.gfaPath = gfaWritten;
        ev.names = &splitNames;
        ev.seqs = p2Replaced ? &p2Written : &splitSeqs;
        ev.paths = &gfaPathsWritten;
        ev.graph = &graph;
        ev.libraries = &opt_.libraries;
        ev.insert = report_.resolveRun ? &report_.resolve.insert : nullptr;
        ev.report = &report_;
        ev.k = finalK;
        ev.threads = opt_.threads;
        ev.maxReadLength = report_.maxReadLength;
        report_.evaluation = evaluate::run(ev);
        report_.graphFigureHtml = report_graph::render(
            gfaWritten, opt_.outDir, report_.evaluation.ran ? report_.evaluation.highlightSegments : std::vector<std::string>());
        // 1.9.2 (TESSERACT_GRAPH_VIEW, on): the graph as data, drawn by the browser that opens the report.
        report_graph_view::Input gv;
        gv.gfaPath = gfaWritten;
        gv.names = ev.names;
        gv.seqs = ev.seqs;
        if (report_.evaluation.ran) gv.highlight = report_.evaluation.highlightSegments;
        report_.graphViewHtml = report_graph_view::render(gv);
    }

    stats_.contigs = report_.contigs.size();   // == outSeqs.size() unless the 1.5 layout-only view cut scaffolds
    stats_.totalLength = report_.totalLength;
    stats_.largest = report_.largest;
    stats_.n50 = report_.n50;
    stats_.gcPercent = report_.gcPercent;
    stats_.meanCoverage = report_.meanCoverage;
    stats_.seconds = total.elapsed();
    report_.totalSeconds = before_.seconds + stats_.seconds;     // with the steps before a save point that this run went on from
    report_.peakMemoryBytes = static_cast<double>(util::peakMemoryBytes());
    report_.readsJson = readsplace::json();
    noteMemory("the writing of the results");

    {
        std::string err;
        const std::string jp = opt_.outDir + "/report.json";
        if (writeJsonReport(jp, report_, err)) {
            if (opt_.verbose) std::fprintf(stderr, "      %s\n", jp.c_str());
        } else {
            unwritten.push_back(err);
        }
    }
    if (opt_.emitHtml) {
        std::string err;
        const std::string hp = opt_.outDir + "/report.html";
        if (writeHtmlReport(hp, report_, err)) {
            if (opt_.verbose) std::fprintf(stderr, "      %s\n", hp.c_str());
        } else {
            unwritten.push_back(err);
        }
    }
    ledgerScope.close();
    if (ledgerScope.on && !ledger::lastClosed().unwritten.empty()) unwritten.push_back("write failed on " + ledger::lastClosed().unwritten);
    if (!unwritten.empty()) {
        error = unwritten[0];
        for (size_t i = 1; i < unwritten.size(); ++i) error += "; " + unwritten[i];
        error += " (contigs.fasta is complete)";
        return false;
    }
    if (!diagnosticBatch.finishChild(stats_.seconds, error)) return false;
    return true;
}

void AssemblyReport::finalize() {
    totalLength = 0;
    gapBases = 0;
    largest = 0;
    double covWeighted = 0, gcWeighted = 0;
    size_t calledTotal = 0;
    for (const ContigRecord& c : contigs) {
        totalLength += c.length;
        gapBases += c.gapBases;
        largest = std::max(largest, c.length);
        covWeighted += c.coverage * static_cast<double>(c.length);
        const size_t called = c.length - c.gapBases;
        gcWeighted += c.gcPercent * static_cast<double>(called);
        calledTotal += called;
    }
    meanCoverage = totalLength ? covWeighted / static_cast<double>(totalLength) : 0;
    gcPercent = calledTotal ? gcWeighted / static_cast<double>(calledTotal) : 0;

    std::vector<size_t> lens;
    lens.reserve(contigs.size());
    for (const ContigRecord& c : contigs) lens.push_back(c.length);
    ::steady::sort(lens.begin(), lens.end(), std::greater<size_t>());
    size_t acc = 0;
    n50 = n90 = l50 = 0;
    for (size_t i = 0; i < lens.size(); ++i) {
        acc += lens[i];
        if (!n50 && acc * 2 >= totalLength) { n50 = lens[i]; l50 = i + 1; }
        if (!n90 && acc * 10 >= totalLength * 9) { n90 = lens[i]; break; }
    }
}

}  // namespace ts
