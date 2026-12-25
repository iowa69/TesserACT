// Self-calibration stage v1: the strand model, its gate and the shared decisions. See selfcal.h.
#include "selfcal.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <numeric>

#include "graph.h"
#include "ledger.h"
#include "seqio.h"
#include "util.h"

namespace ts {
namespace selfcal {

namespace {

constexpr size_t kLongMin = 600;          // bp of a "long unique" unitig
constexpr size_t kShortMax = 700;         // bp: the gate's "short" unitigs (arm size)
constexpr size_t kShortMin = 20;          // short unitigs the gate needs
constexpr uint32_t kShortMinReads = 8;
constexpr size_t kMaxShort = 6000;
constexpr double kFloorShareCap = 0.3;
constexpr size_t kChunkKmers = 300;       // k-mers per real chunk (about one read)
constexpr size_t kMaxChunks = 3000;
constexpr size_t kMaxErrCands = 5000;
constexpr uint32_t kMinSampled = 4;       // sampled k-mers an arm needs before it may be called
constexpr uint32_t kMinReads = 3;         // reads (n) an arm needs before it may be called
constexpr uint32_t kKeptMinReads = 8;
constexpr double kKeptMinMinor = 0.2;
constexpr double kFloorTail = 0.01;       // SC-4: lower-tail probability under the real prior that sets the n-dependent REAL floor
constexpr double kEpsCap = 0.25;          // the error model's leak is at most this (was 0.15: saturated at k=21 and made locus-skewed real unitigs hard errors)
constexpr double kMaxFalseError = 0.01;   // the gate's bar on the measured false-error rate (upper bound)
constexpr double kWilsonZ = 1.2816;       // one-sided 90 % Wilson bound on the ERROR-call rate of the cleaned sample
constexpr size_t kArmWindow = 100;        // k-mers of a window of a long unitig: an arm-sized piece of real sequence
constexpr int kPartnerHamming = 2;        // a short unitig with a sibling this close (same length) is an error copy or an allele, not a sample of real sequence

double lchoose(uint32_t n, uint32_t m) {
    return std::lgamma(n + 1.0) - std::lgamma(m + 1.0) - std::lgamma(n - m + 1.0);
}

// Model that survives from one rung to the next: the library does not change with k.
Model& seedModel() {
    static Model m;
    return m;
}

double quantile(std::vector<double> v, double q) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const size_t i = static_cast<size_t>(std::floor(q * static_cast<double>(v.size() - 1) + 0.5));
    return v[std::min(i, v.size() - 1)];
}


// ---- debug dump (TESSERACT_SELFCAL_DUMP): evidence for diagnosing the gate; never read by a decision ----
int g_dumpRound = 0;

struct ShortRec {
    bool excluded = false;      // under errRatio x a sibling: not in the gate's sample (dumped for comparison)
    double bestSib = 0;
    size_t links0 = 0, links1 = 0, nSib = 0;
    uint32_t u = 0;
    size_t len = 0;
    double cov = 0;
    uint32_t n = 0;
    uint64_t fwd = 0, rev = 0, bm = 0;
    double minor = 0;
    std::vector<std::pair<uint64_t, uint64_t>> blocks;
    std::string seq;
};
struct ChunkRec { uint32_t u = 0; size_t pos = 0; uint32_t n = 0; uint64_t fwd = 0, rev = 0; double minor = 0; };
struct ObsRec { std::string seq; uint32_t u = 0; size_t len = 0; double cov = 0, ratio = 0, minor = 0; uint32_t n = 0, m = 0; uint64_t fwd = 0, rev = 0; };
struct DumpData {
    std::vector<ShortRec> shorts;
    std::vector<ChunkRec> chunks;
    std::vector<ObsRec> obs;
    size_t shortExcluded = 0;   // short single-copy unitigs left out because they sit under errRatio x a sibling
    double ref = 0;
};

std::ofstream openDump(const std::string& dir, int k, const char* name, const char* header) {
    { std::error_code ec; std::filesystem::create_directories(dir, ec); }
    const std::string path = dir + "/k" + std::to_string(k) + "." + name + ".tsv";
    bool fresh = true;
    {
        std::ifstream t(path);
        fresh = !t.good() || t.peek() == std::ifstream::traits_type::eof();
    }
    std::ofstream o(path, std::ios::app);
    if (fresh) o << header << "\n";
    return o;
}

}  // namespace

namespace {
void writeFitDump(const std::string& dir, int k, int round, const Model& M, const DumpData& D, const Config& cfg) {
    if (dir.empty()) return;
    const uint32_t nTest = static_cast<uint32_t>(std::max(8.0, std::floor(0.3 * M.depth + 0.5)));
    {
        std::ofstream o = openDump(dir, k, "fit",
            "round\tgate\tdepth\tkappa\teps\tlong_unitigs\tchunks\treal_q05\tshort_unitigs\tshort_excluded_sibling\tshort_q05\treal_floor\tmodel_alpha\tfalse_err_measured\tfalse_err_ub\tpartner_excluded\tkappa_arm\tn_test\tref_depth\terr_band\terr_cands\terr_hit\terr_exp");
        o << round << '\t' << M.gateWhy << '\t' << M.depth << '\t' << M.kappa << '\t' << M.eps << '\t' << M.longUnitigs << '\t'
          << M.realChunks << '\t' << M.realQ05 << '\t' << M.shortUnitigs << '\t' << D.shortExcluded << '\t' << M.shortQ05 << '\t'
          << M.realFloorShare << '\t' << M.modelAlpha << '\t' << M.falseErr << '\t' << M.falseErrUb << '\t' << M.partnerExcluded << '\t' << M.kappaArm << '\t' << nTest << '\t' << D.ref << '\t' << M.errBand << '\t' << M.errCands
          << '\t' << M.errHit << '\t' << M.errExp << "\n";
    }
    {
        std::ofstream o = openDump(dir, k, "gate_short",
            "round\tk\tunitig\tlen\tcov\tref_depth\tn\tfwd\trev\tblock_minor\tminor\tnblocks\tblocks_fr\tn_test\tp_false_error\tfalse_error\tgate\texcluded\tbest_sib_cov\tn_sib\tlinks0\tlinks1\tseq");
        for (const ShortRec& r : D.shorts) {
            const double pfe = M.fitted && M.protect ? M.pErrorGivenShare(nTest, r.minor) : -1.0;
            std::string bl;
            for (size_t i = 0; i < r.blocks.size(); ++i) {
                if (i) bl += ';';
                bl += std::to_string(r.blocks[i].first) + ":" + std::to_string(r.blocks[i].second);
            }
            o << round << '\t' << k << '\t' << r.u << '\t' << r.len << '\t' << r.cov << '\t' << D.ref << '\t' << r.n << '\t' << r.fwd
              << '\t' << r.rev << '\t' << r.bm << '\t' << r.minor << '\t' << r.blocks.size() << '\t' << bl << '\t' << nTest << '\t'
              << pfe << '\t' << (pfe >= 0.5 ? 1 : 0) << '\t' << M.gateWhy << '\t' << (r.excluded ? 1 : 0) << '\t' << r.bestSib << '\t' << r.nSib << '\t' << r.links0 << '\t' << r.links1 << '\t' << r.seq << "\n";
        }
    }
    {
        std::ofstream o = openDump(dir, k, "gate_long", "round\tunitig\tpos\tn\tfwd\trev\tminor");
        for (const ChunkRec& c : D.chunks)
            o << round << '\t' << c.u << '\t' << c.pos << '\t' << c.n << '\t' << c.fwd << '\t' << c.rev << '\t' << c.minor << "\n";
    }
    {
        std::ofstream o = openDump(dir, k, "errband", "round\tk\tunitig\tlen\tcov\tratio\tn\tfwd\trev\tminor\tin_band\tclass\tseq");
        for (const ObsRec& r : D.obs) {
            const char* cls = "UND";
            if (M.logBF(r.n, r.m) <= std::log(M.bfError)) cls = "ERROR";
            else if (M.logBF(r.n, r.m) >= std::log(M.bfReal) && r.m >= M.realFloorM(r.n)) cls = "REAL";
            o << round << '\t' << k << '\t' << r.u << '\t' << r.len << '\t' << r.cov << '\t' << r.ratio << '\t' << r.n << '\t' << r.fwd
              << '\t' << r.rev << '\t' << r.minor << '\t' << (r.ratio <= M.errBand ? 1 : 0) << '\t' << cls << '\t' << r.seq << "\n";
        }
    }
    (void)cfg;
}
}  // namespace

namespace {

}  // namespace

// ---------------------------------------------------------------------------
// Model
// ---------------------------------------------------------------------------

double Model::logBF(uint32_t n, uint32_t m) const {
    if (m > n / 2) m = n - m;
    const double a = std::max(1.0, kappa) / 2.0;
    const double lbb = lchoose(n, m) + std::lgamma(m + a) + std::lgamma(n - m + a) - std::lgamma(n + 2 * a) -
                       (2 * std::lgamma(a) - std::lgamma(2 * a));
    // The two strands fold into "minor": below n/2 either strand can be the minor one.
    const double lreal = (2 * m < n) ? lbb + std::log(2.0) : lbb;
    const double e = std::min(0.5, std::max(1e-6, eps));
    const double lerr = lchoose(n, m) + m * std::log(e) + (n - m) * std::log1p(-e);
    return lreal - lerr;
}

double Model::pErrorGivenShare(uint32_t n, double f) const {
    f = std::min(1.0 - 1e-9, std::max(1e-9, f));
    const double thr = std::log(bfError);
    double p = 0.0;
    for (uint32_t x = 0; x <= n; ++x) {
        const uint32_t minor = std::min(x, n - x);
        if (logBF(n, minor) > thr) continue;
        p += std::exp(lchoose(n, x) + x * std::log(f) + (n - x) * std::log1p(-f));
    }
    return p;
}

namespace {
// P(minor strand count = j) of an arm of n reads under the folded beta-binomial prior with parameter a.
double foldedPmf(uint32_t n, uint32_t j, double a) {
    const double norm = 2 * std::lgamma(a) - std::lgamma(2 * a);
    auto bb = [&](uint32_t x) {
        return std::exp(lchoose(n, x) + std::lgamma(x + a) + std::lgamma(n - x + a) - std::lgamma(n + 2.0 * a) - norm);
    };
    double p = bb(j);
    if (2 * j < n) p += bb(n - j);
    return p;
}
}  // namespace

double Model::pitReal(uint32_t n, uint32_t m) const {
    if (n == 0) return 0.5;
    m = std::min(m, n / 2);
    const double a = std::max(1.0, kappa) / 2.0;
    double below = 0.0;
    for (uint32_t j = 0; j < m; ++j) below += foldedPmf(n, j, a);
    return std::min(1.0, below + 0.5 * foldedPmf(n, m, a));
}

uint32_t Model::realFloorM(uint32_t n) const {
    const uint32_t cap = static_cast<uint32_t>(std::ceil(realFloorShare * static_cast<double>(n) - 1e-9));
    if (cap == 0) return 0;
    const double a = std::max(1.0, kappa) / 2.0;
    double cum = 0.0;
    for (uint32_t j = 0; j < cap && j <= n / 2; ++j) {
        cum += foldedPmf(n, j, a);
        if (cum >= kFloorTail) return j;
    }
    return cap;
}

double Model::pErrorUnderPrior(uint32_t n, double kap) const {
    const double a = std::max(1.0, kap > 0 ? kap : kappa) / 2.0;
    const double thr = std::log(bfError);
    double p = 0.0;
    for (uint32_t x = 0; x <= n; ++x) {
        const uint32_t minor = std::min(x, n - x);
        if (logBF(n, minor) > thr) continue;
        p += std::exp(lchoose(n, x) + std::lgamma(x + a) + std::lgamma(n - x + a) - std::lgamma(n + 2 * a) -
                      (2 * std::lgamma(a) - std::lgamma(2 * a)));
    }
    return p;
}

double Model::wilsonUpper(size_t hits, size_t n) {
    if (n == 0) return 1.0;
    const double N = static_cast<double>(n), p = static_cast<double>(hits) / N, z2 = kWilsonZ * kWilsonZ;
    const double centre = p + z2 / (2 * N);
    const double half = kWilsonZ * std::sqrt(p * (1 - p) / N + z2 / (4 * N * N));
    return std::min(1.0, (centre + half) / (1 + z2 / N));
}

size_t Model::minGateSample() {
    size_t n = 20;
    while (wilsonUpper(0, n) > kMaxFalseError && n < 100000) ++n;
    return n;
}

void Model::finalizeGate() {
    gate = false;
    borderline = false;
    if (!protect) return;
    const uint32_t nTest = static_cast<uint32_t>(std::max(8.0, std::floor(0.3 * depth + 0.5)));
    // The model's own alpha is a diagnostic. The gate measures: the classifier's ERROR-call rate, at this model's eps and
    // each window's own read count, on arm windows of long single-copy unitigs (real whatever the strand), against the 1 %
    // bar through a Wilson upper bound.
    modelAlpha = pErrorUnderPrior(nTest, kappaArm > 0 ? kappaArm : kappa);
    falseErrHits = 0;
    const double lerr = std::log(bfError);
    for (const auto& o : gateObs) if (logBF(o.first, o.second) <= lerr) ++falseErrHits;
    const size_t N = gateObs.size();
    falseErr = N ? static_cast<double>(falseErrHits) / static_cast<double>(N) : 0.0;
    falseErrUb = wilsonUpper(falseErrHits, N);
    // The prior check tolerates the sample's own one-strand load, measured on the sample (not a constant).
    const double nS = static_cast<double>(std::max<size_t>(1, shortUnitigs));
    const double contam = oneStrandLoad;
    const bool misfit = pit05 > 0.05 + contam + 3.0 * std::sqrt(0.05 * 0.95 / nS) ||
                        pit10 > 0.10 + contam + 3.0 * std::sqrt(0.10 * 0.90 / nS);
    if (depth < 16) gateWhy = "low_depth";
    else if (shortQ05 < 0.2) gateWhy = "strand_skew";
    else if (eps >= kEpsCap - 1e-9) gateWhy = "eps_at_cap";
    else if (misfit) gateWhy = "prior_misfit";
    else if (N < minGateSample()) gateWhy = "few_arm_windows";
    else if (falseErrUb > kMaxFalseError) gateWhy = "false_error_rate";
    else {
        gate = true;
        borderline = shortQ05 < 0.3;
        gateWhy = borderline ? "on(borderline)" : "on";
    }
}

Call Model::classify(const strand::ArmEvidence& arm, const strand::ArmEvidence* kept) const {
    Call c;
    c.evaluated = true;
    c.sampled = arm.sampled();
    c.minor = arm.minorShare();
    if (kept) {
        c.haveKept = kept->sampled() >= kMinSampled;
        c.keptN = static_cast<uint32_t>(std::lround(kept->medianCount()));
        c.keptMinor = kept->sampled() ? kept->minorShare() : -1.0;
    }
    const double med = arm.medianCount();
    c.n = static_cast<uint32_t>(std::lround(med));
    if (c.sampled < kMinSampled || c.n < kMinReads) { c.why = "n<3"; return c; }
    uint32_t m = static_cast<uint32_t>(std::lround(c.minor * static_cast<double>(c.n)));
    m = std::min(m, c.n / 2);
    c.m = m;
    c.logBF = logBF(c.n, m);
    if (c.logBF >= std::log(bfReal)) {
        // A real arm is read from both strands. One whose minor-strand count is in the real prior's own lower tail at
        // THIS read count (SC-4) fits the real model badly and the error model worse: it is neither, so it stays
        // undecided. The tail is read-count dependent: a few reads cannot show a leak, many reads can.
        if (c.m >= realFloorM(c.n)) c.cls = Cls::Real;
        else c.why = "leaky";
        return c;
    }
    if (c.logBF <= std::log(bfError)) {
        if (c.haveKept && c.keptN >= kKeptMinReads && c.keptMinor >= kKeptMinMinor) c.cls = Cls::Error;
        else c.why = "kept_unbalanced";
    }
    return c;
}

std::string Call::note() const {
    char b[160];
    std::snprintf(b, sizeof(b), "strand n=%u;minor=%.3f;kept_minor=%.3f;bf=%.3g", n, minor, keptMinor,
                  std::exp(std::min(logBF, 600.0)));
    return b;
}

// ---------------------------------------------------------------------------
// Fit
// ---------------------------------------------------------------------------

namespace {
Model fitModelImpl(const UnitigGraph& g, const strand::Table& t, const Config& cfg, DumpData* D) {
    Model M;
    M.fitted = true;
    M.gateWhy = "few_long_unitigs";
    const int k = g.k();
    std::vector<uint32_t> lng;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (!g.nodes[u].deleted && g.nodes[u].seq.size() >= kLongMin) lng.push_back(u);
    }
    M.longUnitigs = lng.size();
    if (lng.size() < 2) return M;
    std::vector<uint32_t> byLen = lng;
    std::sort(byLen.begin(), byLen.end(), [&](uint32_t a, uint32_t b) {
        if (g.nodes[a].seq.size() != g.nodes[b].seq.size()) return g.nodes[a].seq.size() > g.nodes[b].seq.size();
        return a < b;
    });
    if (byLen.size() > 400) byLen.resize(400);
    const double ref = g.weightedMedianCoverage(byLen, 400);
    if (D) D->ref = ref;
    if (!(ref > 0)) return M;

    // ---- real: chunks of long unitigs at single-copy depth ----
    struct Chunk { double f; double minor; uint32_t n; };
    std::vector<Chunk> chunks;
    for (uint32_t u : lng) {
        if (chunks.size() >= kMaxChunks) break;
        const Unitig& U = g.nodes[u];
        if (U.coverage < 0.7 * ref || U.coverage > 1.3 * ref) continue;
        for (size_t pos = 0; pos + static_cast<size_t>(k) <= U.seq.size(); pos += kChunkKmers) {
            if (chunks.size() >= kMaxChunks) break;
            const std::string piece = U.seq.substr(pos, kChunkKmers + static_cast<size_t>(k) - 1);
            strand::ArmEvidence ev;
            t.evidence(piece, ev);
            if (ev.sampled() < 12) continue;
            const uint32_t n = static_cast<uint32_t>(std::lround(ev.medianCount()));
            if (n < kMinReads) continue;
            if (ev.fwd + ev.rev == 0) continue;
            // f: the share of the one strand the chunk's blocks lean away from, i.e. its minor share
            chunks.push_back(Chunk{ev.minorShare(), ev.minorShare(), n});
            if (D) { ChunkRec cr; cr.u = u; cr.pos = pos; cr.n = n; cr.fwd = ev.fwd; cr.rev = ev.rev; cr.minor = ev.minorShare(); D->chunks.push_back(cr); }
        }
    }
    M.realChunks = chunks.size();
    if (chunks.size() < 30) { M.gateWhy = "few_chunks"; return M; }

    // ---- the false-error sample (R4-1): ARM-SIZED WINDOWS of the long single-copy unitigs ----
    // The gate must measure what the classifier does to real sequence at arm size, on a sample whose membership does not
    // depend on strand. Short unitigs cannot be that sample: on E. coli library 2 the cleaned short sample still holds 1 to 4 % one-strand
    // unitigs that are in neither the reference nor the isolate's SPAdes contigs (deep systematic errors on a trunk, no
    // partner in the graph), and the measured rate there is the library's error load, not the classifier's false-error rate.
    // A window of a 600 bp or longer unitig at single-copy depth is real sequence read at arm size (kArmWindow k-mers).
    {
        std::vector<std::pair<uint32_t, uint32_t>> wins;
        for (uint32_t u : lng) {
            const Unitig& U = g.nodes[u];
            if (U.coverage < 0.7 * ref || U.coverage > 1.3 * ref) continue;
            for (size_t pos = 0; pos + static_cast<size_t>(k) <= U.seq.size(); pos += kArmWindow) {
                const std::string piece = U.seq.substr(pos, kArmWindow + static_cast<size_t>(k) - 1);
                if (piece.size() < kArmWindow / 2 + static_cast<size_t>(k)) break;   // a ragged end is not an arm
                strand::ArmEvidence ev;
                t.evidence(piece, ev);
                if (ev.sampled() < kMinSampled) continue;
                const uint32_t n = static_cast<uint32_t>(std::lround(ev.medianCount()));
                if (n < kShortMinReads) continue;
                wins.emplace_back(n, std::min<uint32_t>(static_cast<uint32_t>(std::lround(ev.minorShare() * n)), n / 2));
            }
        }
        if (wins.size() <= kMaxShort) M.gateObs = wins;
        else for (size_t i = 0; i < kMaxShort; ++i) M.gateObs.push_back(wins[i * wins.size() / kMaxShort]);
    }

    // ---- the gate's sample: SHORT, single-copy, non-weak unitigs with enough reads (arm size) ----
    // Sample hygiene (diagnosis): every eligible unitig is a candidate, and a capped sample is an even stride over
    // all of them, not the first 6,000 by index (the first ids of a raw graph are not the library).
    struct Elig { uint32_t u; double bestSib; size_t nSib; };
    std::vector<Elig> elig;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() > kShortMax || U.seq.size() < static_cast<size_t>(k)) continue;
        if (U.coverage < 0.5 * ref || U.coverage > 1.3 * ref) continue;
        double dbgBestSib = 0;
        size_t dbgNSib = 0;
        {
            // Not a candidate of the rules the gate guards: a branch below errRatio x a sibling at one of its
            // junctions is what the classifier is to judge, not a sample of real sequence. On a GC-biased
            // library a one-strand systematic error hanging on a 4x-deep path sits at single-copy depth, and
            // counted here it closes the gate of the very library that needs it (E. coli library 2: short q05 0.000).
            double bestSib = 0;
            for (int e = 0; e < 2; ++e) {
                for (const Link& l : U.ends[e]) {
                    if (l.to == u || g.nodes[l.to].deleted) continue;
                    for (const Link& sib : g.nodes[l.to].ends[l.toEnd]) {
                        if (sib.to == u || g.nodes[sib.to].deleted) continue;
                        bestSib = std::max(bestSib, g.nodes[sib.to].coverage);
                        ++dbgNSib;
                    }
                }
            }
            dbgBestSib = bestSib;
            if (bestSib > 0 && U.coverage < std::max(cfg.errRatio, cfg.undRatio) * bestSib) {
                if (D) {
                    ++D->shortExcluded;
                    strand::ArmEvidence ex;
                    std::vector<std::pair<uint64_t, uint64_t>> eb;
                    ex.blocks = &eb;
                    t.evidence(U.seq, ex);
                    ex.blocks = nullptr;
                    if (ex.sampled() >= 4 && static_cast<uint32_t>(std::lround(ex.medianCount())) >= kShortMinReads) {
                        ShortRec sr; sr.excluded = true; sr.bestSib = bestSib; sr.nSib = dbgNSib; sr.links0 = U.ends[0].size(); sr.links1 = U.ends[1].size();
                        sr.u = u; sr.len = U.seq.size(); sr.cov = U.coverage;
                        sr.n = static_cast<uint32_t>(std::lround(ex.medianCount())); sr.fwd = ex.fwd; sr.rev = ex.rev; sr.bm = ex.blockMinor;
                        sr.minor = ex.minorShare(); sr.blocks = eb; sr.seq = U.seq;
                        D->shorts.push_back(sr);
                    }
                }
                continue;
            }
        }
        // R4-1: a short unitig with a partner is not a sample of real sequence whatever its coverage ratio: an error copy of
        // the path beside it (Hamming 1 or 2), a parallel arm of a bubble, or a tip. The coverage-ratio test above leaks
        // 5 to 19 % of them. What stays has no neighbour that could be its other allele or its error copy.
        {
            bool partner = U.ends[0].empty() != U.ends[1].empty();   // a tip
            for (int e = 0; e < 2 && !partner; ++e) {
                for (const Link& l : U.ends[e]) {
                    if (partner) break;
                    if (l.to == u || g.nodes[l.to].deleted) continue;
                    for (const Link& sib : g.nodes[l.to].ends[l.toEnd]) {
                        if (sib.to == u || g.nodes[sib.to].deleted) continue;
                        const Unitig& S = g.nodes[sib.to];
                        // parallel arm: the sibling also reaches a neighbour of this unitig's other end
                        for (const Link& o : U.ends[1 - e]) {
                            for (int se = 0; se < 2 && !partner; ++se)
                                for (const Link& sl : S.ends[se]) if (sl.to == o.to && sl.to != u && sl.to != sib.to) { partner = true; break; }
                            if (partner) break;
                        }
                        if (partner) break;
                        if (S.seq.size() == U.seq.size()) {
                            auto ham = [&](const std::string& a, const std::string& b) {
                                int d = 0;
                                for (size_t i = 0; i < a.size() && d <= kPartnerHamming; ++i) d += a[i] != b[i];
                                return d;
                            };
                            if (ham(U.seq, S.seq) <= kPartnerHamming || ham(U.seq, reverseComplement(S.seq)) <= kPartnerHamming) { partner = true; break; }
                        }
                    }
                }
            }
            if (partner) { ++M.partnerExcluded; continue; }
        }
        elig.push_back(Elig{u, dbgBestSib, dbgNSib});
    }
    M.sampleEligible = elig.size();
    std::vector<Elig> picked;
    if (elig.size() <= kMaxShort) picked = elig;
    else for (size_t i = 0; i < kMaxShort; ++i) picked.push_back(elig[i * elig.size() / kMaxShort]);
    struct ShortObs { uint32_t n; double minor; };
    std::vector<ShortObs> shortObs;
    std::vector<double> shortMinor;
    for (const Elig& el : picked) {
        const uint32_t u = el.u;
        const Unitig& U = g.nodes[u];
        const double dbgBestSib = el.bestSib;
        const size_t dbgNSib = el.nSib;
        strand::ArmEvidence ev;
        std::vector<std::pair<uint64_t, uint64_t>> blk;
        if (D) ev.blocks = &blk;
        t.evidence(U.seq, ev);
        ev.blocks = nullptr;
        if (ev.sampled() < 4) continue;
        if (static_cast<uint32_t>(std::lround(ev.medianCount())) < kShortMinReads) continue;
        shortMinor.push_back(ev.minorShare());
        shortObs.push_back(ShortObs{static_cast<uint32_t>(std::lround(ev.medianCount())), ev.minorShare()});

        if (D) {
            ShortRec sr; sr.bestSib = dbgBestSib; sr.nSib = dbgNSib; sr.links0 = U.ends[0].size(); sr.links1 = U.ends[1].size();
            sr.u = u; sr.len = U.seq.size(); sr.cov = U.coverage;
            sr.n = static_cast<uint32_t>(std::lround(ev.medianCount())); sr.fwd = ev.fwd; sr.rev = ev.rev; sr.bm = ev.blockMinor;
            sr.minor = ev.minorShare(); sr.blocks = blk; sr.seq = U.seq;
            D->shorts.push_back(sr);
        }
    }
    M.shortUnitigs = shortMinor.size();
    M.shortQ05 = quantile(shortMinor, 0.05);
    {
        std::vector<double> ns, minors;
        double v = 0;
        for (const Chunk& c : chunks) {
            ns.push_back(c.n);
            minors.push_back(c.minor);
            v += (c.f - 0.5) * (c.f - 0.5);
        }
        v /= static_cast<double>(chunks.size());
        M.depth = quantile(ns, 0.5);
        M.realQ05 = quantile(minors, 0.05);
        M.kappa = std::min(5000.0, std::max(2.0, 0.25 / std::max(v, 1e-9) - 1.0));
    }

    // ---- error: short branches far below a sibling at their junction ----
    struct Cand { uint32_t u; double ratio; };
    std::vector<Cand> cands;
    for (uint32_t u = 0; u < g.nodes.size() && cands.size() < kMaxErrCands * 4; ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() > 2000 || !(U.coverage > 0)) continue;
        double best = 0;
        for (int e = 0; e < 2; ++e) {
            for (const Link& l : U.ends[e]) {
                if (l.to == u || g.nodes[l.to].deleted) continue;
                for (const Link& sib : g.nodes[l.to].ends[l.toEnd]) {
                    if (sib.to == u || g.nodes[sib.to].deleted) continue;
                    best = std::max(best, g.nodes[sib.to].coverage);
                }
            }
        }
        if (best > 0 && U.coverage <= 0.1 * best) cands.push_back(Cand{u, U.coverage / best});
    }
    struct Obs { uint32_t n; uint32_t m; double minor; double ratio; };
    std::vector<Obs> obs;
    for (const Cand& c : cands) {
        if (obs.size() >= kMaxErrCands) break;
        strand::ArmEvidence ev;
        t.evidence(g.nodes[c.u].seq, ev);
        if (ev.sampled() < kMinSampled) continue;
        const uint32_t n = static_cast<uint32_t>(std::lround(ev.medianCount()));
        if (n < kMinReads) continue;
        const uint32_t m = std::min<uint32_t>(static_cast<uint32_t>(std::lround(ev.minorShare() * n)), n / 2);
        obs.push_back(Obs{n, m, ev.minorShare(), c.ratio});
        if (D) { ObsRec orr; orr.u = c.u; orr.len = g.nodes[c.u].seq.size(); orr.cov = g.nodes[c.u].coverage; orr.ratio = c.ratio; orr.minor = ev.minorShare(); orr.n = n; orr.m = m; orr.fwd = ev.fwd; orr.rev = ev.rev; if (orr.len <= 1000) orr.seq = g.nodes[c.u].seq; D->obs.push_back(orr); }
    }
    double band = 0.1;
    for (double b : {0.02, 0.05}) {
        size_t cnt = 0;
        for (const Obs& o : obs) if (o.ratio <= b) ++cnt;
        if (cnt >= 200) { band = b; break; }
    }
    M.errBand = band;
    {
        std::vector<double> pure;
        for (const Obs& o : obs) {
            if (o.ratio <= band && o.n >= 8 && o.minor <= 0.15) pure.push_back(o.minor);
        }
        // eps: the MEAN minor share of the error-band branches (n >= 8), not a median of a truncated
        // sample (that sits at 0 and pins eps to its floor); a leak is a mixture, and the mean prices it.
        {
            std::vector<double> allShares;
            for (const Obs& o : obs) if (o.ratio <= band && o.n >= 8) allShares.push_back(o.minor);
            if (allShares.size() >= 10) {
                double sum = 0;
                for (double v : allShares) sum += v;
                M.eps = std::min(kEpsCap, std::max(0.01, sum / static_cast<double>(allShares.size())));
            }
        }
        (void)pure;
        size_t cnt = 0, hit = 0;
        double exp = 0;
        for (const Obs& o : obs) {
            if (o.ratio > band) continue;
            ++cnt;
            if (M.logBF(o.n, o.m) <= std::log(M.bfError)) ++hit;
            exp += M.pErrorUnderPrior(o.n);
        }
        M.realFloorShare = std::min(kFloorShareCap, M.shortQ05);
        size_t asReal = 0;
        for (const Obs& o : obs) {
            if (o.ratio > band) continue;
            if (M.logBF(o.n, o.m) >= std::log(M.bfReal) && o.m >= M.realFloorM(o.n)) ++asReal;
        }
        M.errRealFrac = cnt ? static_cast<double>(asReal) / static_cast<double>(cnt) : 0.0;
        M.errCands = cnt;
        M.errHit = cnt ? static_cast<double>(hit) / static_cast<double>(cnt) : 0.0;
        M.errExp = cnt ? exp / static_cast<double>(cnt) : 0.0;
    }

    if (M.shortUnitigs < kShortMin) {
        M.gateWhy = M.depth < 16 ? "low_depth" : "few_short_unitigs";
        return M;
    }
    M.realFloorShare = std::min(kFloorShareCap, M.shortQ05);
    M.protect = true;   // from here the model has data: a REAL call protects whatever the gate says

    // ---- the gate's quantities (R4-1): measured on arm windows of long unitigs, not the model's own alpha ----
    // The classifier's false-error rate is the fraction of the windows it calls ERROR (finalizeGate, because eps may
    // be replaced by the richest round's). Here: the diagnostics, the one-strand load, the arm-scale prior and its check.
    const uint32_t nTest = static_cast<uint32_t>(std::max(8.0, std::floor(0.3 * M.depth + 0.5)));
    {
        double fp = 0;
        size_t one = 0;
        for (double sh : shortMinor) { fp += M.pErrorGivenShare(nTest, sh); if (sh < 0.1) ++one; }
        M.realFpEmp = fp / static_cast<double>(shortMinor.size());
        M.oneStrandLoad = static_cast<double>(one) / static_cast<double>(shortMinor.size());
    }
    // The prior on the ARM scale: short arms are more dispersed than 300-k-mer chunks of long unitigs (locus skew shows at
    // arm size and averages away over a chunk). Moment fit on the sample's BULK (the median squared deviation of the minor
    // share from 1/2 is robust to a few contaminants), with the binomial noise of each unitig's own read count removed:
    //   Var(minor share) = 0.25 (n + kappa) / (n (kappa + 1)),   median(d^2) = 0.4549 Var for a half-normal d.
    {
        std::vector<double> d2;
        for (const ShortObs& so : shortObs) d2.push_back((0.5 - so.minor) * (0.5 - so.minor));
        const double target = quantile(d2, 0.5) / 0.4549;
        auto var = [&](double kap) {
            double v = 0;
            for (const ShortObs& so : shortObs) v += 0.25 * (so.n + kap) / (static_cast<double>(so.n) * (kap + 1.0));
            return v / static_cast<double>(shortObs.size());
        };
        double lo = 2.0, hi = 5000.0;
        if (target >= var(lo)) M.kappaArm = lo;
        else if (target <= var(hi)) M.kappaArm = hi;
        else {
            for (int it = 0; it < 60; ++it) {
                const double mid = std::sqrt(lo * hi);
                if (var(mid) > target) lo = mid; else hi = mid;
            }
            M.kappaArm = std::sqrt(lo * hi);
        }
    }
    // The prior is validated on the bulk of the sample with quantiles a few contaminants cannot move: the share of short
    // unitigs below the arm-scale prior's own 5 and 10 % quantile (probability integral transform at each unitig's own read
    // count). A prior that fits the library puts about 5 and 10 % there; the sample's measured one-strand load and sampling
    // noise are allowed for (finalizeGate).
    {
        Model A = M;
        A.kappa = M.kappaArm;
        size_t b05 = 0, b10 = 0;
        for (const ShortObs& so : shortObs) {
            const uint32_t m = std::min<uint32_t>(static_cast<uint32_t>(std::lround(so.minor * so.n)), so.n / 2);
            const double u = A.pitReal(so.n, m);
            if (u <= 0.05) ++b05;
            if (u <= 0.10) ++b10;
        }
        const double N = static_cast<double>(shortObs.size());
        M.pit05 = static_cast<double>(b05) / N;
        M.pit10 = static_cast<double>(b10) / N;
    }
    M.finalizeGate();
    (void)cfg;
    return M;
}
}  // namespace

Model fitModel(const UnitigGraph& g, const strand::Table& t, const Config& cfg) {
    if (cfg.dumpDir.empty()) return fitModelImpl(g, t, cfg, nullptr);
    DumpData D;
    Model M = fitModelImpl(g, t, cfg, &D);
    writeFitDump(cfg.dumpDir, g.k(), g_dumpRound, M, D, cfg);
    return M;
}

// ---------------------------------------------------------------------------
// Decisions
// ---------------------------------------------------------------------------

Verdict decideArm(const Config& c, const Call& call, double ratio, bool absJustified, bool strictUnd) {
    Verdict v;
    if (ratio <= c.floorRatio) { v.pop = true; v.reason = "strand:floor"; return v; }
    if (absJustified && !(c.absVeto && call.cls == Cls::Real)) {
        v.pop = true;
        v.reason = "strand:abs_cap";
        return v;
    }
    switch (call.cls) {
        case Cls::Error:
            if (ratio <= c.errRatio) { v.pop = true; v.coreBypass = true; v.reason = "strand:error"; }
            else v.reason = "veto:strand_error_above_cap";
            break;
        case Cls::Undecided:
            if (strictUnd && (std::string(call.why) == "n<3" || std::string(call.why) == "leaky")) v.reason = "keep:strand_unmeasured";
            else if (ratio <= c.undRatio) { v.pop = true; v.reason = "strand:undecided"; }
            else v.reason = "veto:strand_undecided_above_cap";
            break;
        case Cls::Real:
            v.reason = "veto:strand_balanced";
            break;
    }
    return v;
}

Verdict decideArmAdditive(const Config& c, const Call& call, double ratio, bool absJustified, bool basePop) {
    Verdict v;
    if (ratio <= c.floorRatio) { v.pop = true; v.reason = "strand:floor"; return v; }
    if (basePop) {
        // the base decision stands; the one thing a REAL call may still do is what ABS_VETO asks for
        if (absJustified && c.absVeto && call.cls == Cls::Real) { v.reason = "veto:strand_balanced"; return v; }
        v.pop = true;
        v.reason = absJustified ? "strand:abs_cap" : "strand:release";
        return v;
    }
    if (call.cls == Cls::Error && ratio <= c.errRatio) { v.pop = true; v.coreBypass = true; v.reason = "strand:error"; return v; }
    v.reason = call.cls == Cls::Error ? "veto:strand_error_above_cap" : "keep:strand_not_error";
    return v;
}

Act decideTip(const Config& c, const Call& call, double ratio, bool relativeClip, const char** why) {
    *why = "";
    if (!c.additive && relativeClip && call.cls == Cls::Real && ratio > c.floorRatio) { *why = "veto:strand_balanced_tip"; return Act::Keep; }
    if (!relativeClip && call.cls == Cls::Error && ratio <= c.tipCap) { *why = "strand:error_tip"; return Act::Clip; }
    return Act::Defer;
}

Act decideConnector(const Config& c, const Call& call, double ratio, bool releaseCut, bool belowAbsoluteBound,
                    const char** why) {
    *why = "";
    // A balanced connector is not cut by the RELATIVE coverage rule above the floor. The absolute (chimera)
    // bound is not the strand rule's to veto: a recurrent chimeric junction is a real molecule, read on
    // both strands. A one-sided connector goes above the release bound, up to the cap.
    if (!c.additive && releaseCut && !belowAbsoluteBound && call.cls == Cls::Real && ratio > c.floorRatio) {
        *why = "veto:strand_balanced_connector";
        return Act::Keep;
    }
    if (!releaseCut && call.cls == Cls::Error && ratio <= c.ecCap) { *why = "strand:error_connector"; return Act::Clip; }
    return Act::Defer;
}

// ---------------------------------------------------------------------------
// Rung
// ---------------------------------------------------------------------------

namespace {
void tallyClass(SiteCounts& c, const Call& call) {
    if (!call.evaluated) return;   // at or under the floor: the reads were not looked at
    ++c.eval;
    if (call.cls == Cls::Error) ++c.error;
    else if (call.cls == Cls::Real) ++c.real;
    else ++c.undecided;
}
}  // namespace

void Rung::dumpDecision(const char* site, const Call& call, double ratio, int base, const char* strand, const char* reason) {
    if (cfg_.dumpDir.empty()) return;
    static const char* const cn[] = {"UND", "REAL", "ERROR"};
    std::ofstream o = openDump(cfg_.dumpDir, k, "decisions",
        "k\tround\tpass\tsite\tratio\tclass\tevaluated\tn\tm\tminor\tlogBF\tkept_n\tkept_minor\tgate\tbase\tstrand\treason\tarm_len\tseq");
    o << k << '\t' << g_dumpRound << '\t' << pass_ << '\t' << site << '\t' << ratio << '\t' << cn[static_cast<int>(call.cls)] << '\t'
      << (call.evaluated ? 1 : 0) << '\t' << call.n << '\t' << call.m << '\t' << call.minor << '\t' << call.logBF << '\t' << call.keptN
      << '\t' << call.keptMinor << '\t' << model_.gateWhy << '\t' << base << '\t' << strand << '\t' << reason << '\t' << dumpArm_.size()
      << '\t' << (dumpArm_.size() <= 1000 ? dumpArm_ : std::string("-")) << "\n";
    dumpArm_.clear();
}

void Rung::dumpRemoval(const char* site, const std::string& seq, double cov, double ratio, const char* reason) const {
    if (cfg_.dumpDir.empty()) return;
    std::ofstream o = openDump(cfg_.dumpDir, k, "removed", "k\tround\tpass\tsite\tcov\tratio\tgate\treason\tlen\tseq");
    o << k << '\t' << g_dumpRound << '\t' << pass_ << '\t' << site << '\t' << cov << '\t' << ratio << '\t' << model_.gateWhy << '\t'
      << reason << '\t' << seq.size() << '\t' << (seq.size() <= 1000 ? seq : std::string("-")) << "\n";
}

Verdict Rung::bubbleVerdict(const Call& call, double ratio, bool absJustified, bool releasePop, bool strandPops, bool fullRule) {
    tallyClass(bubble, call);
    Verdict v;
    if (cfg_.additive && !fullRule) {
        // ADDITIVE (default): the base decision stands, whatever the gate; an open gate lets the strand rule add the
        // removal of ERROR-class arms above it. A REAL call keeps nothing the base removes (ABS_VETO is its own switch).
        Config c = cfg_;
        c.errRatio = errCapNow();
        if (errorsOn() && strandPops) {
            v = decideArmAdditive(c, call, ratio, absJustified, releasePop);
            if (std::string(v.reason) == "strand:error") {
                ++bubble.errPops;
                if (call.haveKept && call.keptMinor < 0.3) ++bubble.errPopsLowKept;
                alarm_ = bubble.errPops >= 100 && bubble.errPopsLowKept * 100 > bubble.errPops;
            }
        } else if (releasePop) {
            if (absJustified && cfg_.absVeto && call.cls == Cls::Real) v.reason = "veto:strand_balanced";
            else { v.pop = true; v.reason = absJustified ? "strand:abs_cap" : "strand:release"; }
        } else {
            v.reason = "veto:strand_gate_off";
        }
    } else if (errorsOn() && strandPops) {
        Config c = cfg_;
        c.errRatio = errCapNow();
        v = decideArm(c, call, ratio, absJustified, fullRule);
        if (fullRule && call.cls == Cls::Undecided && call.evaluated && ratio <= c.undRatio && ratio > c.floorRatio) {
            const std::string w = call.why;
            if (w == "n<3") { if (v.pop) ++undPopNoEvidence; else ++undKeptNoEvidence; }
            else if (w == "leaky") { if (v.pop) ++undPopLeaky; else ++undKeptLeaky; }
            else if (v.pop) ++undPopAmbiguous;
        }
        if (v.pop && std::string(v.reason) == "strand:error") {
            ++bubble.errPops;
            if (call.haveKept && call.keptMinor < 0.3) ++bubble.errPopsLowKept;
            // O.5.5 alarm: more than 1 % of the error-class pops against a kept path that is not clearly balanced
            alarm_ = bubble.errPops >= 100 && bubble.errPopsLowKept * 100 > bubble.errPops;
        }
    } else {
        // Closed gate: the release rule, plus the REAL protection (veto mode; additive mode never gets here except
        // the superbubble pass, whose "release" is its own base ratio).
        if (cfg_.additive) {
            if (releasePop) { v.pop = true; v.reason = absJustified ? "strand:abs_cap" : "strand:release"; }
            else v.reason = "veto:strand_gate_off";
        } else if (absJustified && !(cfg_.absVeto && call.cls == Cls::Real)) { v.pop = true; v.reason = "strand:abs_cap"; }
        else if (call.cls == Cls::Real && ratio > cfg_.floorRatio) v.reason = "veto:strand_balanced";
        else if (releasePop) { v.pop = true; v.reason = "strand:release"; }
        else v.reason = "veto:strand_gate_off";
    }
    dumpDecision("bubble", call, ratio, releasePop ? 1 : 0, v.pop ? "pop" : "keep", v.reason);
    const std::string r = v.reason;
    if (v.pop) {
        if (r == "strand:floor") ++bubble.popFloor;
        else if (r == "strand:abs_cap") { ++bubble.popAbs; if (call.cls == Cls::Real) ++bubble.absPopOfReal; }
        else if (r == "strand:error") ++bubble.popError;
        else if (r == "strand:release") ++bubble.popRelease;
        else ++bubble.popUndecided;
    } else {
        if (r == "veto:strand_balanced") ++bubble.keepReal;
        else if (r == "veto:strand_error_above_cap") ++bubble.keepErrorAbove;
        else ++bubble.keepUndecided;
    }
    return v;
}

Act Rung::tipAct(const Call& call, double ratio, bool relativeClip, const char** why) {
    tallyClass(tip, call);
    Config c = cfg_;
    c.tipCap = tipCapNow();
    const Act a = decideTip(c, call, ratio, relativeClip, why);
    dumpDecision("tip", call, ratio, relativeClip ? 1 : 0, a == Act::Clip ? "clip" : a == Act::Keep ? "keep" : "defer", *why);
    if (a == Act::Clip) ++tip.strandClip;
    if (a == Act::Keep) ++tip.strandKeep;
    return a;
}

Act Rung::connectorAct(const Call& call, double ratio, bool releaseCut, bool belowAbsoluteBound, const char** why) {
    tallyClass(ec_, call);
    Config c = cfg_;
    c.ecCap = ecCapNow();
    const Act a = decideConnector(c, call, ratio, releaseCut, belowAbsoluteBound, why);
    dumpDecision("connector", call, ratio, releaseCut ? 1 : 0, a == Act::Clip ? "clip" : a == Act::Keep ? "keep" : "defer", *why);
    if (releaseCut && belowAbsoluteBound && call.cls == Cls::Real && ratio > c.floorRatio) ++ec_.absCutOfReal;
    if (a == Act::Clip) ++ec_.strandClip;
    if (a == Act::Keep) ++ec_.strandKeep;
    return a;
}

bool Rung::build(const UnitigGraph& g, const SequenceStore& reads, int threads, bool verbose) {
    util::Timer tm;
    const int k = g.k();
    this->k = k;
    uint64_t total = 0;
    for (const Unitig& u : g.nodes) {
        if (!u.deleted && u.seq.size() >= static_cast<size_t>(k)) total += u.seq.size() - static_cast<size_t>(k) + 1;
    }
    const int shift = strand::Table::chooseShift(total, static_cast<uint64_t>(std::max<long long>(1000, cfg_.cap)));
    table_->init(k, shift, total >> shift);
    table_->addGraph(g);
    if (reads.pairedReads() == 0) {
        // merged or single-end library only: the strand verdict is off (LADDER O.5.1)
        if (verbose) std::fprintf(stderr, "  k=%-3d [selfcal] no paired reads: strand verdict off\n", k);
        buildSeconds = tm.elapsed();
        return built_ = false;
    }
    table_->countStore(reads, threads, reads.pairedReads());
    readLen_ = static_cast<size_t>(std::max<size_t>(50, reads.maxReadLength()));
    built_ = table_->entries() > 0;
    buildSeconds = tm.elapsed();
    if (verbose) {
        std::fprintf(stderr, "  k=%-3d [selfcal] evidence table: %llu k-mers (1/%llu of %llu), %.0f MB, %llu reads, %.1fs\n", k,
                     static_cast<unsigned long long>(table_->entries()), static_cast<unsigned long long>(1ULL << shift),
                     static_cast<unsigned long long>(total), static_cast<double>(table_->bytes()) / 1048576.0,
                     static_cast<unsigned long long>(table_->readsScanned()), buildSeconds);
    }
    return built_;
}

void Rung::refit(const UnitigGraph& g, int round, bool verbose) {
    if (!built_) return;
    // The fit is cheap but not free: it runs on the early rounds, where the graph changes the most,
    // then on a sparse schedule.
    static const int kRounds[] = {1, 2, 3, 5, 8, 12, 16, 20};
    bool run = false;
    for (int r : kRounds) run = run || r == round;
    if (!run && model_.fitted) return;
    g_dumpRound = round;
    Model m = fitModel(g, *table_, cfg_);
    const bool noData = m.gateWhy == "few_long_unitigs" || m.gateWhy == "few_chunks" || m.gateWhy == "few_short_unitigs" || m.gateWhy == "few_arm_windows";
    const Model& seed = seedModel();
    if (noData && lastGood_.fitted && lastGood_.realChunks >= 30) {
        // This graph has fewer clear cases than an earlier round of the same rung had (a resolved
        // genome is a handful of unitigs): the earlier round's model stands.
        m = lastGood_;
    } else if (noData && seed.fitted && seed.realChunks >= 30) {
        // Not enough clear cases on this graph yet (a raw graph has no long unitigs): the library's
        // own model from the previous rung stands in until this rung has its own.
        m = seed;
        m.gateWhy = seed.gate ? "on(seed)" : seed.gateWhy + "(seed)";
    } else if (!noData) {
        // The error-band statistics come from the round that saw the most branches (the raw graph).
        if (m.errCands < richest_.errCands) {
            m.errBand = richest_.errBand;
            m.errCands = richest_.errCands;
            m.errHit = richest_.errHit;
            m.errExp = richest_.errExp;
            m.eps = richest_.eps;
            m.errRealFrac = richest_.errRealFrac;
            m.finalizeGate();   // the false-error rate is priced with the eps the decisions will use
        } else {
            richest_ = m;
        }
        // A raw graph (round 1) is not the library's clear cases: where the previous rung's model had the gate open,
        // a statistical closing on this graph (prior misfit, false-error rate) does not close it; a structural one
        // (depth, strand skew) does, and so does an error leak at its cap: on a raw graph the eps of round 1 is the
        // richest round's, the one the later rounds of the rung reuse, so a gate opened on it here would close again at
        // round 2 and the raw graph would be the one round decided with the least separable error model.
        if (round == 1 && seed.fitted && seed.gate && !m.gate && (m.gateWhy == "prior_misfit" || m.gateWhy == "false_error_rate")) {
            m.gate = true;
            m.borderline = seed.borderline;
            m.gateWhy = "on(seed)";
        }
        lastGood_ = m;
    }
    model_ = m;
    ++roundsFitted;
    history_.push_back(std::to_string(round) + ":" + model_.gateWhy);
    if (!cfg_.dumpDir.empty()) {   // the model the decisions of this round use (the fit dump above is pre-substitution)
        std::ofstream o = openDump(cfg_.dumpDir, k, "fit_used", "round\tgate\teps\tkappa\tkappa_arm\tfalse_err\tfalse_err_ub\tmodel_alpha\tshort_unitigs\tpartner_excluded\tpit05\tpit10\tone_strand_load");
        o << round << '\t' << model_.gateWhy << '\t' << model_.eps << '\t' << model_.kappa << '\t' << model_.kappaArm << '\t' << model_.falseErr << '\t'
          << model_.falseErrUb << '\t' << model_.modelAlpha << '\t' << model_.shortUnitigs << '\t' << model_.partnerExcluded << '\t' << model_.pit05
          << '\t' << model_.pit10 << '\t' << model_.oneStrandLoad << "\n";
    }
    if (verbose && round <= 3) {
        std::fprintf(stderr, "  k=%-3d [selfcal] round %d fit: gate=%s long=%zu chunks=%zu depth=%.0f kappa=%.0f eps=%.3f q05=%.3f short=%zu shortQ05=%.3f fpUb=%.4f\n", k, round,
                     model_.gateWhy.c_str(), model_.longUnitigs, model_.realChunks, model_.depth, model_.kappa, model_.eps,
                     model_.realQ05, model_.shortUnitigs, model_.shortQ05, model_.falseErrUb);
    }
}

strand::ArmEvidence Rung::evidenceOf(const UnitigGraph& g, const std::vector<std::pair<uint32_t, int>>& steps) const {
    strand::ArmEvidence ev;
    for (const auto& s : steps) {
        const Unitig& U = g.nodes[s.first];
        if (s.second == 0) table_->evidence(U.seq, ev);
        else table_->evidence(reverseComplement(U.seq), ev);
    }
    return ev;
}

Call Rung::call(const UnitigGraph& g, const std::vector<std::pair<uint32_t, int>>& arm,
                const std::vector<std::pair<uint32_t, int>>* kept, size_t keptWindowBp) const {
    if (!cfg_.dumpDir.empty()) {   // debug dump: the arm as the rule spells it (k-1 overlaps joined)
        dumpArm_.clear();
        for (size_t i = 0; i < arm.size(); ++i) {
            const Unitig& U = g.nodes[arm[i].first];
            const std::string sp = arm[i].second == 0 ? U.seq : reverseComplement(U.seq);
            if (i == 0) dumpArm_ = sp;
            else if (sp.size() >= static_cast<size_t>(g.k() - 1)) dumpArm_ += sp.substr(static_cast<size_t>(g.k() - 1));
        }
    }
    const strand::ArmEvidence a = evidenceOf(g, arm);
    if (kept) {
        strand::ArmEvidence kv;
        if (keptWindowBp > 0 && !kept->empty()) {
            // the kept sibling's bases next to the junction: from the end it is entered through
            const auto& first = kept->front();
            const Unitig& U = g.nodes[first.first];
            const std::string spelled = first.second == 0 ? U.seq : reverseComplement(U.seq);
            table_->evidence(spelled.size() > keptWindowBp ? spelled.substr(0, keptWindowBp) : spelled, kv);
            for (size_t i = 1; i < kept->size(); ++i) {
                const Unitig& V = g.nodes[(*kept)[i].first];
                table_->evidence((*kept)[i].second == 0 ? V.seq : reverseComplement(V.seq), kv);
            }
        } else {
            kv = evidenceOf(g, *kept);
        }
        return model_.classify(a, &kv);
    }
    return model_.classify(a, nullptr);
}

void Rung::finish(const UnitigGraph& g, bool verbose) {
    (void)g;
    RungSummary s;
    s.k = k;
    s.built = built_;
    s.tableEntries = table_->entries();
    s.shift = table_->shift();
    s.tableBytes = table_->bytes();
    s.readsScanned = table_->readsScanned();
    s.seconds = buildSeconds;
    s.model = model_;
    s.bubble = bubble;
    s.tip = tip;
    s.ec = ec_;
    s.alarm = alarm_;
    s.gateHistory = history_;
    s.undPopNoEvidence = undPopNoEvidence; s.undPopLeaky = undPopLeaky; s.undPopAmbiguous = undPopAmbiguous;
    s.undKeptNoEvidence = undKeptNoEvidence; s.undKeptLeaky = undKeptLeaky;
    report().rungs.push_back(s);
    if (lastGood_.fitted) seedModel() = lastGood_;
    char b[1400];
    std::snprintf(b, sizeof(b),
                  "gate=%s depth=%.0f kappa=%.0f eps=%.3f chunks=%zu q05=%.3f fpUb=%.4f errBand=%.2f errCands=%zu errHit=%.3f errExp=%.3f "
                  "bubble[eval=%llu error=%llu real=%llu und=%llu popFloor=%llu popErr=%llu popUnd=%llu popAbs=%llu keepReal=%llu "
                  "keepUnd=%llu absOfReal=%llu coreBypass=%llu coreVeto=%llu errPops=%llu lowKept=%llu] tip[eval=%llu clip=%llu keep=%llu] ec[eval=%llu cut=%llu keep=%llu absCutOfReal=%llu] "
                  "shortUnitigs=%zu shortQ05=%.3f errRealFrac=%.3f protect=%d flat=%d rounds=%d",
                  model_.gateWhy.c_str(), model_.depth, model_.kappa, model_.eps, model_.realChunks, model_.realQ05, model_.falseErrUb,
                  model_.errBand, model_.errCands, model_.errHit, model_.errExp,
                  (unsigned long long)bubble.eval, (unsigned long long)bubble.error, (unsigned long long)bubble.real,
                  (unsigned long long)bubble.undecided, (unsigned long long)bubble.popFloor, (unsigned long long)bubble.popError,
                  (unsigned long long)bubble.popUndecided, (unsigned long long)bubble.popAbs, (unsigned long long)bubble.keepReal,
                  (unsigned long long)bubble.keepUndecided, (unsigned long long)bubble.absPopOfReal,
                  (unsigned long long)bubble.coreBypass, (unsigned long long)bubble.coreVeto,
                  (unsigned long long)bubble.errPops, (unsigned long long)bubble.errPopsLowKept,
                  (unsigned long long)tip.eval, (unsigned long long)tip.strandClip, (unsigned long long)tip.strandKeep,
                  (unsigned long long)ec_.eval, (unsigned long long)ec_.strandClip, (unsigned long long)ec_.strandKeep,
                  (unsigned long long)ec_.absCutOfReal, model_.shortUnitigs, model_.shortQ05, model_.errRealFrac,
                  model_.protect ? 1 : 0, flat() ? 1 : 0, roundsFitted);
    if (verbose) std::fprintf(stderr, "  k=%-3d [selfcal] %s\n", k, b);
    ledger::note("selfcal_k" + std::to_string(k), b);
}

// ---------------------------------------------------------------------------
// Report
// ---------------------------------------------------------------------------

Report& report() {
    static Report r;
    return r;
}

void resetReport() {
    report() = Report();
    seedModel() = Model();
}

namespace {

std::string num(double v) {
    char b[48];
    if (!std::isfinite(v)) return "null";
    std::snprintf(b, sizeof(b), "%.6g", v);
    return b;
}
std::string u64(uint64_t v) { return std::to_string(v); }

std::string countsJson(const SiteCounts& c) {
    std::string s = "{";
    s += "\"evaluations\":" + u64(c.eval) + ",\"error\":" + u64(c.error) + ",\"real\":" + u64(c.real) +
         ",\"undecided\":" + u64(c.undecided) + ",\"pop_floor\":" + u64(c.popFloor) + ",\"pop_error\":" + u64(c.popError) +
         ",\"pop_undecided\":" + u64(c.popUndecided) + ",\"pop_abs_cap\":" + u64(c.popAbs) + ",\"keep_real\":" + u64(c.keepReal) +
         ",\"keep_undecided\":" + u64(c.keepUndecided) + ",\"keep_error_above_cap\":" + u64(c.keepErrorAbove) +
         ",\"abs_pop_of_real\":" + u64(c.absPopOfReal) + ",\"abs_cut_of_real\":" + u64(c.absCutOfReal) +
         ",\"pop_release_gate_off\":" + u64(c.popRelease) + ",\"error_pops\":" + u64(c.errPops) + ",\"error_pops_low_kept\":" + u64(c.errPopsLowKept) + ",\"core_bypass\":" + u64(c.coreBypass) + ",\"core_veto\":" + u64(c.coreVeto) +
         ",\"strand_clip\":" + u64(c.strandClip) + ",\"strand_keep\":" + u64(c.strandKeep) + "}";
    return s;
}

std::string modelJson(const Model& m) {
    std::string s = "{";
    s += std::string("\"gate\":") + (m.gate ? "true" : "false") + ",\"gate_state\":\"" + m.gateWhy + "\"";
    s += ",\"depth_reads\":" + num(m.depth) + ",\"strand_prior_kappa\":" + num(m.kappa) + ",\"error_leak_eps\":" + num(m.eps);
    s += ",\"class_boundary\":{\"real_bf_at_least\":" + num(m.bfReal) + ",\"error_bf_at_most\":" + num(m.bfError) + "}";
    s += ",\"long_unitigs\":" + u64(m.longUnitigs) + ",\"real_chunks\":" + u64(m.realChunks) + ",\"real_minor_q05\":" + num(m.realQ05) +
         ",\"false_error_rate\":" + num(m.falseErr) + ",\"false_error_rate_upper_bound\":" + num(m.falseErrUb) + ",\"false_error_hits\":" + u64(m.falseErrHits) +
         ",\"model_alpha\":" + num(m.modelAlpha) + ",\"strand_prior_kappa_arm\":" + num(m.kappaArm) + ",\"partner_excluded\":" + u64(m.partnerExcluded) +
         ",\"false_error_rate_sample_mean\":" + num(m.realFpEmp) +
         ",\"one_strand_load\":" + num(m.oneStrandLoad) + ",\"prior_check_q05\":" + num(m.pit05) + ",\"prior_check_q10\":" + num(m.pit10) +
         ",\"sample_eligible\":" + u64(m.sampleEligible) + ",\"error_band\":" + num(m.errBand) + ",\"error_candidates\":" + u64(m.errCands) +
         ",\"error_one_strand_fraction\":" + num(m.errHit) + ",\"error_one_strand_expected_if_real\":" + num(m.errExp) +
         ",\"short_unitigs\":" + u64(m.shortUnitigs) + ",\"short_minor_q05\":" + num(m.shortQ05) + ",\"real_floor_share\":" + num(m.realFloorShare) +
         ",\"error_band_called_real\":" + num(m.errRealFrac) + ",\"protect_only\":" + (m.protect && !m.gate ? "true" : "false") +
         ",\"borderline\":" + (m.borderline ? "true" : "false") + "}";
    return s;
}

}  // namespace

std::string reportJson() {
    const Report& r = report();
    if (!r.enabled) return "";
    std::string s = "{";
    s += "\"enabled\":true,\"bases\":\"" + r.bases + "\"";
    s += std::string(",\"switches\":{\"bubbles\":") + (r.cfg.bubbles ? "true" : "false") + ",\"tips\":" + (r.cfg.tips ? "true" : "false") +
         ",\"ec\":" + (r.cfg.ec ? "true" : "false") + ",\"abs_veto\":" + (r.cfg.absVeto ? "true" : "false") + "}";
    s += std::string(",\"mode\":\"") + (r.cfg.additive ? "additive" : "veto") + "\"";
    s += ",\"parameters\":{\"floor\":" + num(r.cfg.floorRatio) + ",\"error_ratio\":" + num(r.cfg.errRatio) + ",\"undecided_ratio\":" +
         num(r.cfg.undRatio) + ",\"tip_cap\":" + num(r.cfg.tipCap) + ",\"ec_cap\":" + num(r.cfg.ecCap) + ",\"query_cap\":" +
         std::to_string(r.cfg.cap) + "}";
    if (!r.rungs.empty()) s += ",\"formula\":" + modelJson(r.rungs.back().model);
    s += ",\"rungs\":[";
    for (size_t i = 0; i < r.rungs.size(); ++i) {
        const RungSummary& g = r.rungs[i];
        if (i) s += ",";
        s += "{\"k\":" + std::to_string(g.k) + ",\"table\":{\"built\":" + (g.built ? "true" : "false") + ",\"entries\":" + u64(g.tableEntries) +
             ",\"sample_shift\":" + std::to_string(g.shift) + ",\"bytes\":" + u64(g.tableBytes) + ",\"reads_scanned\":" + u64(g.readsScanned) +
             ",\"seconds\":" + num(g.seconds) + "},\"model\":" + modelJson(g.model) + ",\"bubble\":" + countsJson(g.bubble) +
             ",\"tip\":" + countsJson(g.tip) + ",\"connector\":" + countsJson(g.ec) + ",\"flat_alarm\":" + (g.alarm ? "true" : "false") +
             ",\"flat_alarm_rung_final_low_kept_fraction\":" + num(g.bubble.errPops ? static_cast<double>(g.bubble.errPopsLowKept) / static_cast<double>(g.bubble.errPops) : 0.0) +
             ",\"superbubble_undecided\":{\"pop_ambiguous\":" + u64(g.undPopAmbiguous) + ",\"pop_no_evidence\":" + u64(g.undPopNoEvidence) +
             ",\"pop_leaky\":" + u64(g.undPopLeaky) + ",\"kept_no_evidence\":" + u64(g.undKeptNoEvidence) + ",\"kept_leaky\":" + u64(g.undKeptLeaky) + "},\"gate_history\":[";
        for (size_t h = 0; h < g.gateHistory.size(); ++h) s += std::string(h ? "," : "") + "\"" + g.gateHistory[h] + "\"";
        s += "]}";
    }
    s += "]";
    s += ",\"ladder\":{\"ran\":";
    s += r.ladder.ran ? "true" : "false";
    if (r.ladder.ran) {
        s += ",\"k\":" + std::to_string(r.ladder.k) + ",\"n50_start\":" + u64(r.ladder.n50Start) + ",\"ratios\":[";
        for (size_t i = 0; i < r.ladder.ratios.size(); ++i) s += (i ? "," : "") + num(r.ladder.ratios[i]);
        auto arr = [&](const char* key, const std::vector<size_t>& v) {
            s += std::string("],\"") + key + "\":[";
            for (size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + u64(v[i]);
        };
        arr("n50_strand_rule", r.ladder.n50Strand);
        arr("n50_fixed_ratio", r.ladder.n50Blind);
        arr("removed_strand_rule", r.ladder.removedStrand);
        arr("removed_fixed_ratio", r.ladder.removedBlind);
        s += "]";
    }
    s += "}}";
    return s;
}

std::string reportHtml() {
    const Report& r = report();
    if (!r.enabled || r.rungs.empty()) return "";
    const RungSummary& last = r.rungs.back();
    const Model& m = last.model;
    auto f = [](double v, int d) { char b[40]; std::snprintf(b, sizeof(b), "%.*f", d, v); return std::string(b); };
    std::string s;
    s += "<p>The strand formula this library gave the assembler (last rung, k=" + std::to_string(last.k) + "). Gate: <b>" + m.gateWhy +
         "</b>. Real sequence is read from both strands; a systematic error from one.</p>";
    s += "<table class=\"kv\"><tbody>";
    auto row = [&](const std::string& a, const std::string& b) { s += "<tr><th>" + a + "</th><td>" + b + "</td></tr>"; };
    row("Single-copy depth (reads per k-mer)", f(m.depth, 0));
    row("Strand-skew prior (kappa; large = clean)", f(m.kappa, 0));
    row("Error leak to the minor strand (eps)", f(m.eps, 3));
    row("Real chunks / minor-share q05 (long chunks)", std::to_string(m.realChunks) + " / " + f(m.realQ05, 3));
    row("Gate statistic: short unitigs / minor-share q05", std::to_string(m.shortUnitigs) + " / " + f(m.shortQ05, 3));
    row("Error-band branches the classifier calls REAL (model check)", f(m.errRealFrac, 3));
    row("False-error rate measured on arm windows of long single-copy unitigs / its upper bound (the gate's bar: 0.01 on the bound)", f(m.falseErr, 4) + " / " + f(m.falseErrUb, 4));
    row("Model's own alpha at arm size (diagnostic; it cannot exceed the error bound)", f(m.modelAlpha, 4));
    row("Same, as the sample mean (diagnostic) / one-strand load of the sample", f(m.realFpEmp, 4) + " / " + f(m.oneStrandLoad, 3));
    row("Prior check: share of short unitigs below the prior's 5 / 10 % quantile", f(m.pit05, 3) + " / " + f(m.pit10, 3));
    row("Class boundary (Bayes factor real:error)", "real at least " + f(m.bfReal, 0) + ", error at most " + f(m.bfError, 2));
    row("Branches far below a sibling that are one-strand (observed / expected if real)",
        f(m.errHit, 3) + " / " + f(m.errExp, 3) + " of " + std::to_string(m.errCands));
    row("Bubble-arm decisions (last rung)", "error " + u64(last.bubble.error) + ", real " + u64(last.bubble.real) + ", undecided " +
                                                u64(last.bubble.undecided) + "; popped " + u64(last.bubble.popFloor + last.bubble.popError + last.bubble.popUndecided) +
                                                ", kept as balanced " + u64(last.bubble.keepReal));
    s += "</tbody></table>";
    if (r.ladder.ran) {
        s += "<p>Graph N50 after cumulative ratio steps on a copy of the final rung (k=" + std::to_string(r.ladder.k) + ", start " +
             u64(r.ladder.n50Start) + " bp):</p><table><thead><tr><th>ratio</th>";
        for (double x : r.ladder.ratios) s += "<th>" + f(x, 2) + "</th>";
        s += "</tr></thead><tbody><tr><th>strand rule</th>";
        for (size_t v : r.ladder.n50Strand) s += "<td>" + u64(v) + "</td>";
        s += "</tr><tr><th>fixed ratio</th>";
        for (size_t v : r.ladder.n50Blind) s += "<td>" + u64(v) + "</td>";
        s += "</tr></tbody></table>";
    }
    return s;
}

// ---------------------------------------------------------------------------
// Ladder
// ---------------------------------------------------------------------------

void runLadder(const UnitigGraph& finalGraph, Rung& rung, int readLength, double meanCoverage) {
    Ladder& L = report().ladder;
    L = Ladder();
    L.ran = true;
    L.k = finalGraph.k();
    L.n50Start = finalGraph.n50();
    const int k = finalGraph.k();
    const size_t bubbleLen = static_cast<size_t>(std::max(3 * k, 2 * readLength));
    const Config saved = rung.cfg();
    UnitigGraph A = finalGraph, B = finalGraph;
    A.setSelfcal(nullptr);
    B.setSelfcal(nullptr);
    // The ladder is a what-if on copies: it writes no ledger or audit row and leaves the rung's counters and
    // alarm as the real rounds made them.
    ledger::Suspend noLedger;
    const SiteCounts keepBubble = rung.bubble, keepTip = rung.tip, keepEc = rung.ec_;
    struct Restore {
        Rung& r; const SiteCounts b, t, e; const bool alarm; const uint64_t u[5];
        ~Restore() {
            r.bubble = b; r.tip = t; r.ec_ = e; r.setAlarm(alarm);
            r.undPopNoEvidence = u[0]; r.undPopLeaky = u[1]; r.undPopAmbiguous = u[2]; r.undKeptNoEvidence = u[3]; r.undKeptLeaky = u[4];
        }
    } restore{rung, keepBubble, keepTip, keepEc, rung.alarm(),
              {rung.undPopNoEvidence, rung.undPopLeaky, rung.undPopAmbiguous, rung.undKeptNoEvidence, rung.undKeptLeaky}};
    // R4-7: the what-if passes write no decision rows into the debug dump (they would read as real decisions), and in additive
    // mode the strand column is the ADDITIVE rule: the run's own base rule stands, the strand rule adds ERROR removals up to r
    // (popBubbles) and the full rule in the superbubble pass.
    const bool add = saved.additive;
    const double baseBulge = v18::graphRules().pathBulge;
    const bool strandOn = rung.errorsOn();
    for (int i = 1; i <= 10; ++i) {
        const double r = 0.05 * i;
        L.ratios.push_back(r);
        // fixed ratio: every bubble at or under r x its winner goes, whatever the reads say
        B.setBubbleRelativeOverride(r);
        size_t rb = B.popBubbles(bubbleLen, 0.95, 1e-9, false);
        B.compact();
        rb += B.removePathBulges(r, bubbleLen, 0.95, meanCoverage, false, nullptr);
        B.compact();
        L.n50Blind.push_back(B.n50());
        L.removedBlind.push_back(rb);
        // strand rule: the same candidates, the verdict decides
        size_t ra = 0;
        if (strandOn) {
            Config c = saved;
            c.bubbles = true;
            c.errRatio = r;
            c.undRatio = std::min(saved.undRatio, r);
            c.floorRatio = std::min(saved.floorRatio, r);
            c.absVeto = false;
            c.dumpDir.clear();
            rung.cfg() = c;
            A.setSelfcal(&rung);
            A.setBubbleRelativeOverride(add ? -1.0 : r);   // veto: the release's own relative rule at r; additive: the run's own base rule
            ra = A.popBubbles(bubbleLen, 0.95, 1e-9, false);
            A.compact();
            ra += A.removePathBulges(std::max(r, 1e-6), bubbleLen, 0.95, meanCoverage, false, nullptr, add ? baseBulge : -1.0);
            A.compact();
            A.setSelfcal(nullptr);
            rung.cfg() = saved;
        }
        L.n50Strand.push_back(A.n50());
        L.removedStrand.push_back(ra);
    }
    rung.cfg() = saved;
}

}  // namespace selfcal
}  // namespace ts
