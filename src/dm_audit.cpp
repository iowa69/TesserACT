#include "dm_audit.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <unordered_set>

#include "envflags.h"
#include "ledger.h"
#include "v18_flags.h"

namespace ts {
namespace dmaudit {

namespace detail {
std::atomic<bool> gOn{false};
}  // namespace detail

namespace {

std::mutex gMu;                    // guards the objects file and its key set
dm::Engine gEngine;
std::string gOutDir;
bool gObjects = false;
std::FILE* gObjFile = nullptr;
std::unordered_set<std::uint64_t> gObjSeen;
std::size_t gObjWritten = 0;
bool gObjCapped = false;
constexpr std::size_t kMaxObjects = 4000000;
constexpr std::size_t kMaxObjectBp = 2000;   // a graph object longer than this is stored by its middle

const char* modeWord(const std::string& s) { return s.empty() ? "0" : s.c_str(); }

void clean(std::string& s) {
    for (char& c : s) if (c == '\t' || c == '\n' || c == '\r') c = ' ';
}

}  // namespace

const dm::Engine& engine() { return gEngine; }

dm::Bounds boundsFor(int readLength, int k) {
    // a run uses a handful of (read length, k) pairs, one per rung: keep the last one per thread
    thread_local int rl = -1, kk = -1;
    thread_local dm::Bounds b;
    if (rl != readLength || kk != k) {
        b = dm::Bounds::tesseract(readLength > 0 ? readLength : 150, k);
        rl = readLength;
        kk = k;
    }
    return b;
}

bool open(const std::string& outDir, std::string* notice) {
    close();
    if (notice) notice->clear();
    const v18::DmFlags fl = v18::dmFlags();
    if (!fl.any()) return false;   // I1: mode 0 reads nothing else
    auto say = [&](const std::string& m) { if (notice) *notice = m; };
    if (!ledger::enabled()) {
        say("[dm] TESSERACT_DM=" + std::string(modeWord(fl.mode)) + " needs TESSERACT_LEDGER=1 (the audit writes through the ledger): off");
        return false;
    }
    dm::Config cfg = dm::Config::fromEnv();   // validates TESSERACT_DM_CLASSES (exit 2 on a bad word)
    std::string extra;
    if (cfg.mode == dm::Mode::Act) {
        extra = "; act mode is not wired to any decision in this build: running as audit";
        cfg.mode = dm::Mode::Audit;
    }
    std::string err;
    if (!gEngine.init(cfg, err)) {
        say("[dm] " + err + ": the decision-matrix audit is off");
        { std::string e2; gEngine.init(dm::Config(), e2); }
        return false;
    }
    gOutDir = outDir;
    gObjects = v18::ledgerFlags().dmObjects && cfg.ledger != dm::LedgerMode::Off;
    gObjSeen.clear();
    gObjWritten = 0;
    gObjCapped = false;
    if (gObjects) {
        const std::string p = outDir + "/dm_objects.tsv";
        std::remove((p + ".gz").c_str());
        gObjFile = std::fopen(p.c_str(), "wb");
        if (!gObjFile) {
            gObjects = false;
            extra += "; cannot write " + p + ": no object sequences";
        } else {
            std::setvbuf(gObjFile, nullptr, _IOFBF, 1 << 20);
            std::fprintf(gObjFile, "obj_key\tclass\tk\tlen_bp\tseq_a\tseq_b\n");
        }
    }
    detail::gOn.store(true, std::memory_order_relaxed);
    say(std::string("[dm] audit on: ledger rows ") + (cfg.ledger == dm::LedgerMode::Off ? "off (cells counted only)"
        : cfg.ledger == dm::LedgerMode::Full ? "full" : "sample") + (gObjects ? ", object sequences on" : "") + extra);
    return true;
}

std::string close() {
    if (!detail::gOn.exchange(false)) return "";
    std::string line = "[dm] audit cells=";
    const auto counts = gEngine.counts();
    long long fired = 0;
    for (const auto& kv : counts) fired += kv.second.fired;
    line += std::to_string(counts.size()) + " decisions=" + std::to_string(fired);
    if (std::FILE* f = std::fopen((gOutDir + "/decisions.dm_cells.tsv").c_str(), "wb")) {
        const std::string t = gEngine.summaryTsv();
        std::fwrite(t.data(), 1, t.size(), f);
        std::fclose(f);
    }
    {
        std::lock_guard<std::mutex> lk(gMu);
        if (gObjFile) {
            std::fclose(gObjFile);
            gObjFile = nullptr;
            const std::string p = gOutDir + "/dm_objects.tsv";
            line += " objects=" + std::to_string(gObjWritten) + (gObjCapped ? "(capped)" : "");
            const long long cap = v18::ledgerFlags().gzipBytes;
            if (cap > 0) {
                std::FILE* f = std::fopen(p.c_str(), "rb");
                long long sz = 0;
                if (f) { std::fseek(f, 0, SEEK_END); sz = std::ftell(f); std::fclose(f); }
                if (sz > cap && ledger::compress(p)) line += " (gzip)";
            }
        }
        gObjSeen.clear();
    }
    { std::string e2; gEngine.init(dm::Config(), e2); }
    return line;
}

std::size_t objectsWritten() {
    std::lock_guard<std::mutex> lk(gMu);
    return gObjWritten;
}

dm::Decision decide(dm::Class c, const dm::Features& f, int readLength, const dm::Context& ctx,
                    const std::function<ObjectSeq()>& seqs, const dm::Bounds* bounds) {
    if (!on()) return dm::Decision();
    const dm::Bounds b = bounds ? *bounds : boundsFor(readLength, ctx.k);
    dm::Decision d = gEngine.decide(c, f, b, ctx);
    if (gObjects && seqs && ctx.objKey != 0 && gEngine.wantRow(c, d, f, ctx)) {
        {
            std::lock_guard<std::mutex> lk(gMu);
            if (!gObjFile) return d;
            if (gObjSeen.count(ctx.objKey)) return d;
            if (gObjWritten >= kMaxObjects) { gObjCapped = true; return d; }
            gObjSeen.insert(ctx.objKey);
        }
        ObjectSeq o = seqs();
        clean(o.a);
        clean(o.b);
        const long long fullLen = ctx.lenBp >= 0 ? ctx.lenBp : static_cast<long long>(o.a.size());
        if (o.b.empty() && o.a.size() > kMaxObjectBp) o.a = o.a.substr((o.a.size() - kMaxObjectBp) / 2, kMaxObjectBp);
        std::lock_guard<std::mutex> lk(gMu);
        if (!gObjFile) return d;
        ++gObjWritten;
        std::fprintf(gObjFile, "%llu\t%s\t%d\t%lld\t%s\t%s\n", static_cast<unsigned long long>(ctx.objKey),
                     dm::className(c), ctx.k, fullLen,
                     o.a.empty() ? "." : o.a.c_str(), o.b.empty() ? "." : o.b.c_str());
    }
    return d;
}

dm::Decision gap(const char* what, int k, int readLength, long long a, int ea, long long b, int eb,
                 std::uint64_t key, const char* decision, const dm::Features& f,
                 const std::function<ObjectSeq()>& seqs) {
    if (!on()) return dm::Decision();
    dm::Context ctx;
    ctx.k = k;
    ctx.obj = a;
    ctx.other = b;
    ctx.fromEnd = ea;
    ctx.toEnd = eb;
    ctx.objKey = key;
    ctx.actual = std::string(what) + ":" + decision;
    return decide(dm::Class::GAP, f, readLength, ctx, seqs);
}

bool classOfRule(std::string_view rule, dm::Class& out) {
    auto starts = [&](const char* p) { return rule.compare(0, std::strlen(p), p) == 0; };
    if (starts("tip")) { out = dm::Class::TIP; return true; }
    if (starts("bubble") || rule == "spades_bulge" || rule == "path_bulge") { out = dm::Class::BULGE; return true; }
    if (starts("ec")) { out = dm::Class::CON; return true; }
    if (rule == "local_weak" || starts("isolated") || rule == "dropout_local_weak") { out = dm::Class::ISO; return true; }
    return false;
}

bool strandFromReason(std::string_view reason, dm::Features& f) {
    const std::size_t at = reason.find("strand n=");
    if (at == std::string_view::npos) return false;
    const std::string tail(reason.substr(at, 120));
    unsigned n = 0;
    double minor = 0, kept = 0, bf = 0;
    if (std::sscanf(tail.c_str(), "strand n=%u;minor=%lf;kept_minor=%lf;bf=%lf", &n, &minor, &kept, &bf) != 4) return false;
    f.strand_n = n;
    f.strand_bal = minor;
    f.strand_bf = bf;
    f.strand_kept = kept >= 0 ? kept : dm::kNA;
    return true;
}

}  // namespace dmaudit
}  // namespace ts
