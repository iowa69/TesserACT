// See strand_evidence.h.
#include "strand_evidence.h"

#include <algorithm>
#include <thread>

#include "graph.h"
#include "seqio.h"

namespace ts {
namespace strand {

double ArmEvidence::medianCount() const {
    if (totals.empty()) return 0.0;
    std::vector<uint32_t> t = totals;
    const size_t mid = t.size() / 2;
    std::nth_element(t.begin(), t.begin() + static_cast<std::ptrdiff_t>(mid), t.end());
    return static_cast<double>(t[mid]);
}

double ArmEvidence::minorShare() const {
    const uint64_t n = fwd + rev;
    if (n == 0) return 0.5;
    return static_cast<double>(blockMinor) / static_cast<double>(n);
}

void ArmEvidence::merge(const ArmEvidence& o) {
    fwd += o.fwd;
    rev += o.rev;
    blockMinor += o.blockMinor;
    unseen += o.unseen;
    totals.insert(totals.end(), o.totals.begin(), o.totals.end());
}

int Table::chooseShift(uint64_t totalKmers, uint64_t cap) {
    int s = 0;
    while (s < 40 && (totalKmers >> s) > cap) ++s;
    return s;
}

void Table::init(int k, int shift, uint64_t expectedEntries) {
    k_ = k;
    shift_ = shift;
    mask_ = shift <= 0 ? 0 : ((uint64_t{1} << shift) - 1);
    uint64_t slots = 16;
    while (slots < expectedEntries * 2 + 16) slots <<= 1;
    slotMask_ = slots - 1;
    entries_ = 0;
    keys_.assign(slots, Kmer());
    used_.assign(slots, 0);
    same_.reset(new std::atomic<uint32_t>[slots]());
    opp_.reset(new std::atomic<uint32_t>[slots]());
    reads_ = 0;
    hits_ = 0;
}

size_t Table::bytes() const {
    const size_t slots = keys_.size();
    return slots * (sizeof(Kmer) + 1 + 2 * sizeof(uint32_t));
}

int64_t Table::find(const Kmer& canon, uint64_t h) const {
    if (keys_.empty()) return -1;
    uint64_t i = h & slotMask_;
    while (used_[i]) {
        if (keys_[i] == canon) return static_cast<int64_t>(i);
        i = (i + 1) & slotMask_;
    }
    return -1;
}

void Table::insert(const Kmer& canon, uint64_t h) {
    uint64_t i = h & slotMask_;
    while (used_[i]) {
        if (keys_[i] == canon) return;
        i = (i + 1) & slotMask_;
    }
    used_[i] = 1;
    keys_[i] = canon;
    ++entries_;
}

namespace {
// The hash used for sampling and for the slot. Its low bits pick the sample, so the slot index
// uses the high half to stay independent of the sampling bits.
inline uint64_t slotHash(uint64_t h) { return (h >> 20) ^ (h << 11); }
}  // namespace

void Table::addSequence(const std::string& seq) {
    if (k_ <= 0 || seq.size() < static_cast<size_t>(k_)) return;
    Kmer fwd, rc;
    int valid = 0;
    for (size_t p = 0; p < seq.size(); ++p) {
        const int c = baseCode(seq[p]);
        if (c < 0) { valid = 0; fwd = Kmer(); rc = Kmer(); continue; }
        fwd = pushBack(fwd, c, k_);
        rc = pushFrontRc(rc, c, k_);
        if (++valid < k_) continue;
        if (fwd == rc) continue;
        const Kmer& canon = fwd < rc ? fwd : rc;
        const uint64_t h = kmerHash(canon);
        if (!sampled(h)) continue;
        insert(canon, slotHash(h));
    }
}

void Table::addGraph(const UnitigGraph& g) {
    for (const Unitig& u : g.nodes) {
        if (!u.deleted) addSequence(u.seq);
    }
}

void Table::countRead(const char* s, size_t n) {
    if (k_ <= 0 || n < static_cast<size_t>(k_) || keys_.empty()) return;
    Kmer fwd, rc;
    int valid = 0;
    uint64_t local = 0;
    for (size_t p = 0; p < n; ++p) {
        const int c = baseCode(s[p]);
        if (c < 0) { valid = 0; fwd = Kmer(); rc = Kmer(); continue; }
        fwd = pushBack(fwd, c, k_);
        rc = pushFrontRc(rc, c, k_);
        if (++valid < k_) continue;
        if (fwd == rc) continue;
        const bool same = fwd < rc;
        const Kmer& canon = same ? fwd : rc;
        const uint64_t h = kmerHash(canon);
        if (!sampled(h)) continue;
        const int64_t slot = find(canon, slotHash(h));
        if (slot < 0) continue;
        (same ? same_ : opp_)[static_cast<size_t>(slot)].fetch_add(1, std::memory_order_relaxed);
        ++local;
    }
    reads_.fetch_add(1, std::memory_order_relaxed);
    hits_.fetch_add(local, std::memory_order_relaxed);
}

void Table::countStore(const SequenceStore& store, int threads, size_t limit) {
    const size_t n = std::min(store.size(), limit);
    if (n == 0 || keys_.empty()) return;
    const int T = std::max(1, threads);
    const int k = k_;
    auto work = [&](size_t lo, size_t hi) {
        uint64_t local = 0;
        for (size_t r = lo; r < hi; ++r) {
            const uint32_t len = store.length(r);
            if (len < static_cast<uint32_t>(k)) continue;
            Kmer fwd, rc;
            int valid = 0;
            for (uint32_t p = 0; p < len; ++p) {
                const int c = store.baseAt(r, p);
                if (c < 0) { valid = 0; fwd = Kmer(); rc = Kmer(); continue; }
                fwd = pushBack(fwd, c, k);
                rc = pushFrontRc(rc, c, k);
                if (++valid < k) continue;
                if (fwd == rc) continue;
                const bool same = fwd < rc;
                const Kmer& canon = same ? fwd : rc;
                const uint64_t h = kmerHash(canon);
                if (!sampled(h)) continue;
                const int64_t slot = find(canon, slotHash(h));
                if (slot < 0) continue;
                (same ? same_ : opp_)[static_cast<size_t>(slot)].fetch_add(1, std::memory_order_relaxed);
                ++local;
            }
        }
        hits_.fetch_add(local, std::memory_order_relaxed);
    };
    std::vector<std::thread> pool;
    const size_t chunk = (n + static_cast<size_t>(T) - 1) / static_cast<size_t>(T);
    for (int t = 0; t < T; ++t) {
        const size_t lo = static_cast<size_t>(t) * chunk;
        const size_t hi = std::min(n, lo + chunk);
        if (lo >= hi) break;
        pool.emplace_back(work, lo, hi);
    }
    for (std::thread& th : pool) th.join();
    reads_.fetch_add(n, std::memory_order_relaxed);
}

void Table::evidence(const std::string& seq, ArmEvidence& out) const {
    if (k_ <= 0 || seq.size() < static_cast<size_t>(k_) || keys_.empty()) return;
    Kmer fwd, rc;
    int valid = 0;
    uint64_t bF = 0, bR = 0;
    size_t inBlock = 0;
    auto flush = [&]() {
        out.blockMinor += std::min(bF, bR);
        if (out.blocks && (bF + bR) > 0) out.blocks->emplace_back(bF, bR);
        bF = bR = 0;
        inBlock = 0;
    };
    for (size_t p = 0; p < seq.size(); ++p) {
        const int c = baseCode(seq[p]);
        if (c < 0) { valid = 0; fwd = Kmer(); rc = Kmer(); continue; }
        fwd = pushBack(fwd, c, k_);
        rc = pushFrontRc(rc, c, k_);
        if (++valid < k_) continue;
        if (++inBlock > 32) flush(), inBlock = 1;
        if (fwd == rc) continue;
        // The k-mer as THIS sequence spells it is canonical when fwd < rc; then the reads that
        // carry the canonical spelling ("same") read it forwards in this sequence's orientation.
        const bool spelledCanonical = fwd < rc;
        const Kmer& canon = spelledCanonical ? fwd : rc;
        const uint64_t h = kmerHash(canon);
        if (!sampled(h)) continue;
        const int64_t slot = find(canon, slotHash(h));
        if (slot < 0) continue;
        const uint32_t a = same_[static_cast<size_t>(slot)].load(std::memory_order_relaxed);
        const uint32_t b = opp_[static_cast<size_t>(slot)].load(std::memory_order_relaxed);
        if (a + b == 0) { ++out.unseen; continue; }
        const uint64_t f = spelledCanonical ? a : b, r = spelledCanonical ? b : a;
        out.fwd += f;
        out.rev += r;
        bF += f;
        bR += r;
        out.totals.push_back(a + b);
    }
    flush();
}

}  // namespace strand
}  // namespace ts
