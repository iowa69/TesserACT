#include "linkage.h"
#include "worker_pool.h"
#include "steady_sort.h"

#include <algorithm>
#include <cmath>
#include <thread>

namespace ts {

namespace {

constexpr uint32_t kAmbiguousLabel = UINT32_MAX;
constexpr uint64_t kWordMask = (uint64_t{1} << (2 * LinkageCounter::kWord)) - 1;

inline int code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

// Rolls canonical 31-mers over a base source; `next` returns the base code or -1.
struct Roller {
    uint64_t fwd = 0, rev = 0;
    int have = 0;
    void reset() { fwd = rev = 0; have = 0; }
    // Pushes a base; returns true when a full word is held.
    bool push(int c) {
        if (c < 0) { reset(); return false; }
        fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & kWordMask;
        rev = (rev >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (LinkageCounter::kWord - 1)));
        if (have < LinkageCounter::kWord) ++have;
        return have == LinkageCounter::kWord;
    }
    uint64_t canonical() const { return fwd < rev ? fwd : rev; }
};

}  // namespace

size_t LinkageCounter::addWindow(const std::string& seq, uint32_t label) {
    size_t taken = 0;
    labelKmersValid_ = false;
    Roller r;
    for (const char ch : seq) {
        if (!r.push(code(ch))) continue;
        const uint64_t key = r.canonical();
        auto it = table_.find(key);
        if (it != table_.end()) {
            if (it->second != label) it->second = kAmbiguousLabel;
            continue;
        }
        if (table_.size() >= maxKmers_) { truncated_ = true; break; }
        table_.emplace(key, label);
        ++taken;
    }
    return taken;
}

size_t LinkageCounter::labelKmers(uint32_t label) const {
    if (!labelKmersValid_) {
        labelKmers_.clear();
        for (const auto& kv : table_)
            if (kv.second != kAmbiguousLabel) ++labelKmers_[kv.second];
        labelKmersValid_ = true;
    }
    const auto it = labelKmers_.find(label);
    return it == labelKmers_.end() ? 0 : it->second;
}

void LinkageCounter::count(const SequenceStore& reads, int threads, int minHits) {
    counted_ = true;
    if (table_.empty() || reads.size() == 0) return;
    const size_t pairedReads = reads.paired() ? reads.pairedReads() : 0;
    const size_t pairs = pairedReads / 2;
    const size_t singles = reads.size() - pairedReads;
    const size_t total = pairs + singles;
    const int nt = std::max(1, threads);
    struct Local {
        std::unordered_map<uint32_t, uint32_t> single;
        std::unordered_map<uint64_t, uint32_t> pair;
        size_t seen = 0;
    };
    std::vector<Local> locals(static_cast<size_t>(nt));

    auto worker = [&](int tid) {
        Local& L = locals[static_cast<size_t>(tid)];
        std::vector<std::pair<uint32_t, uint32_t>> hits;   // (label, k-mer hits) of one template
        std::vector<uint32_t> present;
        auto scanRead = [&](size_t read) {
            Roller r;
            const uint32_t len = reads.length(read);
            for (uint32_t p = 0; p < len; ++p) {
                if (!r.push(reads.baseAt(read, p))) continue;
                const auto it = table_.find(r.canonical());
                if (it == table_.end() || it->second == kAmbiguousLabel) continue;
                bool found = false;
                for (auto& h : hits) if (h.first == it->second) { ++h.second; found = true; break; }
                if (!found) hits.emplace_back(it->second, 1u);
            }
        };
        const size_t lo = total * static_cast<size_t>(tid) / static_cast<size_t>(nt);
        const size_t hi = total * static_cast<size_t>(tid + 1) / static_cast<size_t>(nt);
        for (size_t t = lo; t < hi; ++t) {
            hits.clear();
            if (t < pairs) { scanRead(2 * t); scanRead(2 * t + 1); }
            else scanRead(pairedReads + (t - pairs));
            ++L.seen;
            if (hits.empty()) continue;
            present.clear();
            for (const auto& h : hits) if (h.second >= static_cast<uint32_t>(minHits)) present.push_back(h.first);
            ::steady::sort(present.begin(), present.end());
            for (size_t a = 0; a < present.size(); ++a) {
                ++L.single[present[a]];
                for (size_t b = a + 1; b < present.size(); ++b) ++L.pair[pairKey(present[a], present[b])];
            }
        }
    };
    if (nt == 1) worker(0);
    else {
        WorkerPool pool;
        for (int t = 0; t < nt; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
    }
    for (const Local& L : locals) {
        templatesSeen_ += L.seen;
        for (const auto& s : L.single) single_[s.first] += s.second;
        for (const auto& p : L.pair) pair_[p.first] += p.second;
    }
}

uint32_t LinkageCounter::templates(uint32_t label) const {
    const auto it = single_.find(label);
    return it == single_.end() ? 0u : it->second;
}

uint32_t LinkageCounter::together(uint32_t a, uint32_t b) const {
    if (a == b) return templates(a);
    const auto it = pair_.find(pairKey(a, b));
    return it == pair_.end() ? 0u : it->second;
}

namespace linkage {

Verdict verdict(double L, uint32_t PP, uint32_t PA, uint32_t AP, const Library& lib) {
    const double rivals = static_cast<double>(PA) + static_cast<double>(AP);
    const double mx = static_cast<double>(std::max(PA, AP));
    const double mn = static_cast<double>(std::min(PA, AP));
    if (L > lib.i95 - 62.0) return Verdict::TooLong;
    if (L <= lib.i50) {
        if (mn >= 3.0 && PP <= std::max(1.0, 0.12 * rivals)) return Verdict::Veto;
        if (PP >= 3 && PP >= 3.0 * mx) return Verdict::Join;
        return Verdict::Unconfirmed;
    }
    if (rivals >= 3.0 && PP <= 1) return Verdict::Veto;
    if (PP >= 2 && PA == 0 && AP == 0) return Verdict::Join;
    return Verdict::Unconfirmed;
}

const char* verdictName(Verdict v) {
    switch (v) {
        case Verdict::Join: return "linked";
        case Verdict::Veto: return "contradicted";
        case Verdict::Unconfirmed: return "unconfirmed";
        case Verdict::TooLong: return "too_long";
    }
    return "?";
}

bool armSideIsCore(const std::vector<double>& armDepths, double coreDepth) {
    if (!(coreDepth > 0) || armDepths.size() < 2) return false;
    size_t strong = 0;
    double sum = 0;
    for (const double d : armDepths) {
        sum += d;
        if (d >= 0.25 * coreDepth) ++strong;
    }
    return strong >= 2 && sum >= 0.6 * coreDepth && sum <= 1.4 * coreDepth;
}

size_t readsReaching(const std::vector<uint32_t>& sorted, double distance, int k) {
    const double need = distance + static_cast<double>(k);
    const auto it = std::lower_bound(sorted.begin(), sorted.end(), need,
                                     [](uint32_t len, double v) { return static_cast<double>(len) < v; });
    return static_cast<size_t>(sorted.end() - it);
}

bool equallyReachable(const std::vector<uint32_t>& sorted, double distA, double distB, int k, double factor) {
    const double a = static_cast<double>(readsReaching(sorted, distA, k));
    const double b = static_cast<double>(readsReaching(sorted, distB, k));
    if (a == 0 && b == 0) return true;
    return a <= factor * b && b <= factor * a;
}

bool dominates(const std::vector<double>& counts, size_t best, double ratio) {
    if (best >= counts.size() || !(counts[best] > 0)) return false;
    for (size_t i = 0; i < counts.size(); ++i)
        if (i != best && counts[best] < ratio * counts[i]) return false;
    return true;
}

int chooseLinkedRoute(const std::vector<uint32_t>& linked, const std::vector<double>& armDepth,
                      double entryDepth, bool* byLinkage) {
    if (byLinkage) *byLinkage = false;
    const size_t n = linked.size();
    if (n < 2 || armDepth.size() != n) return -1;
    size_t best = 0;
    for (size_t i = 1; i < n; ++i) if (linked[i] > linked[best]) best = i;
    bool ok = linked[best] >= 3;
    for (size_t i = 0; ok && i < n; ++i)
        if (i != best && static_cast<double>(linked[best]) < 3.0 * static_cast<double>(linked[i])) ok = false;
    if (ok) { if (byLinkage) *byLinkage = true; return static_cast<int>(best); }
    if (!(entryDepth > 0)) return -1;
    std::vector<double> cost(n);
    for (size_t i = 0; i < n; ++i) {
        if (!(armDepth[i] > 0)) return -1;
        cost[i] = std::max(0.05, std::fabs(std::log(armDepth[i] / entryDepth)));
    }
    size_t lo = 0;
    for (size_t i = 1; i < n; ++i) if (cost[i] < cost[lo]) lo = i;
    for (size_t i = 0; i < n; ++i)
        if (i != lo && cost[i] < 3.0 * cost[lo]) return -1;
    return static_cast<int>(lo);
}

}  // namespace linkage
}  // namespace ts
