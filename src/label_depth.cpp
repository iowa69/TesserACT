#include "label_depth.h"
#include "worker_pool.h"

#include <algorithm>
#include <thread>

#include "kmer.h"
#include "seqio.h"
#include "steady_sort.h"

namespace ts {

namespace {

// fn(canonical word) for every word of `seq` free of N.
template <typename Fn>
void eachWord(const std::string& seq, int k, Fn&& fn) {
    Kmer f = 0, r = 0;
    int run = 0;
    for (const char x : seq) {
        const int c = baseCode(x);
        if (c < 0) { run = 0; continue; }
        f = pushBack(f, c, k);
        r = pushFrontRc(r, c, k);
        if (++run >= k) fn(f < r ? f : r);
    }
}

}  // namespace

void LabelDepth::addLeftOut(const SequenceStore& reads, const std::vector<uint32_t>& ids, const KmerTable& all,
                            int k, double floor, int threads) {
    if (ids.empty() || k <= 0) return;
    k_ = std::max(k, std::min(kLongWord, static_cast<int>(reads.maxReadLength() * 2 / 3)));
    const size_t T = static_cast<size_t>(std::max(1, threads));
    std::vector<KmerTable> part(T);
    auto parallel = [&](auto&& work) {
        WorkerPool pool;
        for (size_t t = 0; t < T; ++t) pool.emplace_back([&, t] { work(t); });
        for (auto& th : pool) th.join();
    };
    auto add = [](KmerTable& to, const Kmer& w, uint32_t c) { to.put(w, to.get(w) + c); };
    parallel([&](size_t t) {
        std::vector<uint32_t> weak;      // weak words of length k that start before a position
        for (size_t i = t; i < ids.size(); i += T) {
            const uint32_t length = reads.length(ids[i]);
            weak.assign(length + 1, 0);
            forEachKmer(reads, ids[i], k, [&](const Kmer& w, uint32_t at) { weak[at + 1] = static_cast<double>(all.get(w)) < floor / 4; });
            for (uint32_t p = 0; p < length; ++p) weak[p + 1] += weak[p];
            forEachKmer(reads, ids[i], k_, [&](const Kmer& w, uint32_t at) {
                if (weak[at + static_cast<uint32_t>(k_ - k) + 1] == weak[at]) add(part[t], w, 1);
            });
        }
    });
    for (KmerTable& p : part) {
        p.forEach([&](const Kmer& w, uint32_t c) { add(left_, w, c); });
        p = KmerTable();
    }
    // The same words in the reads that stay.
    parallel([&](size_t t) {
        for (size_t r = t; r < reads.size(); r += T) {
            if (std::binary_search(ids.begin(), ids.end(), static_cast<uint32_t>(r))) continue;
            forEachKmer(reads, r, k_, [&](const Kmer& w, uint32_t) { if (left_.contains(w)) add(part[t], w, 1); });
        }
    });
    left_.forEach([&](const Kmer& w, uint32_t c) {
        for (const KmerTable& p : part) c += p.get(w);
        all_.put(w, c);
    });
}

void LabelDepth::setCarried(const std::vector<std::string>& contigs, int k, uint32_t weight) {
    carried_.clear();
    graphK_ = k;
    weight_ = weight;
    if (weight == 0 || k <= 0) return;
    for (const std::string& c : contigs) eachWord(c, k, [&](const Kmer& w) { carried_.push_back(kmerHash(w)); });
    ::steady::sort(carried_.begin(), carried_.end());
}

double LabelDepth::factor(const std::string& seq) const {
    if (left_.size() == 0) return 1.0;
    size_t words = 0, thinned = 0;
    double all = 0, left = 0;
    eachWord(seq, k_, [&](const Kmer& w) {
        ++words;
        const uint32_t l = left_.get(w);
        if (l == 0) return;
        ++thinned;
        all += all_.get(w);
        left += l;
    });
    // A contig that only holds a repeat of a deep plasmid, or resembles one, keeps its own depth.
    if (thinned == 0 || 4 * thinned < 3 * words || !(all > left)) return 1.0;
    return all / (all - left);
}

double LabelDepth::carried(const std::string& seq) const {
    if (carried_.empty()) return 0.0;
    size_t words = 0, hits = 0;
    eachWord(seq, graphK_, [&](const Kmer& w) {
        ++words;
        const auto at = std::equal_range(carried_.begin(), carried_.end(), kmerHash(w));
        hits += static_cast<size_t>(at.second - at.first);
    });
    return words ? static_cast<double>(weight_) * static_cast<double>(hits) / static_cast<double>(words) : 0.0;
}

double LabelDepth::operator()(const std::string& seq, double depth) const {
    if (!any()) return depth;
    return std::max(0.0, depth - carried(seq)) * factor(seq);
}

}  // namespace ts
