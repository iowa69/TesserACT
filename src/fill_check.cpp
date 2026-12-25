#include "fill_check.h"

#include <algorithm>
#include <cmath>
#include <unordered_map>

#include "kmer.h"

namespace ts {
namespace fillcheck {

namespace {
std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) { const int b = baseCode(c); c = b < 0 ? 'N' : codeBase(3 - b); }
    return r;
}
}  // namespace

std::vector<Known> locate(const std::vector<std::string>& seqs, const std::vector<GapFlankRecord>& records) {
    // The same key as restoreGapFlanks(): both flanks and the number of Ns, either orientation;
    // a key two records share says nothing.
    struct Hit { size_t rec; bool reverse, ambiguous; };
    std::unordered_map<std::string, Hit> index;
    size_t ctx = 0;
    for (const GapFlankRecord& g : records) ctx = std::max(ctx, g.left.size());
    for (size_t r = 0; r < records.size(); ++r) {
        const GapFlankRecord& g = records[r];
        if (ctx == 0 || g.left.size() != ctx || g.right.size() != ctx) continue;
        const std::string n = "|" + std::to_string(g.nWritten);
        for (bool rev : {false, true}) {
            const std::string key = rev ? revcomp(g.right) + "|" + revcomp(g.left) + n : g.left + "|" + g.right + n;
            auto it = index.emplace(key, Hit{r, rev, false});
            if (!it.second && (it.first->second.rec != r || it.first->second.reverse != rev)) it.first->second.ambiguous = true;
        }
    }
    std::vector<Known> out;
    for (const std::string& s : seqs) {
        for (size_t p = s.find('N'); p != std::string::npos;) {
            size_t e = p;
            while (e < s.size() && s[e] == 'N') ++e;
            Known k;
            if (ctx > 0 && p >= ctx && e + ctx <= s.size()) {
                auto it = index.find(s.substr(p - ctx, ctx) + "|" + s.substr(e, ctx) + "|" + std::to_string(e - p));
                if (it != index.end() && !it->second.ambiguous) {
                    const std::string& have = records[it->second.rec].restore;
                    if (it->second.reverse) k.left = revcomp(have); else k.right = have;
                }
            }
            out.push_back(std::move(k));
            p = s.find('N', e);
        }
    }
    return out;
}

std::vector<Word> changedWords(const std::string& contig, size_t gapStart, size_t gapLen, size_t repStart,
                               size_t repLen, const std::string& fill, const Known& known, int k) {
    std::vector<Word> out;
    const size_t K = static_cast<size_t>(k), gapEnd = gapStart + gapLen, repEnd = repStart + repLen;
    if (k < 1 || repStart > gapStart || gapEnd > repEnd || repEnd > contig.size()) return out;
    // Both strings of a side share the unchanged bases outside the closure (at least one word), and
    // are laid against each other from there inwards.
    auto side = [&](const std::string& was, const std::string& now) {
        const size_t n = std::min(was.size(), now.size());
        for (size_t p = 0; p + K <= n; ++p) {
            Word w{was.substr(p, K), now.substr(p, K), 0};
            if (w.was == w.now || w.was.find('N') != std::string::npos || w.now.find('N') != std::string::npos) continue;
            for (size_t i = 0; i < K; ++i) w.differ += w.was[i] != w.now[i];
            out.push_back(std::move(w));
        }
    };
    const size_t lc = std::min(K - 1, repStart), rc = std::min(K - 1, contig.size() - repEnd);
    // Left: outer flank, stepped-over tip, known bases | outer flank, fill, what follows the closure.
    const std::string tipL = contig.substr(repStart, gapStart - repStart) + known.left;
    if (!tipL.empty())
        side(contig.substr(repStart - lc, lc) + tipL,
             contig.substr(repStart - lc, lc) + fill + contig.substr(repEnd, tipL.size()));
    const std::string tipR = known.right + contig.substr(gapEnd, repEnd - gapEnd);
    if (!tipR.empty()) {
        const size_t before = std::min(repStart, tipR.size());
        std::string was = tipR + contig.substr(repEnd, rc);
        std::string now = contig.substr(repStart - before, before) + fill + contig.substr(repEnd, rc);
        std::reverse(was.begin(), was.end());
        std::reverse(now.begin(), now.end());
        const size_t from = out.size();
        side(was, now);
        for (size_t i = from; i < out.size(); ++i) {
            std::reverse(out[i].was.begin(), out[i].was.end());
            std::reverse(out[i].now.begin(), out[i].now.end());
        }
    }
    return out;
}

namespace { constexpr size_t kTipContext = 64; }   // unchanged bases kept to find a tip again

std::vector<Tip> disputedTips(const std::string& contig, size_t contigIndex, size_t gapStart, size_t gapLen, size_t repStart,
                              size_t repLen, const std::string& fill, const Known& known) {
    std::vector<Tip> out;
    const size_t gapEnd = gapStart + gapLen, repEnd = repStart + repLen;
    if (known.left.empty() && repStart < gapStart) {
        const size_t n = gapStart - repStart;
        size_t same = 0;
        while (same < n && same < fill.size() && contig[repStart + same] == fill[same]) ++same;
        const size_t from = repStart > kTipContext ? repStart - kTipContext : 0;
        if (same < n) out.push_back({contigIndex, true, contig.substr(from, gapStart - from), n - same});
    }
    if (known.right.empty() && repEnd > gapEnd) {
        const size_t n = repEnd - gapEnd;
        size_t same = 0;
        while (same < n && same < fill.size() && contig[repEnd - 1 - same] == fill[fill.size() - 1 - same]) ++same;
        if (same < n) out.push_back({contigIndex, false, contig.substr(gapEnd, n + kTipContext), n - same});
    }
    return out;
}

size_t maskTips(std::vector<std::string>& seqs, const std::vector<Tip>& tips) {
    size_t written = 0;
    for (const Tip& t : tips) {
        if (t.contig >= seqs.size() || t.flank.empty() || t.bases > t.flank.size()) continue;
        std::string& s = seqs[t.contig];
        size_t hits = 0, at = 0;
        for (size_t p = s.find(t.flank); p != std::string::npos; p = s.find(t.flank, p + 1)) {
            const size_t e = p + t.flank.size();
            if (t.left ? (e < s.size() && s[e] == 'N') : (p > 0 && s[p - 1] == 'N')) { ++hits; at = p; }
        }
        if (hits != 1) continue;
        s.replace(t.left ? at + t.flank.size() - t.bases : at, t.bases, t.bases, 'N');
        written += t.bases;
    }
    return written;
}

namespace {
// Exact upper tail P(X >= x0), X ~ Binomial(n, p), 0 < p < 1, 1 <= x0 <= n. Past the mean the terms fall.
double upperTail(int n, int x0, double p) {
    double term = std::exp(std::lgamma(n + 1.0) - std::lgamma(x0 + 1.0) - std::lgamma(n - x0 + 1.0) +
                           x0 * std::log(p) + (n - x0) * std::log1p(-p));
    double sum = 0;
    for (int x = x0; x <= n; ++x) {
        sum += term;
        if (x > n * p && term < sum * 1e-16) break;
        term *= static_cast<double>(n - x) / (x + 1.0) * p / (1.0 - p);
    }
    return std::min(1.0, sum);
}
}  // namespace

double deeperTail(int was, int now) {
    return now <= 0 ? 1.0 : upperTail(std::max(0, was) + now, now, kOneRepliconRatio / (1.0 + kOneRepliconRatio));
}

double damageTail(int was, int now, int differ, double errorRate) {
    if (was <= 0) return 1.0;
    if (!(errorRate > 0)) return 0.0;
    const double p = std::pow(std::min(1.0, errorRate), std::max(1, differ));
    if (p >= 1) return 1.0;
    return upperTail(was + std::max(0, now), was, p);
}

}  // namespace fillcheck
}  // namespace ts
