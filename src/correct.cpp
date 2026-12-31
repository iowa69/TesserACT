#include "correct.h"
#include "worker_pool.h"
#include "last_witness.h"
#include "envflags.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <thread>
#include <vector>

#include "graph_fix_flags.h"
#include "letter_rates.h"

namespace ts {

namespace {

// How far past a candidate substitution the k-mers must stay trusted before the
// fix is believed. A real correction restores a long run; a coincidental one
// usually restores only the single k-mer it was chosen to fix.
constexpr int kLookahead = 8;
constexpr int kMinAnchorRun = 2;

// A substitution is only believed when the k-mers that follow it stay trusted
// for this many further steps. Restoring a real base re-opens a long solid run;
// picking a base merely because it happens to spell some solid k-mer almost
// never survives four more. Without this, a degraded 3' tail -- where every
// base is noise -- is silently rewritten into plausible but fictional genomic
// sequence, and those fabrications enter the graph as trusted evidence.
constexpr int kMinCorroboration = 4;

// Once correction stalls, the rest of the read is sequence we cannot vouch for.
// Masking it keeps its k-mers out of the graph instead of relying on the
// abundance cutoff to catch them one by one.
constexpr uint32_t kMinMaskRun = 8;   // the default for the parameter of the same name

struct Fix {
    uint32_t read;
    uint32_t pos;
    uint8_t code;
};

struct Mask {
    uint32_t read;
    uint32_t from;
    uint32_t to;
};

}  // namespace

double coverageFalls(uint32_t n, uint32_t floor, double reach, double wordsPerRead) {
    if (n < floor || floor < 2) return 1;
    const int others = static_cast<int>(n) - 1;
    const int need = static_cast<int>(n - floor) + 1;          // so many of them must end here
    const double p = std::min(1.0, reach / std::max(1.0, wordsPerRead));
    if (p >= 1) return 1;
    // Binomial tail, summed from its largest term down: need is near `others`, a few terms.
    double term = std::exp(std::lgamma(others + 1.0) - std::lgamma(need + 1.0) - std::lgamma(others - need + 1.0) + need * std::log(p) + (others - need) * std::log1p(-p));
    double sum = 0;
    for (int e = need; e <= others; ++e) {
        sum += term;
        term *= static_cast<double>(others - e) / (e + 1.0) * p / (1 - p);
    }
    return std::min(1.0, sum);
}

CorrectionStats correctReads(SequenceStore& reads, const KmerTable& solid, int k, int threads,
                             uint32_t minMaskRun, std::vector<uint32_t>* maskedReadIds, const JudgedMask& judged) {
    if (maskedReadIds) maskedReadIds->clear();
    // Fix and Mask hold the read index in 32 bits. Past 2^32 reads it would
    // wrap and rewrite a different, valid read -- in bounds, so silent. That
    // needs about 645 Gbp, far beyond the isolates this targets, but the
    // failure mode is corruption rather than a crash, so it is checked.
    if (reads.size() > static_cast<size_t>(UINT32_MAX)) return CorrectionStats();
    CorrectionStats stats;
    if (threads <= 0) threads = 1;
    if (solid.size() == 0) return stats;
    const bool requireUniqueBest = env::on("TESSERACT_EC_REQUIRE_UNIQUE_BEST", false);
    // fix 30 (1.4-dev, TESSERACT_FIX_EC_CAP_MASK=1, default off). The substitution budget
    // maxFixes is shared by both walks, and both loop guards test it, so once it was spent
    // the right walk simply ended with stopRight = len and the left walk never started:
    // the unvouched remainder on either side was neither corrected nor masked, contrary to
    // the masking policy below. With the fix, a walk whose budget is spent keeps checking
    // observed k-mers without substituting, and the first unsupported one is a stall.
    const bool capMask = fixflags::fixLevel("TESSERACT_FIX_EC_CAP_MASK") > 0;

    double wordsPerRead = 1;
    if (judged.on) {
        double words = 0;
        size_t asked = 0;
        for (size_t r = 0; r < reads.size(); ++r)
            if (const int len = static_cast<int>(reads.length(r)); len > k) { words += len - k + 1; ++asked; }
        if (asked) wordsPerRead = words / static_cast<double>(asked);
    }
    LetterRates letters;
    if (judged.on) letters = judged.letters ? *judged.letters : learnLetters(reads, solid, k, threads, judged.wrongBase);
    std::atomic<size_t> judgedWrong{0}, judgedThin{0};
    std::vector<std::vector<Fix>> perThread(static_cast<size_t>(threads));
    std::vector<std::vector<Mask>> perThreadMask(static_cast<size_t>(threads));
    std::atomic<size_t> examined{0}, corrected{0}, uncorrectable{0}, maskedBases{0};
    std::atomic<size_t> ambiguousExtensions{0}, ambiguityMaskedBases{0};
    std::atomic<size_t> capTruncated{0}, capStops{0}, capMaskedBases{0};

    auto worker = [&](int tid) {
        std::vector<Fix>& fixes = perThread[static_cast<size_t>(tid)];
        std::vector<Mask>& masks = perThreadMask[static_cast<size_t>(tid)];
        std::vector<int> codes;
        std::vector<Kmer> fwd;
        std::vector<char> ok;
        size_t localExamined = 0, localCorrected = 0, localUncorrectable = 0, localMasked = 0;
        size_t localAmbiguous = 0, localAmbiguityMasked = 0;
        size_t localCapTruncated = 0, localCapStops = 0, localCapMasked = 0;

        size_t localWrong = 0, localThin = 0;
        std::vector<uint32_t> depth;
        std::vector<Kmer> key;                        // the table is larger than any cache: the words of a read are fetched together
        std::vector<double> wrongAt;
        // The stretches of read r (codes, corrections written in) that hold no trusted word, each judged at both of its ends.
        auto judge = [&](size_t r, int len, int m) {
            depth.assign(static_cast<size_t>(m), 0);
            Kmer f = 0;
            key.resize(static_cast<size_t>(m));
            for (int i = 0; i < len; ++i) {
                f = pushBack(f, codes[static_cast<size_t>(i)], k);
                if (i >= k - 1) solid.prefetch(key[static_cast<size_t>(i - k + 1)] = canonical(f, k));
            }
            for (const Kmer& x : key) solid.prefetchWord(x);
            for (size_t p = 0; p < key.size(); ++p) depth[p] = solid.get(key[p]);
            auto mask = [&](int from, int to) {
                if (from >= to) return;
                masks.push_back({static_cast<uint32_t>(r), static_cast<uint32_t>(from), static_cast<uint32_t>(to)});
                localMasked += static_cast<size_t>(to - from);
            };
            // What says that the base ending the trusted words is wrong. Reads end one by one, so a true thin end is reached in small
            // steps; a wrong base takes all reads away in one. Two steps can give it away: the last one, from the trusted word next
            // door to the stretch, or one further back between trusted words, where a few reads that share a wrong base left the
            // others: its words run up to k further and may hold this stretch. `n` is the depth before the step, `far` its distance.
            struct Step { bool wrong = false; uint32_t n = 0; int far = 0; };
            letters.of(reads, r, wrongAt);
            double price = judged.lossRatio;
            auto stepBefore = [&](int from, int step) {
                Step s;
                uint32_t here = depth[static_cast<size_t>(from)];
                // The letter that the words from j on, outwards, do not hold and those before it do.
                auto wrongBase = [&](int j) { return wrongAt[static_cast<size_t>(step < 0 ? j + k : j - 1)]; };
                if (wrongBase(from) > price * coverageFalls(here, judged.floor, 1, wordsPerRead)) return Step{true, here, 0};
                for (int j = from + step, d = 1; j >= 0 && j < m && d < k; j += step, ++d) {
                    const uint32_t n = depth[static_cast<size_t>(j)];
                    if (!n) break;                                     // another stretch: judged for itself
                    const double e = wrongBase(j), shared = e * (1 - std::pow(1 - e / 3, n - 1.0));
                    if (n > here && shared > price * coverageFalls(n, here + 1, 1, wordsPerRead)) return Step{true, n, d};
                    here = n;
                }
                return s;
            };
            // And does what lies beyond it hold more wrong bases, or did the reads end there?
            auto wrongBeyond = [&](const Step& s, int base, int step, int bases) {
                bases = std::min(bases, k);
                double right = 1;
                for (int i = 1; i <= bases; ++i) right *= 1 - wrongAt[static_cast<size_t>(base + step * i)];
                return 1 - right > price * coverageFalls(s.n, judged.floor, s.far + bases, wordsPerRead);
            };
            for (int a = 0; a < m; ++a) {
                if (depth[static_cast<size_t>(a)]) continue;
                int b = a;
                while (b + 1 < m && !depth[static_cast<size_t>(b + 1)]) ++b;
                const uint32_t left = a > 0 ? depth[static_cast<size_t>(a - 1)] : 0, right = b + 1 < m ? depth[static_cast<size_t>(b + 1)] : 0;
                if (!left && !right) break;                    // the whole read: nothing beside it to judge by
                const int first = a + k - 1, last = b;         // the bases that end the trusted words on the left and on the right
                price = left && right ? judged.lossRatio : judged.tailRatio;
                const Step sl = left ? stepBefore(a - 1, -1) : Step{}, sr = right ? stepBefore(b + 1, 1) : Step{};
                const bool wl = sl.wrong, wr = sr.wrong;
                if (wl) ++localWrong; else if (left) ++localThin;
                if (wr) ++localWrong; else if (right) ++localThin;
                if (wl && wr) {
                    if (first >= last) mask(last, first + 1);  // one wrong base, or two whose words overlap
                    else if (wrongBeyond(sl, first, 1, last - first) || wrongBeyond(sr, last, -1, last - first)) mask(first, last + 1);
                    else { mask(first, first + 1); mask(last, last + 1); }
                } else if (wl) {
                    const int end = right ? last : len;
                    if (first < end && wrongBeyond(sl, first, 1, end - 1 - first)) mask(first, end); else mask(first, first + 1);
                } else if (wr) {
                    const int begin = left ? first + 1 : 0;
                    if (begin < last && wrongBeyond(sr, last, -1, last - begin)) mask(begin, last + 1); else mask(last, last + 1);
                }
                a = b;
            }
        };

        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int len = static_cast<int>(reads.length(r));
            if (len < k + 1) continue;
            ++localExamined;

            codes.assign(static_cast<size_t>(len), 0);
            bool ambiguous = false;
            for (int i = 0; i < len; ++i) {
                const int c = reads.baseAt(r, static_cast<uint32_t>(i));
                if (c < 0) { ambiguous = true; break; }
                codes[static_cast<size_t>(i)] = c;
            }
            if (ambiguous) continue;

            const int m = len - k + 1;
            fwd.assign(static_cast<size_t>(m), Kmer());
            ok.assign(static_cast<size_t>(m), 0);
            {
                Kmer f = 0;
                key.resize(static_cast<size_t>(m));
                for (int i = 0; i < len; ++i) {
                    f = pushBack(f, codes[static_cast<size_t>(i)], k);
                    if (i >= k - 1) {
                        const size_t p = static_cast<size_t>(i - k + 1);
                        fwd[p] = f;
                        solid.prefetch(key[p] = canonical(f, k));
                    }
                }
                for (const Kmer& x : key) solid.prefetchWord(x);
                for (size_t p = 0; p < key.size(); ++p) ok[p] = solid.contains(key[p]) ? 1 : 0;
            }

            // Longest trusted run anchors the correction; without one there is
            // nothing to extend from and the read is left untouched.
            int bestLo = -1, bestLen = 0, curLo = -1, curLen = 0;
            for (int i = 0; i < m; ++i) {
                if (ok[static_cast<size_t>(i)]) {
                    if (curLo < 0) { curLo = i; curLen = 0; }
                    ++curLen;
                    if (curLen > bestLen) { bestLen = curLen; bestLo = curLo; }
                } else {
                    curLo = -1;
                    curLen = 0;
                }
            }
            if (bestLo < 0 || bestLen < kMinAnchorRun) { ++localUncorrectable; if (judged.on && bestLo >= 0) judge(r, len, m); continue; }

            const int hi = bestLo + bestLen - 1;
            const int maxFixes = std::max(2, len / 10);
            int applied = 0;

            // Extend right: the only base the next k-mer adds is at pos+k.
            // `stopRight` is the first index we could not vouch for.
            int stopRight = len;
            bool ambiguousRight = false, capRight = false;
            Kmer cur = fwd[static_cast<size_t>(hi)];
            int posR = hi;
            for (; posR + 1 < m && (capMask || applied < maxFixes); ++posR) {
                const int pos = posR;
                const int idx = pos + k;
                const int obs = codes[static_cast<size_t>(idx)];
                Kmer cand = pushBack(cur, obs, k);
                if (solid.contains(canonical(cand, k))) { cur = cand; continue; }
                // Reachable only with capMask: the budget is spent and this base is not
                // vouched for, so it is a stall like any other.
                if (applied >= maxFixes) { stopRight = idx; capRight = true; ++localCapStops; break; }

                int bestBase = -1, bestScore = 0, bestCount = 0;
                for (int b = 0; b < 4; ++b) {
                    if (b == obs) continue;
                    Kmer t = pushBack(cur, b, k);
                    if (!solid.contains(canonical(t, k))) continue;
                    int score = 1;
                    Kmer tmp = t;
                    for (int j = 1; j <= kLookahead && pos + 1 + j < m; ++j) {
                        tmp = pushBack(tmp, codes[static_cast<size_t>(idx + j)], k);
                        if (!solid.contains(canonical(tmp, k))) break;
                        ++score;
                    }
                    if (score > bestScore) { bestScore = score; bestBase = b; bestCount = 1; }
                    else if (score == bestScore) { ++bestCount; }
                }
                // Near the read end there is little left to corroborate with, so
                // ask only for what the remaining length can possibly supply.
                const int avail = std::min(kLookahead, m - pos - 2);
                const int need = 1 + std::min(kMinCorroboration, avail);
                if (bestBase < 0 || bestScore < need) { stopRight = idx; break; }
                // Equal corroborating runs do not identify an allele. In the
                // experiment, refuse the alphabet-order winner and use the
                // existing unsupported-tail policy without inventing a base.
                if (requireUniqueBest && bestCount > 1) {
                    stopRight = idx;
                    ambiguousRight = true;
                    ++localAmbiguous;
                    break;
                }
                codes[static_cast<size_t>(idx)] = bestBase;
                fixes.push_back({static_cast<uint32_t>(r), static_cast<uint32_t>(idx),
                                 static_cast<uint8_t>(bestBase)});
                ++applied;
                cur = pushBack(cur, bestBase, k);
            }
            // Diagnostic (flag off): the walk ended because the budget ran out.
            if (!capMask && posR + 1 < m && applied >= maxFixes) ++localCapTruncated;

            // Extend left: the k-mer one position earlier adds the base at lo-1.
            // `stopLeft` is one past the last index we could not vouch for.
            int stopLeft = 0;
            bool ambiguousLeft = false, capLeft = false;
            cur = fwd[static_cast<size_t>(bestLo)];
            int posL = bestLo;
            for (; posL > 0 && (capMask || applied < maxFixes); --posL) {
                const int pos = posL;
                const int idx = pos - 1;
                const int obs = codes[static_cast<size_t>(idx)];
                Kmer cand = pushFront(cur, obs, k);
                if (solid.contains(canonical(cand, k))) { cur = cand; continue; }
                if (applied >= maxFixes) { stopLeft = idx + 1; capLeft = true; ++localCapStops; break; }

                int bestBase = -1, bestScore = 0, bestCount = 0;
                for (int b = 0; b < 4; ++b) {
                    if (b == obs) continue;
                    Kmer t = pushFront(cur, b, k);
                    if (!solid.contains(canonical(t, k))) continue;
                    int score = 1;
                    Kmer tmp = t;
                    for (int j = 1; j <= kLookahead && idx - j >= 0; ++j) {
                        tmp = pushFront(tmp, codes[static_cast<size_t>(idx - j)], k);
                        if (!solid.contains(canonical(tmp, k))) break;
                        ++score;
                    }
                    if (score > bestScore) { bestScore = score; bestBase = b; bestCount = 1; }
                    else if (score == bestScore) { ++bestCount; }
                }
                const int avail = std::min(kLookahead, idx);
                const int need = 1 + std::min(kMinCorroboration, avail);
                if (bestBase < 0 || bestScore < need) { stopLeft = idx + 1; break; }
                if (requireUniqueBest && bestCount > 1) {
                    stopLeft = idx + 1;
                    ambiguousLeft = true;
                    ++localAmbiguous;
                    break;
                }
                codes[static_cast<size_t>(idx)] = bestBase;
                fixes.push_back({static_cast<uint32_t>(r), static_cast<uint32_t>(idx),
                                 static_cast<uint8_t>(bestBase)});
                ++applied;
                cur = pushFront(cur, bestBase, k);
            }
            if (!capMask && posL > 0 && applied >= maxFixes) ++localCapTruncated;

            if (judged.on) {
                judge(r, len, m);
                if (applied) ++localCorrected;
                continue;
            }
            // Whatever lies past the point where correction stalled is sequence
            // the k-mer spectrum does not support. Drop it rather than let it
            // seed spurious branches. Short stretches are left alone: they cost
            // little and are usually just the read running out of coverage.
            if (stopRight < len && static_cast<uint32_t>(len - stopRight) >= minMaskRun) {
                masks.push_back({static_cast<uint32_t>(r), static_cast<uint32_t>(stopRight),
                                 static_cast<uint32_t>(len)});
                localMasked += static_cast<size_t>(len - stopRight);
                if (ambiguousRight) localAmbiguityMasked += static_cast<size_t>(len - stopRight);
                if (capRight) localCapMasked += static_cast<size_t>(len - stopRight);
            }
            if (stopLeft > 0 && static_cast<uint32_t>(stopLeft) >= minMaskRun) {
                masks.push_back({static_cast<uint32_t>(r), 0, static_cast<uint32_t>(stopLeft)});
                localMasked += static_cast<size_t>(stopLeft);
                if (ambiguousLeft) localAmbiguityMasked += static_cast<size_t>(stopLeft);
                if (capLeft) localCapMasked += static_cast<size_t>(stopLeft);
            }

            if (applied) ++localCorrected;
        }
        examined += localExamined;
        corrected += localCorrected;
        uncorrectable += localUncorrectable;
        maskedBases += localMasked;
        ambiguousExtensions += localAmbiguous;
        ambiguityMaskedBases += localAmbiguityMasked;
        capTruncated += localCapTruncated;
        capStops += localCapStops;
        capMaskedBases += localCapMasked;
        judgedWrong += localWrong;
        judgedThin += localThin;
    };

    WorkerPool pool;
    pool.reserve(static_cast<size_t>(threads));
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    // Applied serially: neighbouring reads share 64-bit words in the packed
    // store, so concurrent writes would race on the boundary words.
    for (const auto& v : perThread) {
        for (const Fix& f : v) {
            reads.setBase(f.read, f.pos, f.code);
            ++stats.basesCorrected;
        }
    }

    // Masks are applied after every substitution: setBase clears the ambiguous
    // bit for the position it writes, so masking first would be undone.
    for (const auto& v : perThreadMask) {
        for (const Mask& mk : v) {
            if (judged.hidden) {
                const uint32_t end = std::min(mk.to, reads.length(mk.read));
                for (uint32_t p = mk.from; p < end; ++p) {
                    if (reads.baseAt(mk.read, p) < 0) continue;      // not read by the machine, or hidden already
                    uint32_t q = p + 1;
                    while (q < end && reads.baseAt(mk.read, q) >= 0) ++q;
                    judged.hidden->push_back({mk.read, p, q});
                    p = q;
                }
            }
            reads.maskRange(mk.read, mk.from, mk.to);
            // Reads with an original ambiguous base were skipped above. These
            // IDs therefore authorize looking at retained raw bases after masks.
            if (maskedReadIds) maskedReadIds->push_back(mk.read);
        }
    }

    stats.readsExamined = examined.load();
    stats.readsCorrected = corrected.load();
    stats.readsUncorrectable = uncorrectable.load();
    stats.basesMasked = maskedBases.load();
    stats.ambiguousExtensions = ambiguousExtensions.load();
    stats.ambiguityMaskedBases = ambiguityMaskedBases.load();
    if (requireUniqueBest) {
        std::fprintf(stderr, "  [ec unique-best] rejected %zu ambiguous extensions; "
                             "%zu bases masked by those stops\n",
                     stats.ambiguousExtensions, stats.ambiguityMaskedBases);
    }
    if (judged.on)
        std::fprintf(stderr, "  [judged-mask] beside=%d best_letter=%.2e worst_letter=%.2e wrong_base=%.2e floor=%u loss_ratio=%g words_per_read=%.1f ends_wrong=%zu ends_thin=%zu bases_masked=%zu\n",
                     letters.width, letters.least(), letters.most(), judged.wrongBase, judged.floor, judged.lossRatio, wordsPerRead, judgedWrong.load(), judgedThin.load(), stats.basesMasked);
    // fix 30 counter on every call, zeros included (OBJECTIVE amendment A2). capTruncatedWalks
    // counts, with the flag off, the walks the budget cut short.
    std::fprintf(stderr, "  [ec_cap_mask] enabled=%d capTruncatedWalks=%zu capStops=%zu "
                         "basesMaskedAtCap=%zu\n",
                 capMask ? 1 : 0, capTruncated.load(), capStops.load(), capMaskedBases.load());
    return stats;
}

}  // namespace ts
