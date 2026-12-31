// Scaffold joins on calibrated odds (TESSERACT_SCAFFOLD_ODDS; the decision is src/join_odds.h).
//
// Reads the anchors of all pairs and the chains the resolver has built, and returns the joins between chain
// ends that the release rule left open and the links make at least 100 times as likely as everything else.
// It proposes only: ends that have a continuation in the graph, ends already joined, joins that would close a
// ring and both sides of a chain shorter than a fragment are left alone (a short chain can be a collapsed
// repeat whose two sides belong to different copies; no pair says which entry goes with which exit). A longer
// chain is joined on both sides only when its depth against both neighbours excludes a collapsed repeat.
// Unitigs the deep pass placed with the majority of their copies (`shared`) have other copies elsewhere: a
// chain that ends in one stays open there, and a neighbour's depth is measured without them.
// With TESSERACT_SCAFFOLD_CLASSES (1 with --meta) the rate of false links is that of the depths of the two chains, and
// how well the reads of a link fit the text they lie on counts too (ClassOdds in join_odds.h).
#include <algorithm>
#include <cstdio>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

#include "copy_test.h"
#include "envflags.h"
#include "join_odds.h"
#include "resolve.h"
#include "rule_count.h"
#include "steady_sort.h"
#include "word_tables.h"
#include "program.h"

namespace ts {

std::vector<PairedResolver::OddsJoin> PairedResolver::scaffoldOdds(const std::vector<std::vector<uint64_t>>& chains,
                                                                   const std::vector<uint32_t>& joinTo,
                                                                   const std::vector<char>& shared) const {
    std::vector<OddsJoin> out;
    const long ov = k_ - 1;
    const size_t nPorts = chains.size() * 2;
    if (!insert_.usable || readAnchors_.empty() || nPorts == 0) {
        std::fprintf(stderr, "[scaf-odds] enabled=1 usable=0 reason=no_fragment_model\n");
        return out;
    }

    // Where every unitig lies. One that occurs twice, or in no chain, places no read.
    struct Place { uint32_t chain = UINT32_MAX, at = 0; long start = 0; int orient = 0; int count = 0; };   // at: which unitig of the chain
    std::vector<Place> place(g_.nodes.size());
    std::vector<long> length(chains.size(), 0);
    std::vector<double> chainFragments(chains.size(), 0.0), chainBases(chains.size(), 0.0);   // where reads have one place
    std::vector<double> sharedFragments(chains.size(), 0.0), sharedBases(chains.size(), 0.0);        // of these, on `shared` unitigs
    size_t liveEnds = 0;
    for (uint32_t c = 0; c < chains.size(); ++c) {
        for (size_t i = 0; i < chains[c].size(); ++i) {
            const uint32_t u = unitigOf(chains[c][i]);
            const long start = i ? length[c] - ov : 0;
            Place& p = place[u];
            if (++p.count == 1) { p.chain = c; p.at = static_cast<uint32_t>(i); p.start = start; p.orient = orientOf(chains[c][i]); }
            length[c] = start + static_cast<long>(g_.nodes[u].seq.size());
        }
        if (!chains[c].empty()) liveEnds += 2;
    }
    std::vector<std::vector<std::uint32_t>> starts(chains.size());   // fragments by their start on the chain
    for (uint32_t c = 0; c < chains.size(); ++c) starts[c].assign(static_cast<size_t>(length[c]) / copytest::kTile + 1, 0);
    const auto countFragment = [&](uint32_t c, long at, bool onShared) {
        ++chainFragments[c];
        if (onShared) ++sharedFragments[c];
        ++starts[c][static_cast<size_t>(std::clamp<long>(at, 0, length[c] - 1)) / copytest::kTile];
    };
    for (size_t u = 0; u < place.size(); ++u)
        if (place[u].count == 1) {
            const double bases = static_cast<double>(g_.nodes[u].seq.size()) - static_cast<double>(ov);
            chainBases[place[u].chain] += bases;
            if (shared[u]) sharedBases[place[u].chain] += bases;
        }

    // One read as a chain sees it: the end it points to and the bases from its start to that end.
    struct Seen { uint32_t port = UINT32_MAX; long bases = 0, at = 0; bool shared = false; };
    const auto see = [&](size_t read) {
        Seen s;
        const Anchor& a = readAnchors_[read];
        if (!a.mapped() || a.unitig >= place.size()) return s;
        const Place& p = place[a.unitig];
        if (p.count != 1) return s;
        const long uLen = static_cast<long>(g_.nodes[a.unitig].seq.size());
        const long five = a.orient == 0 ? a.pos : a.pos + static_cast<long>(reads_.length(read)) - 1;
        const bool forward = (a.orient == 0) == (p.orient == 0);
        s.at = p.start + (p.orient == 0 ? five : uLen - 1 - five);
        s.bases = forward ? length[p.chain] - s.at : s.at + 1;
        if (s.bases <= 0) return s;
        s.port = p.chain * 2 + (forward ? 1u : 0u);
        s.shared = shared[a.unitig] != 0;
        return s;
    };

    const long maxF = std::min<long>(insert_.maxPlausible, static_cast<long>(insertHistogram_.size()) - 1);
    if (maxF <= 0) return out;
    const long farthest = maxF + ov;   // beyond this no gap >= -(k-1) lets a fragment leave the chain
    const bool byClass = kMeta && env::on("TESSERACT_SCAFFOLD_CLASSES", false);
    const double price = env::real("TESSERACT_SCAFFOLD_PRICE", joinodds::kPrice);
    std::vector<double> letters(byClass ? chains.size() : 0, 0.0);      // of the reads that lie on a chain
    // Pairs that lie in one chain as they should: every homeStep-th, so that there are never more than kHome.
    constexpr size_t kHome = size_t(1) << 20;
    std::vector<size_t> home;
    size_t homeStep = 1;
    const auto atHome = [&](size_t pair) {
        if (pair % homeStep) return;
        home.push_back(pair);
        if (home.size() <= kHome) return;
        homeStep *= 2;
        home.erase(std::remove_if(home.begin(), home.end(), [&](size_t p) { return p % homeStep != 0; }), home.end());
    };
    std::vector<std::vector<int>> nearReads(nPorts);
    double mapped = 0, nearCount = 0;
    struct PairLink { uint32_t a, b; long x, y; long atA, atB; size_t pair; };   // a <= b
    std::vector<PairLink> links;
    const size_t pairs = reads_.pairCount();
    for (size_t r = 0; r < 2 * pairs; ++r) {
        const Seen s = see(r);
        if (s.port == UINT32_MAX) continue;
        ++mapped;
        if (byClass) letters[s.port / 2] += static_cast<double>(reads_.length(r));
        // the mates of a fragment are not two observations of the depth
        if (r % 2 == 0 || see(r - 1).port == UINT32_MAX) countFragment(s.port / 2, s.at, s.shared);
        if (s.bases <= farthest) { ++nearCount; nearReads[s.port].push_back(static_cast<int>(s.bases)); }
        if (r % 2) continue;
        const Seen t = see(r + 1);
        if (t.port == UINT32_MAX) continue;
        if (s.port / 2 == t.port / 2) {
            // Mates that face each other within a fragment are where they belong; so is a dovetail of a short one.
            const long fragment = (s.port % 2 ? t.at - s.at : s.at - t.at) + 1;
            const long shortest = -static_cast<long>(std::max(reads_.length(r), reads_.length(r + 1)));
            if (s.port != t.port && fragment >= shortest && fragment <= maxF) { if (byClass) atHome(r / 2); continue; }
        }
        PairLink l{s.port, t.port, s.bases, t.bases, s.at, t.at, r / 2};
        if (l.b < l.a) l = PairLink{t.port, s.port, t.bases, s.bases, t.at, s.at, r / 2};
        links.push_back(l);
    }
    // Copies of one fragment (same two starts) are one observation.
    const auto key = [](const PairLink& l) { return std::make_tuple(l.a, l.b, l.x, l.y); };
    ::steady::sort(links.begin(), links.end(), [&](const PairLink& p, const PairLink& q) { return key(p) < key(q); });
    links.erase(std::unique(links.begin(), links.end(), [&](const PairLink& p, const PairLink& q) { return key(p) == key(q); }), links.end());

    // The letters in which the reads of a pair differ from the chains they lie on; what hangs over a chain is not compared.
    // A letter that the correction gave up is compared as it was read.
    const auto differs = [&](size_t read) {
        const Anchor& a = readAnchors_[read];
        const Place& p = place[a.unitig];
        const std::vector<uint64_t>& ch = chains[p.chain];
        const auto sizeOf = [&](size_t i) { return static_cast<long>(g_.nodes[unitigOf(ch[i])].seq.size()); };
        const long len = static_cast<long>(reads_.length(read));
        const bool along = (a.orient == 0) == (p.orient == 0);
        size_t i = p.at;
        long x = p.orient == 0 ? a.pos : sizeOf(i) - a.pos - len;      // where the read begins on unitig i, as the chain runs
        while (x < 0 && i > 0) x += sizeOf(--i) - ov;
        int n = 0;
        for (long j = 0; j < len; ++j, ++x) {
            while (i + 1 < ch.size() && x >= sizeOf(i)) x -= sizeOf(i++) - ov;
            if (x < 0) continue;
            if (x >= sizeOf(i)) break;
            const std::string& text = g_.nodes[unitigOf(ch[i])].seq;
            const bool forward = orientOf(ch[i]) == 0;
            const char c = text[static_cast<size_t>(forward ? x : sizeOf(i) - 1 - x)];
            const int written = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3;
            const int seen = reads_.rawBaseAt(read, static_cast<uint32_t>(along ? j : len - 1 - j));
            n += (forward ? written : 3 - written) != (along ? seen : 3 - seen);
        }
        return n;
    };
    const auto fitOf = [&](size_t pair) { return static_cast<uint8_t>(joinodds::fitClass(differs(2 * pair) + differs(2 * pair + 1))); };
    std::vector<uint8_t> chainClass(letters.size(), 0), linkFit(byClass ? links.size() : 0, 0);
    joinodds::ClassCounts counts;
    std::vector<double> readsOf(joinodds::kDepthClasses, 0.0), nearOf(joinodds::kDepthClasses, 0.0);
    const auto classOf = [&](uint32_t port) { return static_cast<int>(chainClass[port / 2]); };
    if (byClass) {
        for (size_t c = 0; c < letters.size(); ++c)
            chainClass[c] = static_cast<uint8_t>(joinodds::depthClass(length[c] > 0 ? letters[c] / static_cast<double>(length[c]) : 0.0));
        for (size_t r = 0; r < 2 * pairs; ++r) { const Seen s = see(r); if (s.port != UINT32_MAX) ++readsOf[static_cast<size_t>(classOf(s.port))]; }
        std::vector<std::vector<double>> nearAt(joinodds::kDepthClasses, std::vector<double>(static_cast<size_t>(farthest) + 1, 0.0));
        for (uint32_t p = 0; p < nPorts; ++p)
            for (const int x : nearReads[p]) { ++nearOf[static_cast<size_t>(classOf(p))]; ++nearAt[static_cast<size_t>(classOf(p))][static_cast<size_t>(x)]; }
        for (int a = 0; a < joinodds::kDepthClasses; ++a)
            for (int b = a; b < joinodds::kDepthClasses; ++b) {
                const size_t i = static_cast<size_t>(a), j = static_cast<size_t>(b);
                counts.deepPairs.add(a, b, (a == b ? 0.5 : 1.0) * (readsOf[i] * readsOf[j] - nearOf[i] * nearOf[j]));
            }
        joinodds::addEndPairs(counts.endPairs, nearAt, maxF + ov + 1);
        shareOut(links.size(), threads_, [&](size_t i) { linkFit[i] = fitOf(links[i].pair); });
        std::vector<uint8_t> homeFit(home.size(), 0);
        shareOut(home.size(), threads_, [&](size_t i) { homeFit[i] = fitOf(home[i]); });
        for (size_t i = 0; i < home.size(); ++i) ++counts.home[static_cast<size_t>(classOf(see(2 * home[i]).port))][homeFit[i]];
        const PairLink* before = nullptr;
        for (size_t i = 0; i < links.size(); ++i) {
            const PairLink& l = links[i];
            const bool deep = l.x > farthest || l.y > farthest;
            if (!deep && (l.a / 2 == l.b / 2 || l.x + l.y - ov <= maxF)) continue;
            ++counts.strange[static_cast<size_t>(std::min(classOf(l.a), classOf(l.b)))][linkFit[i]];
            if (deep) continue;
            if (!before || before->a != l.a || before->b != l.b) counts.endPlaces.add(classOf(l.a), classOf(l.b), 1);
            before = &l;
        }
    }

    // Decoys: at least one read lies too deep in its own chain for any join of the two ends to explain it.
    const auto tile = [&](uint32_t port, long at) { return (static_cast<uint64_t>(port) << 32) | static_cast<uint64_t>(at / maxF); };
    std::map<std::pair<uint64_t, uint64_t>, int> tiles;
    long long decoys = 0, crowded = 0, places = 0;
    for (const PairLink& l : links)
        if (l.x > farthest || l.y > farthest) { ++decoys; ++tiles[{tile(l.a, l.atA), tile(l.b, l.atB)}]; }
    for (const auto& kv : tiles) {
        int around = 0;
        for (int i = -1; i <= 1; ++i)
            for (int j = -1; j <= 1; ++j) {
                const auto it = tiles.find({kv.first.first + static_cast<uint64_t>(i), kv.first.second + static_cast<uint64_t>(j)});
                if (it != tiles.end()) around += it->second;
            }
        if (around > 1) crowded += kv.second;
    }
    // Touching tiles are one place.
    std::set<std::pair<uint64_t, uint64_t>> open;
    for (const auto& kv : tiles) open.insert(kv.first);
    while (!open.empty()) {
        ++places;
        std::vector<std::pair<uint64_t, uint64_t>> todo{*open.begin()};
        if (byClass) counts.deepPlaces.add(classOf(static_cast<uint32_t>(todo[0].first >> 32)), classOf(static_cast<uint32_t>(todo[0].second >> 32)), 1);
        open.erase(open.begin());
        while (!todo.empty()) {
            const auto t = todo.back();
            todo.pop_back();
            for (int i = -1; i <= 1; ++i)
                for (int j = -1; j <= 1; ++j) {
                    const auto it = open.find({t.first + static_cast<uint64_t>(i), t.second + static_cast<uint64_t>(j)});
                    if (it == open.end()) continue;
                    todo.push_back(*it);
                    open.erase(it);
                }
        }
    }
    const double deepPairs = 0.5 * (mapped * mapped - nearCount * nearCount);
    const joinodds::Calibration cal = joinodds::calibrate(insertHistogram_, insert_.minPlausible, static_cast<int>(maxF),
                                                          places, decoys, crowded, deepPairs);
    joinodds::ClassOdds classes;
    if constexpr (kMeta) if (byClass) classes = joinodds::ClassOdds(counts, cal);

    // The links of every end, by the place they lead to: another end, or a stretch inside a chain.
    std::map<std::pair<uint32_t, uint32_t>, std::vector<const PairLink*>> between;
    std::map<std::pair<uint32_t, uint64_t>, std::vector<int>> inside;
    for (const PairLink& l : links) {
        if (l.x <= farthest && l.y <= farthest && l.x + l.y - ov <= maxF) { between[{l.a, l.b}].push_back(&l); continue; }
        if (l.x <= farthest) inside[{l.a, tile(l.b, l.atB)}].push_back(static_cast<int>(l.x));
        if (l.y <= farthest) inside[{l.b, tile(l.a, l.atA)}].push_back(static_cast<int>(l.y));
    }
    for (uint32_t c = 0; c < chains.size(); ++c) if (!starts[c].empty()) starts[c].pop_back();   // not a whole tile
    const copytest::Spread spread = copytest::measure(starts);
    // The sequence that runs into an end.
    const auto leaving = [&](uint32_t port) {
        const std::vector<uint64_t>& ch = chains[port / 2];
        const uint64_t oid = port % 2 ? ch.back() : (ch.front() ^ 1);
        const std::string s = g_.oriented(unitigOf(oid), orientOf(oid));
        return s.substr(s.size() - std::min(s.size(), static_cast<size_t>(ov)));
    };
    std::vector<std::string> tails(nPorts);
    for (uint32_t p = 0; p < nPorts; ++p) if (!chains[p / 2].empty()) tails[p] = leaving(p);
    std::set<std::pair<size_t, size_t>> linked;
    for (const auto& kv : between) if (kv.first.first != kv.first.second) linked.insert(kv.first);
    const double accident = joinodds::overlapRate(tails, linked);
    struct Rated { uint32_t a, b; double ratio; int gap, n; double posterior; int overlap; size_t atA = 0, atB = 0; double oneRate = 0; int fit = 0; };   // oneRate, fit: with byClass
    std::vector<std::vector<double>> ratiosAt(nPorts);   // the ratios of all places an end is linked to; atA, atB: which of them is the join's own
    std::vector<std::vector<double>> oneRateAt(byClass ? nPorts : 0);   // the same with the one rate of the sample, for the log
    std::vector<decltype(between)::const_iterator> ofEnds;
    std::vector<decltype(inside)::const_iterator> ofStretches;
    for (auto it = between.cbegin(); it != between.cend(); ++it) ofEnds.push_back(it);
    for (auto it = inside.cbegin(); it != inside.cend(); ++it) ofStretches.push_back(it);
    std::vector<Rated> rated(ofEnds.size());
    shareOut(ofEnds.size(), threads_, [&](size_t at) {
        const auto& kv = *ofEnds[at];
        joinodds::Evidence e;
        for (const PairLink* l : kv.second) e.spans.push_back(static_cast<int>(l->x + l->y));
        e.reachI = nearReads[kv.first.first];
        e.reachJ = nearReads[kv.first.second];
        e.minGap = -static_cast<int>(ov);
        e.minAnchor = kMap_;
        double ratio = 0, oneRate = 0;
        int fit = 0;
        if (byClass) {
            // Of several links the middle one says how well their reads fit.
            std::vector<uint8_t> fits;
            for (const PairLink* l : kv.second) fits.push_back(linkFit[static_cast<size_t>(l - links.data())]);
            ::steady::sort(fits.begin(), fits.end());
            fit = fits[fits.size() / 2];
            const int ca = classOf(kv.first.first), cb = classOf(kv.first.second);
            ratio = joinodds::likelihoodRatio(e, cal, classes.rate(ca, cb), &oneRate) * classes.fit(ca, cb, fit);
        } else {
            ratio = joinodds::likelihoodRatio(e, cal);
        }
        // The gap as the release estimates it: the mean fragment less the median of the bases seen.
        ::steady::sort(e.spans.begin(), e.spans.end());
        int gap = std::max(e.minGap, static_cast<int>(insert_.mean) - e.spans[e.spans.size() / 2]), overlap = 0;
        if (joinodds::accept(ratio / static_cast<double>(liveEnds), price))   // the rest is not joined whatever its rivals
            overlap = joinodds::provenOverlap(e, cal, tails[kv.first.first], reverseComplement(tails[kv.first.second]), accident);
        if (overlap > 0) gap = -overlap;
        rated[at] = {kv.first.first, kv.first.second, ratio, gap, static_cast<int>(kv.second.size()), 0, overlap, 0, 0, oneRate, fit};
    });
    for (Rated& r : rated) {
        r.atA = r.atB = ratiosAt[r.a].size();
        ratiosAt[r.a].push_back(r.ratio);
        if (r.b != r.a) { r.atB = ratiosAt[r.b].size(); ratiosAt[r.b].push_back(r.ratio); }
        if (!byClass) continue;
        oneRateAt[r.a].push_back(r.oneRate);
        if (r.b != r.a) oneRateAt[r.b].push_back(r.oneRate);
    }
    std::vector<double> ratioInside(ofStretches.size(), 0.0), oneRateInside(byClass ? ofStretches.size() : 0, 0.0);
    shareOut(ofStretches.size(), threads_, [&](size_t at) {
        const auto& kv = *ofStretches[at];
        joinodds::Evidence e;
        for (const int x : kv.second) e.spans.push_back(x + kMap_);
        e.reachI = nearReads[kv.first.first];
        e.minGap = -static_cast<int>(ov);
        e.minAnchor = kMap_;
        if (byClass) ratioInside[at] = joinodds::likelihoodRatio(e, cal, classes.rate(classOf(kv.first.first), classOf(static_cast<uint32_t>(kv.first.second >> 32))), &oneRateInside[at]);
        else ratioInside[at] = joinodds::likelihoodRatio(e, cal);
    });
    for (size_t i = 0; i < ofStretches.size(); ++i) ratiosAt[ofStretches[i]->first.first].push_back(ratioInside[i]);
    for (size_t i = 0; i < oneRateInside.size(); ++i) oneRateAt[ofStretches[i]->first.first].push_back(oneRateInside[i]);
    // The sum less the own ratio is 0 as soon as that ratio is 1e16 times the others, however many they are against the ends: with
    // TESSERACT_ODDS_RIVAL_SUM the others are added up.
    const bool addUp = env::on("TESSERACT_ODDS_RIVAL_SUM", false);
    const auto rivalsIn = [](const std::vector<double>& all, size_t own, bool addUp) {
        double sum = 0;
        for (size_t i = 0; i < all.size(); ++i) if (!addUp || i != own) sum += all[i];
        return addUp ? sum : std::max(0.0, sum - all[own]);
    };
    const auto odds = [&](const Rated& r, bool addUp) {
        return joinodds::posteriorOdds(r.ratio, rivalsIn(ratiosAt[r.a], r.atA, addUp), rivalsIn(ratiosAt[r.b], r.atB, addUp), static_cast<double>(liveEnds));
    };
    const auto oddsAtOneRate = [&](const Rated& r) {
        return joinodds::posteriorOdds(r.oneRate, rivalsIn(oneRateAt[r.a], r.atA, addUp), rivalsIn(oneRateAt[r.b], r.atB, addUp), static_cast<double>(liveEnds));
    };
    size_t allowedBefore = 0, allowedNow = 0;
    for (Rated& r : rated) {
        r.posterior = odds(r, addUp);
        if (byClass) {
            const bool then = joinodds::accept(oddsAtOneRate(r), price), now = joinodds::accept(r.posterior, price);
            allowedBefore += then;
            allowedNow += now;
            if (then != now) fired::add(fired::ScaffoldClasses);
        }
        if (!addUp) continue;
        const double before = odds(r, false);
        if (joinodds::accept(before, price) == joinodds::accept(r.posterior, price)) continue;
        char where[160];
        std::snprintf(where, sizeof where, "ends=%u,%u links=%d gap=%d odds_before=%.3g odds=%.3g", r.a, r.b, r.n, r.gap, before, r.posterior);
        fired::add(fired::OddsRivalSum, 1, where);
    }
    ::steady::sort(rated.begin(), rated.end(), [](const Rated& p, const Rated& q) {
        return p.posterior != q.posterior ? p.posterior > q.posterior : std::make_pair(p.a, p.b) < std::make_pair(q.a, q.b);
    });

    const auto deadEnd = [&](uint32_t port) {
        const std::vector<uint64_t>& ch = chains[port / 2];
        const uint64_t oid = port % 2 ? ch.back() : ch.front();
        const int end = (port % 2 == 1) == (orientOf(oid) == 0) ? 1 : 0;
        for (const ts::Link& l : g_.nodes[unitigOf(oid)].ends[end]) if (!g_.nodes[l.to].deleted) return false;
        return true;
    };
    const auto endsShared = [&](uint32_t port) {
        const std::vector<uint64_t>& ch = chains[port / 2];
        return shared[unitigOf(port % 2 ? ch.back() : ch.front())] != 0;
    };
    std::vector<uint32_t> root(chains.size());
    std::iota(root.begin(), root.end(), 0u);
    const auto find = [&](uint32_t c) { while (root[c] != c) c = root[c] = root[root[c]]; return c; };
    std::vector<char> used(nPorts, 0);
    std::vector<uint32_t> partner = joinTo;
    // Would joining port p to port q pass through a chain that may be several copies in one?
    const auto throughCopies = [&](uint32_t p, uint32_t q) {
        if (!used[p ^ 1u]) return false;
        const uint32_t mid = p / 2;
        // fragments that would leave the chain at its dead ends are missing from it
        const double room = chainBases[mid] * copytest::roomForFragments(static_cast<double>(length[mid]), cal.pdf) / static_cast<double>(length[mid]);
        for (const uint32_t n : {q / 2, partner[p ^ 1u] / 2})
            if (copytest::mayBeSeveralCopies(chainFragments[mid], room, chainFragments[n] - sharedFragments[n], chainBases[n] - sharedBases[n], spread)) return true;
        return false;
    };
    // The same inside one chain: a repeat that is joined in the graph to a neighbour of one of its copies.
    const size_t edge = static_cast<size_t>(insert_.mean) / copytest::kTile + 1;
    const auto repeatAtEnd = [&](uint32_t p) {
        std::vector<std::uint32_t> t = starts[p / 2];
        if (p % 2) std::reverse(t.begin(), t.end());
        return copytest::beginsWithRepeat(t, edge, spread);
    };
    for (uint32_t p = 0; p < nPorts; ++p)
        if (joinTo[p] != UINT32_MAX) { used[p] = 1; root[find(p / 2)] = find(joinTo[p] / 2); }
    size_t confirmed = 0;
    for (const Rated& r : rated) {
        const char* verdict = "join";
        const auto shortTaken = [&](uint32_t p) { return length[p / 2] < farthest && used[p ^ 1u]; };
        if (joinTo[r.a] == r.b) { verdict = "release"; ++confirmed; }
        else if (!joinodds::accept(r.posterior, price)) verdict = "odds";
        else if (used[r.a] || used[r.b]) verdict = "end_taken";
        else if (!deadEnd(r.a) || !deadEnd(r.b)) verdict = "graph_continues";
        else if (endsShared(r.a) || endsShared(r.b)) verdict = "shared_end";
        else if (find(r.a / 2) == find(r.b / 2)) verdict = "ring";
        else if (shortTaken(r.a) || shortTaken(r.b)) verdict = "short_chain";
        else if (repeatAtEnd(r.a) || repeatAtEnd(r.b)) verdict = "repeat_at_end";
        else if (throughCopies(r.a, r.b) || throughCopies(r.b, r.a)) verdict = "copies";
        else {
            used[r.a] = used[r.b] = 1;
            partner[r.a] = r.b;
            partner[r.b] = r.a;
            root[find(r.a / 2)] = find(r.b / 2);
            out.push_back({r.a, r.b, r.gap, r.n, r.posterior, r.overlap});
        }
        const auto tail = [&](uint32_t p) { return unitigOf(p % 2 ? chains[p / 2].back() : chains[p / 2].front()); };
        char more[160] = "";
        if (byClass)
            std::snprintf(more, sizeof more, " depths=%.2f,%.2f fit=%d fit_factor=%.3g rate=%.3g odds_one_rate=%.3g", letters[r.a / 2] / static_cast<double>(length[r.a / 2]),
                          letters[r.b / 2] / static_cast<double>(length[r.b / 2]), r.fit, classes.fit(classOf(r.a), classOf(r.b), r.fit), classes.rate(classOf(r.a), classOf(r.b)), oddsAtOneRate(r));
        std::fprintf(stderr, "[scaf-odds-pair] ends=%u,%u unitigs=%u,%u lengths=%ld,%ld links=%d gap=%d overlap=%d ratio=%.3g odds=%.3g verdict=%s%s\n",
                     r.a, r.b, tail(r.a), tail(r.b), length[r.a / 2], length[r.b / 2], r.n, r.gap, r.overlap, r.ratio, r.posterior, verdict, more);
    }
    std::fprintf(stderr, "[scaf-odds] enabled=1 usable=%d ends=%zu mapped=%.0f near=%.0f links=%zu false_links=%lld crowded=%lld false_places=%lld "
                 "false_rate=%.3g pile_up=%.3g depth_scales=%zu depth_spread=%.3f max_fragment=%ld candidates=%zu release_joins_seen=%zu joins=%zu\n",
                 cal.usable ? 1 : 0, liveEnds, mapped, nearCount, links.size(), decoys, crowded, places, cal.falseRate, cal.pileUp, spread.variance.size(),
                 spread.usable() ? spread.variance.front() : 0.0, maxF,
                 rated.size(), confirmed, out.size());
    if (byClass) {
        double strange = 0, tooLong = 0;
        for (int q = 0; q < joinodds::kDepthClasses; ++q) {
            const size_t i = static_cast<size_t>(q);
            const double atHomeHere = std::accumulate(counts.home[i].begin(), counts.home[i].end(), 0.0), strangeHere = std::accumulate(counts.strange[i].begin(), counts.strange[i].end(), 0.0);
            strange += strangeHere;
            for (int b = 0; b < joinodds::kDepthClasses; ++b) tooLong += counts.endPlaces(q, b);
            if (!(readsOf[i] > 0)) continue;
            std::string factors;
            for (int d = 0; d < joinodds::kFits; ++d) {
                char one[24];
                std::snprintf(one, sizeof one, "%s%.3g", d ? "," : "", classes.fit(q, q, d));
                factors += one;
            }
            std::fprintf(stderr, "[scaf-odds-class] depth_from=%.2f reads=%.0f near=%.0f rate=%.3g over_one_rate=%.3g home=%.0f impossible=%.0f fit_factors=%s\n", joinodds::depthOfClass(q), readsOf[i], nearOf[i],
                         classes.rate(q, q), cal.falseRate > 0 ? classes.rate(q, q) / cal.falseRate : 0.0, atHomeHere, strangeHere, factors.c_str());
        }
        std::fprintf(stderr, "[scaf-odds-classes] enabled=1 price=%.4g impossible_links=%.0f too_long_places=%.0f home_pairs=%zu home_step=%zu allowed_one_rate=%zu allowed=%zu\n", price, strange, tooLong,
                     home.size(), homeStep, allowedBefore, allowedNow);
    }
    return out;
}

}  // namespace ts
