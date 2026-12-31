// The list of the letters in doubt is changed where it stands: of a large metagenome it has gigabytes. Until commit 1b3b65a every step wrote a second list and
// took it in place of the first. Both ways have to give the same rows in the same order. This program puts random records, joins, cuts and lists before
// the five functions that change it, and compares what comes out with the numbers that the code of that commit gave for the same questions
// (kThen; the program can be built with its sources as well: it prints the numbers of now).
// The lists hold: nothing at all, one place twice with different content, rows in no order, rows at the first and the last letter of a scaffold and of a contig,
// rows between contigs, rows of scaffolds that do not exist.
// A rule of these functions that is changed on purpose changes its number. Then the new one is written here, after a look at the difference.
#include "base_certainty.h"
#include "emit_post.h"
#include "mosaic_open.h"
#include "one_place.h"
#include "test_env.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <tuple>
#include <vector>

using namespace ts;
using certainty::Action;
using certainty::Site;

namespace {
std::mt19937 g;
size_t below(size_t n) { return g() % n; }

struct Sum {
    uint64_t h = 1469598103934665603ull;
    void byte(unsigned char c) { h = (h ^ c) * 1099511628211ull; }
    void number(uint64_t x) { for (int i = 0; i < 8; ++i) byte(static_cast<unsigned char>(x >> (8 * i))); }
    void text(const std::string& s) { number(s.size()); for (const char c : s) byte(static_cast<unsigned char>(c)); }
    void real(double x) { uint64_t b; std::memcpy(&b, &x, 8); number(b); }
    void rows(const std::vector<Site>& all) {
        number(all.size());
        for (const Site& s : all) {
            number(s.record); number(s.position); real(s.wrong); number(s.fragments); number(s.forWritten); number(s.forBest); number(s.agree);
            for (const float c : s.chance) real(static_cast<double>(c));
            byte(static_cast<unsigned char>(s.written)); byte(static_cast<unsigned char>(s.best)); byte(static_cast<unsigned char>(s.otherGenome));
            number(static_cast<uint64_t>(s.action));
            for (const bool b : {s.placeholder, s.closed, s.kept, s.offReads, s.firm, s.bothReal, s.single, s.settled}) byte(b);
        }
    }
};

Site any(size_t record, size_t position) {
    Site s;
    s.record = static_cast<decltype(s.record)>(record);
    s.position = static_cast<decltype(s.position)>(position);
    s.written = "ACGT"[below(4)];
    s.best = "ACGTN"[below(5)];
    s.action = std::vector<Action>{Action::Mask, Action::Mask, Action::Doubt, Action::Unseen, Action::Mixed, Action::Keep}[below(6)];
    s.fragments = static_cast<uint32_t>(below(4));
    s.forWritten = static_cast<uint32_t>(below(3));
    s.forBest = static_cast<uint32_t>(below(3));
    s.agree = static_cast<decltype(s.agree)>(below(4));
    s.wrong = below(5) ? 0.125 * static_cast<double>(below(8)) : 1.0 / static_cast<double>(1 + below(100000));
    const size_t most = s.best == 'N' ? below(4) : std::string("ACGT").find(s.best);
    s.chance[most] = below(2) ? 1.0f : 0.5f;
    s.chance[below(4)] += 0.25f;
    s.firm = below(4) != 0;
    s.placeholder = below(5) == 0;
    s.closed = below(7) == 0;
    s.offReads = below(9) == 0;
    s.single = below(3) == 0;
    s.bothReal = below(9) == 0;
    if (below(12) == 0) s.otherGenome = "ACGT"[below(4)];
    return s;
}

std::string letters(size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[below(4)]; return s; }

struct Book {
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags, judged;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks;
    std::vector<int> phases;
    std::vector<Site> uncertain;
    oneplace::Records rec;
    size_t live = 0;
    Book() {
        const size_t n = 1 + below(6);
        for (size_t s = 0; s < n; ++s) {
            std::string text = letters(30 + below(30));
            for (size_t k = below(3); k > 0; --k) text += std::string(1 + below(12), 'N') + letters(30 + below(30));
            scaffolds.push_back(text);
            tags.push_back(std::vector<std::string>{"_chr", "_unk", "_plas_1", "_chr_circular"}[below(4)]);
            covs.push_back(static_cast<double>(1 + below(50)));
            paths.emplace_back();
            blocks.push_back(tags.back() == "_plas_1" ? 1 : tags.back() == "_unk" ? 3 : 0);
            phases.push_back(static_cast<int>(below(2)));
        }
        pieces = splitAtGaps(scaffolds, tags, covs);
        judged = scaffolds;
        for (EmitPiece& p : pieces) {
            if (below(4) == 0) { const size_t k = 1 + below(4); p.cutFrontSeq = p.seq.substr(0, k); p.seq.erase(0, k); }
            if (below(4) == 0) { const size_t k = 1 + below(4); p.cutBackSeq = p.seq.substr(p.seq.size() - k); p.seq.resize(p.seq.size() - k); }
            if (below(12) == 0) p.drop = 1;
            else ++live;
            if (below(10) == 0) judged[p.scaffold][p.objBegin + below(p.objEnd - p.objBegin)] = "ACGT"[below(4)];       // edited since it was judged
        }
        list(uncertain, below(8) == 0 ? 0 : 1 + below(5), n + (below(6) == 0));
        rec.pieces = &pieces; rec.scaffolds = &scaffolds; rec.tags = &tags; rec.covs = &covs; rec.paths = &paths; rec.blocks = &blocks; rec.phases = &phases;
        rec.uncertain = &uncertain; rec.judged = &judged; rec.groups = 1;
    }
    // one row for every `oneOf` letters (0: none); some lists have a place twice, and some have no order
    void list(std::vector<Site>& to, size_t oneOf, size_t records) {
        to.clear();
        if (oneOf == 0) return;
        for (size_t s = 0; s < records; ++s) {
            const size_t length = s < scaffolds.size() ? scaffolds[s].size() : 20;
            const bool ends = below(2);
            for (size_t p = 0; p < length; ++p) if (below(oneOf) == 0 || (ends && (p == 0 || p + 1 == length))) to.push_back(any(s, p));
        }
        for (const EmitPiece& p : pieces) if (below(3) == 0) { to.push_back(any(p.scaffold, p.objBegin)); to.push_back(any(p.scaffold, p.objEnd - 1)); }
        if (below(3)) once(to);
        else if (below(2)) for (size_t i = to.size(); i > 1; --i) std::swap(to[i - 1], to[below(i)]);
        else order(to);
    }
    static bool sooner(const Site& a, const Site& b) { return std::tie(a.record, a.position) < std::tie(b.record, b.position); }
    static void order(std::vector<Site>& v) {                 // insertion sort: the same on every computer
        for (size_t i = 1; i < v.size(); ++i) for (size_t j = i; j > 0 && sooner(v[j], v[j - 1]); --j) std::swap(v[j], v[j - 1]);
    }
    static void once(std::vector<Site>& v) {
        order(v);
        size_t n = 0;
        for (size_t i = 0; i < v.size(); ++i) if (n == 0 || sooner(v[n - 1], v[i])) { const Site s = v[i]; v[n++] = s; }
        v.resize(n);
    }
    void into(Sum& h) const {
        h.rows(uncertain);
        for (const std::string& s : scaffolds) h.text(s);
        for (const std::string& s : judged) h.text(s);
        for (const EmitPiece& p : pieces) { h.text(p.seq); h.number(p.scaffold); h.number(p.objBegin); }
    }
};

oneplace::Zones zones(const Book& b) {
    oneplace::Zones z;
    for (size_t n = below(6); n > 0; --n) {
        const size_t s = below(b.scaffolds.size()), l = b.scaffolds[s].size(), from = below(3) ? below(l) : 0;
        z[s].push_back({from, below(3) ? from + below(20) : l});
    }
    return z;
}

uint64_t joining() {                                          // oneplace::apply()
    Sum h;
    for (int round = 0; round < 6000; ++round) {
        Book b;
        std::vector<oneplace::Join> joins;
        for (size_t n = below(5); n > 0; --n) {
            oneplace::Join j;
            j.x = static_cast<int>(below(2 * b.live + 1));
            j.y = static_cast<int>(below(2 * b.live + 1));
            if (b.live == 0 || j.x >> 1 == j.y >> 1) continue;
            j.gap = static_cast<int>(below(12)) - 4;
            if (below(3) == 0) { j.lostX = static_cast<int>(below(4)) + (j.gap < 0 ? -j.gap : 0); j.lostY = static_cast<int>(below(4)) + (j.gap < 0 ? -j.gap : 0); }
            j.cut = static_cast<int>(below(3));
            j.junction = letters(static_cast<size_t>(j.cut + j.bases()) + below(3));
            for (char& c : j.junction) if (below(3) == 0) c = 'N';
            j.plain = j.junction;
            for (size_t i = 0; i < j.plain.size(); ++i) if (j.plain[i] == 'N') { j.plain[i] = 'A'; if (below(2)) j.unknown.push_back(i); }
            j.offReads = below(4) == 0;
            if (below(5) == 0) { j.open = "not proven"; j.link = below(2); j.first = below(2); j.distance = static_cast<int>(below(40)) - 10; }
            joins.push_back(j);
        }
        const oneplace::Applied done = oneplace::apply(joins, b.rec);
        h.number(done.joins);
        h.number(done.links);
        b.into(h);
    }
    return h.h;
}

uint64_t parting() {                                          // mosaic::part()
    Sum h;
    for (int round = 0; round < 6000; ++round) {
        Book b;
        std::vector<mosaic::Opening> cuts;
        std::vector<mosaic::Change> changes;
        std::vector<mosaic::Kept> kept;
        const bool keeping = below(3) == 0;
        for (size_t i = 0; i < b.pieces.size(); ++i) {
            const size_t l = b.pieces[i].seq.size();
            if (b.pieces[i].drop || l < 4) continue;
            if (keeping && below(3) == 0) {
                mosaic::Kept k;
                k.piece = i;
                for (size_t at = below(3); at < l && below(5);) { const size_t to = at + 1 + below(l - at); k.parts.push_back({at, to}); at = to + below(3); }
                kept.push_back(k);
            } else if (below(3) == 0) {
                for (size_t n = 1 + below(2); n > 0; --n) cuts.push_back({i, 1 + below(l - 1), below(4), below(4)});
            }
            if (below(4) == 0) changes.push_back({i, below(3) ? below(l) : 0, "ACGT"[below(4)]});
        }
        const mosaic::Parted done = mosaic::part(cuts, changes, b.rec, kept);
        h.number(done.scaffolds);
        b.into(h);
    }
    return h.h;
}

uint64_t answering() {                                        // oneplace::answered(), and renew() behind it as review() does
    Sum h;
    for (int round = 0; round < 12000; ++round) {
        ::setenv("TESSERACT_JOIN_LETTERS", round & 1 ? "1" : "0", 1);
        ::setenv("TESSERACT_SMALL_LETTERS", round & 2 ? "2" : "1", 1);
        Book b;
        std::vector<Site> fresh;
        b.list(fresh, 1 + below(3), b.scaffolds.size());
        Book::once(fresh);                                    // a judgement has one row for a place, in order
        const oneplace::Zones z = zones(b);
        oneplace::Review v;
        const std::vector<Site> left = oneplace::answered(z, fresh, b.rec, v);
        h.rows(left);
        h.number(v.agreed);
        h.number(v.kept);
        b.into(h);
        oneplace::renew(z, left, b.uncertain, v, round & 1);
        h.number(v.sites);
        h.number(v.open);
        b.into(h);
    }
    ::unsetenv("TESSERACT_JOIN_LETTERS");
    ::unsetenv("TESSERACT_SMALL_LETTERS");
    return h.h;
}

uint64_t renewing() {                                         // oneplace::renew() alone, also with a judgement that has no order
    Sum h;
    for (int round = 0; round < 12000; ++round) {
        ::setenv("TESSERACT_SMALL_LETTERS", round % 3 == 0 ? "0" : round % 3 == 1 ? "1" : "2", 1);
        Book b;
        std::vector<Site> fresh;
        b.list(fresh, below(4), b.scaffolds.size());
        oneplace::Review v;
        oneplace::renew(zones(b), fresh, b.uncertain, v, below(2));
        h.number(v.sites);
        h.number(v.masked);
        h.number(v.open);
        h.rows(b.uncertain);
    }
    ::unsetenv("TESSERACT_SMALL_LETTERS");
    return h.h;
}

uint64_t namingGenomes() {                                    // certainty::addGenomeLetters()
    Sum h;
    for (int round = 0; round < 12000; ++round) {
        Book b;
        Book::order(b.uncertain);                             // it asks for a list in order; a place may stand there twice
        std::vector<certainty::GenomeLetter> add;
        for (size_t n = below(30); n > 0; --n) {
            certainty::GenomeLetter l;
            l.record = below(b.scaffolds.size() + 1);
            l.position = below(4) ? below(40) : 0;
            if (below(3) == 0 && !b.uncertain.empty()) { const Site& s = b.uncertain[below(b.uncertain.size())]; l.record = s.record; l.position = s.position; }
            l.written = "ACGT"[below(4)];
            l.best = "ACGTN"[below(5)];
            l.other = "ACGT"[below(4)];
            l.wrong = 0.125 * static_cast<double>(below(9));
            l.reads = static_cast<uint32_t>(below(9));
            l.otherReads = static_cast<uint32_t>(below(9));
            add.push_back(l);
        }
        const certainty::GenomeLetters n = certainty::addGenomeLetters(b.uncertain, add, 0.2, 0.6);
        h.number(n.capital);
        h.number(n.low);
        h.number(n.open);
        h.rows(b.uncertain);
    }
    return h.h;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    if (!std::freopen("/dev/null", "w", stderr)) return 1;      // what the functions say of every round
    struct Test { const char* name; uint64_t (*run)(); uint64_t then; };
    const Test kThen[] = {
        {"joins written (one_place.cpp: apply)", joining, 0x814a4e0bb2257e7cull},
        {"contigs parted (mosaic_open.cpp: part)", parting, 0x6a4537f5de27abe4ull},
        {"letters answered (one_place.cpp: answered)", answering, 0x0ec4a3b0bb92ecadull},
        {"zones judged anew (one_place.cpp: renew)", renewing, 0x71404900b7b84947ull},
        {"letters of two genomes (base_certainty.cpp: addGenomeLetters)", namingGenomes, 0x212a75daa438dc06ull},
    };
    int failures = 0;
    for (const Test& t : kThen) {
        g.seed(4711);
        const uint64_t now = t.run();
        const bool same = now == t.then;
        failures += !same;
        std::printf("%s %s: 0x%016llxull\n", same ? "ok  " : "FAIL", t.name, static_cast<unsigned long long>(now));
    }
    std::printf("%s\n", failures ? "FAILED" : "ALL PASSED");
    return failures ? 1 : 0;
}
