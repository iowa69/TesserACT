// The list of the letters in doubt of a large metagenome has tens of millions of rows. The steps behind the first judgement change it where it
// stands, lay it away packed while they need the room, and ask a judgement only for the rows that they look at. Each of these has to give what the
// plain way gives, which is written out here.
#include "base_certainty.h"
#include "one_place.h"
#include "records_copy.h"
#include "steady_draws.h"
#include "test_env.h"
#include "texts_away.h"
#include "util.h"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <new>
#include <random>
#include <string>
#include <tuple>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
#include <zlib.h>

// Every piece of memory taken with `new` is counted; its size stands in front of it.
static std::atomic<long long> live{0}, most{0};
static std::atomic<std::size_t> largest{SIZE_MAX};        // a piece above this is refused, as by a system that has no more
static void* take(std::size_t n) {
    if (n > largest) throw std::bad_alloc();
    auto* p = static_cast<char*>(std::malloc(n + 16));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const long long now = live += static_cast<long long>(n);
    for (long long m = most; now > m && !most.compare_exchange_weak(m, now);) {}
    return p + 16;
}
static void give(void* p) noexcept {
    if (!p) return;
    char* q = static_cast<char*>(p) - 16;
    live -= static_cast<long long>(*reinterpret_cast<std::size_t*>(q));
    std::free(q);
}
void* operator new(std::size_t n) { return take(n); }
void* operator new[](std::size_t n) { return take(n); }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }

using namespace ts;
using certainty::Action;
using certainty::Site;

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}

std::mt19937 g(4711);
size_t below(size_t n) { return g() % n; }

bool same(const std::vector<Site>& a, const std::vector<Site>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        const Site &x = a[i], &y = b[i];
        const auto all = [](const Site& s) {
            return std::make_tuple(s.record, s.position, s.wrong, s.fragments, s.forWritten, s.forBest, s.agree, s.chance, s.readOdds, s.geneOdds, s.written, s.best, s.action);
        };
        const auto marks = [](const Site& s) { return std::make_tuple(s.others, s.placeholder, s.closed, s.kept, s.offReads, s.otherGenome, s.bothReal, s.single, s.oneMolecule, s.weak); };
        if (all(x) != all(y) || marks(x) != marks(y)) return false;
    }
    return true;
}

Site any(size_t record, size_t position) {
    Site s;
    s.record = static_cast<uint32_t>(record);
    s.position = static_cast<uint32_t>(position);
    s.written = "ACGT"[below(4)];
    s.best = "ACGTN"[below(5)];
    s.action = std::vector<Action>{Action::Mask, Action::Doubt, Action::Unseen, Action::Mixed}[below(4)];
    s.fragments = static_cast<uint32_t>(below(3));
    s.forWritten = static_cast<uint32_t>(below(2));
    s.wrong = below(5) ? 0.01 * static_cast<double>(below(4)) : 1.0 / static_cast<double>(1 + below(100000));
    s.chance[below(4)] = 0.25f;
    s.placeholder = below(9) == 0;
    s.closed = below(11) == 0;
    s.offReads = below(13) == 0;
    s.single = below(3) == 0;
    return s;
}

std::vector<Site> list(size_t records, size_t length, size_t oneOf) {
    std::vector<Site> all;
    for (size_t r = 0; r < records; ++r) for (size_t p = 0; p < length; ++p) if (below(oneOf) == 0) all.push_back(any(r, p));
    return all;
}

bool sooner(const Site& a, const Site& b) { return std::tie(a.record, a.position) < std::tie(b.record, b.position); }
bool onePlace(const Site& a, const Site& b) { return a.record == b.record && a.position == b.position; }

// oneplace::renew() as it was: every row of the assembly goes through a map
void renewPlain(const oneplace::Zones& zones, const std::vector<Site>& fresh, std::vector<Site>& uncertain, oneplace::Review& v, bool ask) {
    auto inZone = [&](const Site& y) {
        const auto z = zones.find(y.record);
        if (z != zones.end()) for (const oneplace::Zone& q : z->second) if (y.position >= q.from && y.position < q.to) return true;
        return false;
    };
    const bool held = certainty::smallLetters() == 2;
    const auto nobodys = [](Site& y, const Site& before) {
        const bool unseen = y.action == Action::Unseen;
        if (unseen) y.wrong = before.wrong;
        y.offReads = before.offReads;
        y.placeholder = before.placeholder || (unseen && before.offReads);
    };
    const auto marked = [](const Site& y) { return y.action == Action::Mask || y.action == Action::Doubt || y.action == Action::Unseen; };
    std::map<std::pair<size_t, size_t>, Site> now, own;
    for (const Site& y : uncertain) {
        if (!inZone(y)) { now[{y.record, y.position}] = y; continue; }
        if (y.best == 'N' || y.placeholder) (ask || (held && y.placeholder) ? own : now)[{y.record, y.position}] = y;
        else if (y.closed) now[{y.record, y.position}] = y;
    }
    for (Site y : fresh) {
        if (!inZone(y)) continue;
        const auto old = now.find({y.record, y.position});
        if (old != now.end() && !old->second.closed) {
            if (!marked(y)) continue;
            nobodys(y, old->second);
            y.action = Action::Mask;
        }
        if (const auto open = own.find({y.record, y.position}); open != own.end() && (certainty::inDoubt(y) || (open->second.placeholder && y.forWritten == 0))) {
            nobodys(y, open->second);
            y.action = Action::Mask;
            ++v.open;
        }
        now[{y.record, y.position}] = y;
        ++v.sites;
        v.masked += y.action == Action::Mask && certainty::inDoubt(y);
    }
    v.asked += own.size();
    uncertain.clear();
    for (const auto& y : now) uncertain.push_back(y.second);
}

void packing() {
    for (const size_t oneOf : {1, 3, 200}) {
        const std::vector<Site> all = list(7, 3000, oneOf);
        const certainty::PackedSites packed(all);
        const std::vector<Site> again = packed.sites(5);
        expect(packed.size() == all.size() && same(all, again) && again.capacity() >= all.size() + 5, "packed and unpacked: the same rows");
    }
    expect(certainty::PackedSites(std::vector<Site>()).sites().empty(), "an empty list");
    // rows as a thin metagenome has them: neighbours differ in the place alone
    std::vector<Site> thin;
    for (size_t p = 0; p < 200000; ++p) { static Site s; if (p % 60 == 0) s = any(0, 0); s.record = static_cast<uint32_t>(p / 5000); s.position = static_cast<uint32_t>(p % 5000); thin.push_back(s); }
    const certainty::PackedSites packed(thin);
    expect(same(thin, packed.sites()), "rows of a thin sample");
    expect(packed.bytes() < 12 * thin.size(), "a packed row takes " + std::to_string(static_cast<double>(packed.bytes()) / static_cast<double>(thin.size())) + " bytes");
    std::vector<Site> work = thin;
    {
        certainty::SitesAway away(&work);
        expect(work.size() == thin.size(), "a short list stays where it is");
    }
    certainty::packSitesFrom(100);
    {
        certainty::SitesAway away(&work);
        expect(work.capacity() == 0, "a long list is laid away");
        expect(away.back() && same(work, thin), "and comes back");
    }
    { const certainty::SitesAway away(&work), none(nullptr); }
    expect(same(work, thin), "also at the end of the step");
    certainty::packSitesFrom(0);
}

// The bytes of a row that no member has: they must not hang on what the memory held before, or equal rows count as different ones.
void bytesOfARow() {
    alignas(Site) unsigned char one[sizeof(Site)], two[sizeof(Site)];
    std::memset(one, 0x00, sizeof(one));
    std::memset(two, 0xFF, sizeof(two));
    ::new (one) Site();
    ::new (two) Site();
    expect(std::memcmp(one, two, sizeof(Site)) == 0, "two new rows are the same, byte by byte");
}

// No memory to take a list back, where a destructor needs it: the program ends with a sentence and a number, not by std::terminate, and never without the list.
void noMemoryToGiveBack() {
    const auto apart = [](const std::function<void()>& what, std::string& said) {
        int tube[2];
        if (::pipe(tube) != 0) return -1;
        std::fflush(stdout);
        const pid_t child = ::fork();
        if (child == 0) {
            ::dup2(tube[1], 2);
            ::close(tube[0]);
            certainty::packSitesFrom(100);
            what();
            std::_Exit(0);
        }
        ::close(tube[1]);
        char b[4096];
        for (ssize_t n; (n = ::read(tube[0], b, sizeof(b))) > 0;) said.append(b, static_cast<size_t>(n));
        ::close(tube[0]);
        int how = 0;
        ::waitpid(child, &how, 0);
        return how;
    };
    const auto ended = [](int how, const std::string& said) { return WIFEXITED(how) && WEXITSTATUS(how) == 1 && said.find("error: not enough memory") != std::string::npos; };
    std::vector<Site> work = list(7, 3000, 3);
    std::string away, copy, enough, named;
    const int a = apart([&] { const certainty::SitesAway out(&work); largest = 1u << 16; }, away);
    expect(ended(a, away), "a list that was laid away: " + away);
    std::vector<std::string> texts(4, std::string(100000, 'G'));
    std::string letters;
    const int t = apart([&] { packTextsFrom(1000); const TextsAway out(textsOf(texts)); if (out.away()) largest = 1u << 16; }, letters);
    expect(ended(t, letters), "letters that were laid away: " + letters);
    const int b = apart([&] {
        std::vector<EmitPiece> pieces;
        std::vector<std::string> scaffolds, tags, judged;
        std::vector<double> covs;
        std::vector<GfaPath> paths;
        std::vector<size_t> blocks;
        std::vector<int> phases;
        oneplace::Records r;
        r.pieces = &pieces; r.scaffolds = &scaffolds; r.tags = &tags; r.judged = &judged; r.covs = &covs; r.paths = &paths; r.blocks = &blocks; r.phases = &phases;
        r.uncertain = &work;
        const RecordsCopy c(r);
        largest = 1u << 16;
    }, copy);
    expect(ended(b, copy), "the list of the records behind a copy: " + copy);
    const int n = apart([&] { util::saved("results/contigs.first_layer.fasta"); const certainty::SitesAway out(&work); largest = 1u << 16; }, named);
    expect(ended(n, named) && named.find("are in results/contigs.first_layer.fasta") != std::string::npos && away.find("No contigs have been written yet") != std::string::npos, "it says where the contigs are: " + named);
    const int c = apart([&] { { const certainty::SitesAway out(&work); } std::_Exit(work.empty() ? 3 : 0); }, enough);
    expect(WIFEXITED(c) && WEXITSTATUS(c) == 0 && enough.empty(), "with memory: nothing is said");
}

// The same with a step that asks: it hears that there is no room, gives up what it has made, and the list comes back. Nothing ends, and nothing is lost.
void leavingAStepOut() {
    certainty::packSitesFrom(100);
    const std::vector<Site> had = list(7, 3000, 3);
    std::vector<Site> work = had;
    {
        certainty::SitesAway away(&work);
        largest = 1u << 16;
        const bool first = away.back(), second = away.back();
        largest = SIZE_MAX;
        expect(!first && !second && work.empty(), "no room for the list: the step hears it, as often as it asks");
        expect(away.back() && same(work, had), "with room it is as it was");
        expect(away.back() && same(work, had), "once more changes nothing");
    }
    {
        largest = 1u << 12;                                   // not even the packed form can be made
        certainty::SitesAway away(&work);
        largest = SIZE_MAX;
        expect(same(work, had), "no room to lay it away: it stays where it is");
    }
    expect(same(work, had), "... also behind that");
    bool thrown = false;
    std::vector<Site> ofCopy = had;
    try {
        certainty::SitesAway away(&work), its(&ofCopy, true);
        throw std::bad_alloc();
    } catch (const std::bad_alloc&) { thrown = true; }
    expect(thrown && same(work, had) && ofCopy.empty(), "something is thrown: the list of the records comes back, that of a copy goes with the copy");
    certainty::SitesAway late;
    late.lay(&work);
    expect(work.empty() && late.back() && same(work, had), "laid away later than made");
    certainty::packSitesFrom(0);
}

void adding() {
    bool fine = true;
    for (int round = 0; round < 300; ++round) {
        certainty::packSitesFrom(round % 2 ? 1 : 0);
        std::vector<Site> all = list(1 + below(4), 60, 1 + below(5)), more = list(5, 60, 1 + below(40));
        if (below(2)) more.insert(more.end(), more.begin(), more.end());      // a place twice
        for (size_t i = more.size(); i > 1; --i) std::swap(more[i - 1], more[below(i)]);
        if (below(2)) all.shrink_to_fit(); else all.reserve(all.size() + below(300));
        std::vector<Site> plain = all;
        plain.insert(plain.end(), more.begin(), more.end());
        std::stable_sort(plain.begin(), plain.end(), sooner);
        plain.erase(std::unique(plain.begin(), plain.end(), onePlace), plain.end());
        certainty::addSites(all, more);
        fine = fine && same(all, plain);
    }
    certainty::packSitesFrom(0);
    expect(fine, "rows added to a list stand where a sort of all would put them, and the first of two at one place stays");
    std::vector<Site> mixed = list(4, 500, 2);
    for (size_t i = mixed.size(); i > 1; --i) std::swap(mixed[i - 1], mixed[below(i)]);
    std::vector<Site> plain = mixed;
    std::stable_sort(plain.begin(), plain.end(), sooner);
    certainty::sortSites(mixed);
    expect(same(mixed, plain), "sortSites() sorts");
}

void renewing() {
    for (const char* small : {"0", "1", "2"}) {
        ::setenv("TESSERACT_SMALL_LETTERS", small, 1);
        bool fine = true;
        for (int round = 0; round < 400; ++round) {
            certainty::packSitesFrom(round % 2 ? 1 : 0);
            std::vector<Site> all = list(6, 80, 1 + below(6)), fresh = list(6, 80, 1 + below(6));
            if (round % 5 == 0) for (size_t i = all.size(); i > 1; --i) std::swap(all[i - 1], all[below(i)]);
            if (round % 7 == 0 && !all.empty()) for (int i = 0; i < 5; ++i) { const Site s = all[below(all.size())]; all.push_back(any(s.record, s.position)); }
            oneplace::Zones zones;
            for (size_t n = below(5); n > 0; --n) { const size_t from = below(80); zones[below(6)].push_back({from, from + below(30)}); }
            std::vector<Site> plain = all;
            oneplace::Review a, b;
            const bool ask = below(2);
            renewPlain(zones, fresh, plain, a, ask);
            oneplace::renew(zones, fresh, all, b, ask);
            fine = fine && same(all, plain) && a.sites == b.sites && a.masked == b.masked && a.asked == b.asked && a.open == b.open;
        }
        expect(fine, std::string("renew() changes its zones and leaves the rest, small letters ") + small);
    }
    certainty::packSitesFrom(0);
}

// A copy of the records that is not taken leaves the list where it was; one that is taken hands over its own.
void copying() {
    for (const size_t from : {size_t{1}, size_t{0}}) {
        certainty::packSitesFrom(from);
        std::vector<EmitPiece> pieces;
        std::vector<std::string> scaffolds, tags, judged;
        std::vector<double> covs;
        std::vector<GfaPath> paths;
        std::vector<size_t> blocks;
        std::vector<int> phases;
        const std::vector<Site> had = list(3, 100, 2), other = list(3, 100, 3);
        std::vector<Site> uncertain = had;
        oneplace::Records r;
        r.pieces = &pieces; r.scaffolds = &scaffolds; r.tags = &tags; r.judged = &judged; r.covs = &covs; r.paths = &paths; r.blocks = &blocks; r.phases = &phases;
        r.uncertain = &uncertain;
        {
            RecordsCopy copy(r);
            expect(same(copy.uncertain, had), "the copy has the list");
            {
                RecordsCopy inner(copy.rec);                  // the late steps have a copy, and one of them makes its own
                inner.uncertain.clear();
            }
            expect(same(copy.uncertain, had), "a copy of a copy gives it back");
            copy.uncertain = other;
        }
        expect(same(uncertain, had), "a copy that is not taken changes nothing");
        {
            RecordsCopy copy(r);
            copy.uncertain = other;
            copy.moveTo(r);
        }
        expect(same(uncertain, other), "a copy that is taken hands over its list");
    }
    certainty::packSitesFrom(0);
}

// Letters of records that nobody reads: two bits for each, and back as they were, small ones, N, texts without a letter and all lengths around a word of 32.
void packingLetters() {
    std::vector<std::string> texts;
    for (size_t n = 0; n < 140; ++n) {
        std::string s;
        while (s.size() < n) {
            const size_t what = below(12), run = 1 + below(what == 0 ? 40 : 6);
            s += what == 0 ? std::string(run, 'N') : what == 1 ? std::string(run, "acgtn"[below(5)]) : what == 2 ? std::string(1, "RYKM*"[below(5)]) : std::string(run, "ACGT"[below(4)]);
        }
        s.resize(n);
        texts.push_back(s);
    }
    const PackedTexts packed(texts);
    expect(packed.size() == texts.size() && packed.all() == texts, "every text comes back as it was");
    std::vector<std::string> plain(20);
    for (std::string& s : plain) for (int i = 0; i < 50000; ++i) s += "ACGT"[below(4)];
    plain[3].replace(1000, 30000, 30000, 'N');
    const size_t took = PackedTexts(plain).bytes();
    expect(took < 1000000 * 0.26, "a letter takes two bits: " + std::to_string(took) + " bytes for a million");
    const std::vector<std::string> had = plain;
    packTextsFrom(1000001);
    { const TextsAway away(textsOf(plain)); expect(!away.away() && plain == had, "few letters stay where they are"); }
    packTextsFrom(1000000);
    ::setenv("TESSERACT_LEAN", "0", 1);
    { const TextsAway away(textsOf(plain)); expect(!away.away() && plain == had, "and so do those of one genome"); }
    ::setenv("TESSERACT_LEAN", "1", 1);
    {
        const long long before = live;
        TextsAway away(textsOf(plain));
        expect(away.away() && plain[0].empty() && live < before - 700000, "many are laid away: " + std::to_string(before - live) + " bytes fewer");
        away.back();
        expect(!away.away() && plain == had, "back() brings them");
        away.lay(textsOf(plain));
        away.lay(textsOf(plain));
    }
    expect(plain == had, "the end brings them, also where they were laid away twice");
    {
        largest = 200000;
        const TextsAway away(textsOf(plain));
        expect(!away.away() && plain == had, "without memory for the packed form they stay");
        largest = SIZE_MAX;
    }
    packTextsFrom(0);
}

// The records behind a copy: their letters are packed as long as the copy lives. Before, a late step that works on a copy of a copy held them three times.
void copyingLetters() {
    std::vector<std::string> scaffolds(30), tags(30), judged;
    for (std::string& s : scaffolds) for (int i = 0; i < 20000; ++i) s += below(3000) ? "ACGT"[below(4)] : 'N';
    judged = scaffolds;
    for (std::string& s : judged) s[7] = 'A';
    std::vector<EmitPiece> pieces(30);
    for (size_t i = 0; i < 30; ++i) { pieces[i].seq = scaffolds[i].substr(3, 19000); pieces[i].cutFrontSeq = "ACG"; pieces[i].tag = "_unk"; pieces[i].scaffold = i; }
    std::vector<double> covs(30, 1.5);
    std::vector<GfaPath> paths(30);
    std::vector<size_t> blocks(30, 1);
    std::vector<int> phases(30, 0);
    std::vector<Site> uncertain = list(30, 10, 2);
    oneplace::Records r;
    r.pieces = &pieces; r.scaffolds = &scaffolds; r.tags = &tags; r.judged = &judged; r.covs = &covs; r.paths = &paths; r.blocks = &blocks; r.phases = &phases;
    r.uncertain = &uncertain;
    const auto had = std::make_tuple(scaffolds, judged, uncertain.size());
    std::vector<std::string> seqs;
    for (const EmitPiece& p : pieces) seqs.push_back(p.seq);
    const auto asBefore = [&] {
        bool good = std::make_tuple(scaffolds, judged, uncertain.size()) == had;
        for (size_t i = 0; i < 30; ++i) good = good && pieces[i].seq == seqs[i] && pieces[i].cutFrontSeq == "ACG" && pieces[i].tag == "_unk";
        return good;
    };
    const double letters = 30 * (20000.0 + 20000 + 19000);
    for (const size_t from : {size_t{0}, size_t{1}}) {
        packTextsFrom(from);
        const long long before = live;
        {
            RecordsCopy copy(r);
            RecordsCopy inner(copy.rec);
            const double more = static_cast<double>(live - before) / letters;
            expect(from ? more < 0.65 : more > 1.9, "a copy of a copy: " + std::to_string(more) + " bytes more for each letter, " + (from ? "packed" : "as it was"));
            expect(inner.scaffolds == std::get<0>(had) && inner.judged == std::get<1>(had) && inner.pieces[4].seq == seqs[4], "the inner one has all letters");
            inner.scaffolds[2] = "A";
        }
        expect(asBefore(), "copies that are not taken change nothing");
        {
            RecordsCopy copy(r);
            copy.scaffolds[2] = "ACGT";
            copy.moveTo(r);
        }
        expect(scaffolds[2] == "ACGT" && judged == std::get<1>(had) && pieces[5].seq == seqs[5], "a copy that is taken hands over its letters");
        scaffolds = std::get<0>(had);
    }
    packTextsFrom(0);
}

// `only`: the same judgement of all letters, and the rows of some places.
void askingForSome() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/long_lists_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string path = dir + "/1.fq.gz";
    draws::uniform_real_distribution<double> u(0, 1);
    std::vector<std::string> genomes(12);
    for (auto& s : genomes) for (int i = 0; i < 20000; ++i) s += "ACGT"[below(4)];
    gzFile f = gzopen(path.c_str(), "wb1");
    for (int i = 0; i < 4000; ++i) {
        const size_t c = below(genomes.size()), from = below(genomes[c].size() - 150);
        std::string seq = genomes[c].substr(from, 150), qual(150, 'F');
        for (size_t j = 0; j < 150; ++j) {
            if (u(g) < 0.03) qual[j] = '/';
            if (u(g) < (qual[j] == '/' ? 0.1 : 1e-3)) seq[j] = "ACGT"[below(4)];
        }
        gzprintf(f, "@t%d\n%s\n+\n%s\n", i, seq.c_str(), qual.c_str());
    }
    gzclose(f);
    const std::vector<certainty::Library> library(1, certainty::Library{path, "", false});
    std::vector<Site> known;                                              // letters that somebody chose, among others
    for (size_t c = 0; c < genomes.size(); ++c) for (size_t p = 5000; p < 5400; ++p) { Site s = any(c, p); s.written = genomes[c][p]; known.push_back(s); }
    std::vector<certainty::Stretch> some = {{0, 5100, 5600}, {3, 0, 40}, {3, 30, 90}, {5, 19990, 30000}, {11, 7000, 7001}, {99, 0, 5}};
    for (const char* thin : {"0", "1"}) {
        for (const char* name : {"TESSERACT_THIN_LETTERS", "TESSERACT_BEST_LETTER", "TESSERACT_LETTER_TRUST"}) ::setenv(name, thin, 1);
        ::setenv("TESSERACT_LONE_JUDGED", "1", 1);
        ::setenv("TESSERACT_SMALL_LETTERS", thin[0] == '1' ? "2" : "1", 1);
        std::vector<Site> all, wanted, none, wide;
        const auto judged = [&](std::vector<Site>& sites, const std::vector<Site>& guessed, const std::vector<certainty::Stretch>* only, size_t room = 0) {
            certainty::holdCalls(room);
            const long long before = live;
            most = before;
            const certainty::Stats st = certainty::run(genomes, library, 3, 1, sites, nullptr, nullptr, nullptr, &guessed, false, only);
            certainty::holdCalls(0);
            return std::make_pair(st, most - before);
        };
        const auto full = judged(all, known, nullptr), part = judged(wanted, certainty::guessedPlaces(known), &some), turns = judged(none, known, &some, size_t{1} << 14);
        const std::vector<certainty::Stretch> nothing;
        expect(full.first.idle.empty() && full.first.judged > 1000 && all.size() > 1000, "a thin sample has letters in doubt");
        std::vector<Site> plain;
        for (const Site& s : all) if (std::any_of(some.begin(), some.end(), [&](const certainty::Stretch& x) { return s.record == x.record && s.position >= x.from && s.position < x.to; })) plain.push_back(s);
        expect(!plain.empty() && plain.size() < all.size() / 4 && same(wanted, plain), std::string("the rows of the places that are asked for, and no others; thin letters ") + thin);
        expect(turns.first.turns > 1 && same(none, plain), "in several turns too");
        expect(full.first.lone == part.first.lone && full.first.lone == turns.first.lone && full.first.loneWrong == part.first.loneWrong && full.first.loneColumns == part.first.loneColumns && full.first.contestedWrong == part.first.contestedWrong &&
               full.first.judged == part.first.judged, "what the judgement learns from all letters stays");
        if (thin[0] == '1') expect(full.first.lone > 0, "and it has learned how often a letter of one read is wrong");
        judged(wide, known, &nothing);
        expect(wide.empty(), "no place asked for: no row");
        std::printf("  thin letters %s: %zu rows of %zu, at most %lld bytes instead of %lld\n", thin, wanted.size(), all.size(), part.second, full.second);
        if (thin[0] == '1') expect(part.second < full.second, "and less is held");
    }
    std::remove(path.c_str());
    ::rmdir(dir.c_str());
}

// A long list is changed where it stands: at no time are there two of them.
void holding() {
    certainty::packSitesFrom(1000);
    std::vector<Site> all;
    for (size_t p = 0; p < 300000; ++p) { static Site s; if (p % 50 == 0) s = any(0, 0); s.record = static_cast<uint32_t>(p / 3000); s.position = static_cast<uint32_t>(p % 3000 * 2); all.push_back(s); }
    all.shrink_to_fit();
    std::vector<Site> more;
    for (size_t r = 0; r < 100; ++r) more.push_back(any(r, 2 * below(3000) + 1));
    const auto one = static_cast<long long>(all.size() * sizeof(Site));
    long long before = live;
    most = before;
    certainty::addSites(all, more);
    expect(all.size() == 300100 && most - before < one / 3, "rows added: " + std::to_string(most - before) + " bytes beside a list of " + std::to_string(one));
    ::setenv("TESSERACT_SMALL_LETTERS", "2", 1);
    oneplace::Review v;
    before = live;
    most = before;
    oneplace::renew({{5, {{100, 900}}}}, more, all, v, true);
    expect(most - before < one / 3, "zones renewed: " + std::to_string(most - before) + " bytes beside it");
    certainty::packSitesFrom(0);
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    ::setenv("TESSERACT_LEAN", "1", 1);           // long lists are laid away: --meta only
    packing();
    bytesOfARow();
    noMemoryToGiveBack();
    leavingAStepOut();
    adding();
    renewing();
    copying();
    packingLetters();
    copyingLetters();
    askingForSome();
    holding();
    std::printf("%s: %d checks, %d failures\n", failures ? "FAILED" : "ALL PASSED", checks, failures);
    return failures ? 1 : 0;
}
