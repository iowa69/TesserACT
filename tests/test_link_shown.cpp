// TESSERACT_LINK_SHOWN (carry_gate.h, link_shown.h, link_odds.h): a link of the first graph that no read shows is held back in the ladder, and
// with 3 given back when the reads past the shared letters speak for it. The truth is drawn.
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "carry_gate.h"
#include "counter.h"
#include "graph.h"
#include "kmer.h"
#include "link_odds.h"
#include "link_shown.h"
#include "mate_words.h"
#include "seqio.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
std::mt19937 rng(23);
std::string drawn(size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; }
std::string turned(const std::string& s) { return reverseComplement(s); }
char other(char c) { return "CGTA"[std::string("ACGT").find(c)]; }

std::string folder;
using Pairs = std::vector<std::pair<std::string, std::string>>;
SequenceStore load(const Pairs& pairs) {               // both as sequenced
    std::ofstream a(folder + "/1.fq"), b(folder + "/2.fq");
    for (size_t i = 0; i < pairs.size(); ++i) {
        a << "@p" << i << "/1\n" << pairs[i].first << "\n+\n" << std::string(pairs[i].first.size(), 'F') << "\n";
        b << "@p" << i << "/2\n" << pairs[i].second << "\n+\n" << std::string(pairs[i].second.size(), 'F') << "\n";
    }
    a.close();
    b.close();
    Library lib;
    lib.r1 = folder + "/1.fq";
    lib.r2 = folder + "/2.fq";
    SequenceStore s;
    QualityTrim off;
    off.enabled = false;
    s.setQualityTrim(off);
    std::string why;
    if (!s.load({lib}, 2, why)) { std::printf("  FAIL  load: %s\n", why.c_str()); std::exit(1); }
    return s;
}
std::pair<std::string, std::string> cut(const std::string& fragment, size_t L) { return {fragment.substr(0, L), turned(fragment).substr(0, L)}; }

constexpr int kFirst = 21, kStep = 33;
constexpr uint32_t kWeight = 4;
uint32_t cutoff = 1;                     // as with --meta: words that one read shows are in the table
struct Outcome { CarryGateStats s; KmerTable solid; UnitigGraph g; size_t before = 0; };
Outcome gate(const SequenceStore& reads, const std::vector<std::string>& carry, int k, int linkMode, const MateWords& mates, int threads = 1, const CarryJudge& judge = nullptr, const LinkQuestion* odds = nullptr) {
    Outcome o;
    KmerCounter c(k, 2);
    c.count(reads, carry, kWeight);
    c.extractSolid(cutoff, o.solid);
    o.before = o.solid.size();
    LinkQuestion link;
    if (linkMode) {
        link.first = kFirst;
        link.act = links::acts(linkMode);
        if (odds) { link.weigh = odds->weigh; link.fork = odds->fork; link.settled = odds->settled; }
        link.shown = [&](const std::vector<Kmer>& words, int length) { return links::shown(reads, mates, words, length, threads); };
    }
    o.s = gateCarryOnlyJunctions(carry, o.solid, k, kWeight, cutoff, 1, judge, threads, link);
    o.g = UnitigGraph::build(o.solid, k, 1);
    o.g.compact();
    return o;
}
bool spells(const UnitigGraph& g, const std::string& q) {
    const std::string r = turned(q);
    for (const Unitig& u : g.nodes) if (!u.deleted && (u.seq.find(q) != std::string::npos || u.seq.find(r) != std::string::npos)) return true;
    return false;
}
const SharedLetters& at(const Outcome& o, size_t letters) { static const SharedLetters none; return letters < o.s.shared.size() ? o.s.shared[letters] : none; }

// Reads of a thin genome: two over every letter of [from, to), none beyond.
void thin(Pairs& p, const std::string& s, size_t from, size_t to) {
    std::vector<std::string> r;
    for (size_t x = from; x + 100 <= to; x += 40) r.push_back(s.substr(x, 100));
    r.push_back(s.substr(from, 100));
    r.push_back(s.substr(to - 100, 100));
    r.push_back(s.substr(to - 100, 100));
    for (const std::string& x : r) p.push_back({x, turned(x)});    // the mate shows the same letters: nothing new
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    ::setenv("TESSERACT_LADDER_LEARN", "1", 1);      // as with --meta: the store keeps the qualities
    testenv::Scratch where("tesseract-link-shown");
    folder = mkdtemp(where);

    // Two genomes that share 20 letters at 300, and nothing else.
    std::string A = drawn(620), B = drawn(620);
    const std::string W = drawn(20);
    A.replace(300, 20, W);
    B.replace(300, 20, W);
    if (A[299] == B[299]) B[299] = other(B[299]);
    if (A[320] == B[320]) B[320] = other(B[320]);
    const std::string wrong = A.substr(0, 320) + B.substr(320), across = wrong.substr(299, 22);
    const MateWords nobody{};

    std::printf("a wrong link on 20 letters, no read across\n");
    {
        Pairs p;
        thin(p, A, 0, 320);
        thin(p, B, 300, 620);
        const std::string once = A.substr(270, 100);                // a single read of A goes on otherwise: too few for a competitor
        p.push_back({once, "N"});
        const SequenceStore reads = load(p);
        const Outcome off = gate(reads, {wrong}, kStep, 0, nobody), on = gate(reads, {wrong}, kStep, 1, nobody), log = gate(reads, {wrong}, kStep, 2, nobody);
        check(off.s.runs == 1 && off.s.runsNoCompetitor == 1 && off.s.kmersWithheld == 0 && off.s.shared.empty() && spells(off.g, across), "switch 0: it stays, as before, for want of a competitor");
        check(on.s.runsUnshown == 1 && on.s.kmersWithheld == 12 && !spells(on.g, across), "switch 1: held back, " + std::to_string(on.s.kmersWithheld) + " words");
        check(at(on, 20).runs == 1 && at(on, 20).rival == 0 && at(on, 20).oneRead == 1 && at(on, 20).heldUnshown == 1, "counted under 20 letters, with the one read that goes on otherwise");
        cutoff = 2;
        const Outcome two = gate(reads, {wrong}, kStep, 1, nobody);
        cutoff = 1;
        check(two.s.kmersWithheld == 12 && !spells(two.g, across) && at(two, 20).oneRead == 0, "held back at a cutoff of 2 as well; there the table does not know the one read");
        check(spells(on.g, A.substr(250, 70)) && spells(on.g, B.substr(300, 70)), "both ends keep the shared letters");
        check(on.solid.size() + 12 == on.before, "no other word leaves the table");
        check(log.s.runsUnshown == 1 && log.s.kmersWithheld == 0 && log.solid.size() == log.before && at(log, 20).heldUnshown == 0 && spells(log.g, across), "switch 2: counted, nothing changed");
        const Outcome four = gate(reads, {wrong}, kStep, 1, nobody, 4);
        check(four.solid.size() == on.solid.size() && four.s.runsUnshown == 1, "one thread and four say the same");
        // The same stretch, asked again at a later step: longer, and as little shown.
        const Outcome later = gate(reads, {wrong}, 55, 1, nobody);
        check(at(later, 20).heldUnshown == 1 && !spells(later.g, across), "and again at k = 55, if it is still carried there");
    }

    std::printf("a right link on 20 letters that one read shows, too short for a word of 33\n");
    {
        Pairs p;
        thin(p, A, 0, 320);
        thin(p, A, 300, 620);
        const Outcome none = gate(load(p), {A}, kStep, 1, nobody);
        check(none.s.runsUnshown == 1 && none.s.kmersWithheld == 12, "without that read nobody shows it: held back, and counted");
        check(spells(none.g, A.substr(250, 70)) && spells(none.g, A.substr(300, 70)), "... no letter of it is lost");
        p.push_back({A.substr(296, 28), "N"});
        const Outcome one = gate(load(p), {A}, kStep, 1, nobody);
        check(one.s.runs == 1 && at(one, 20).backByRead == 1 && one.s.kmersWithheld == 0 && spells(one.g, A.substr(290, 40)), "with it the link stays");
        p.back().first = A.substr(296, 24);                          // ends with the shared letters: shows one side only
        const Outcome side = gate(load(p), {A}, kStep, 1, nobody);
        check(side.s.runsUnshown == 1, "a read that shows one side only is no witness");
    }

    std::printf("a right link at a thin place, shown by two mates that overlap there\n");
    {
        const std::string genome = drawn(150000);
        draws::normal_distribution<> size(190, 18);
        Pairs p;
        for (int i = 0; i < 6000; ++i) {
            const size_t f = static_cast<size_t>(std::max(110, static_cast<int>(size(rng))));
            const std::string t = genome.substr(rng() % (genome.size() - f), f);
            p.push_back(cut(rng() % 2 ? t : turned(t), 100));
        }
        thin(p, A, 0, 320);
        thin(p, A, 300, 620);
        const SequenceStore before = load(p);
        MateWords m;
        m.find(before, 2);
        check(m.any() && gate(before, {A}, kStep, 1, m).s.runsUnshown == 1, "the other pairs say nothing about it");
        p.push_back(cut(A.substr(220, 180), 100));                    // 220 to 320 and 300 to 400: 20 letters in common
        const SequenceStore reads = load(p);
        MateWords mates;
        mates.find(reads, 2);
        check(mates.lengthOf(p.size() - 1) == 180, "the learned lengths prove the overlap of the two");
        const Outcome o = gate(reads, {A}, kStep, 1, mates);
        check(at(o, 20).backByMates == 1 && o.s.runsUnshown == 0 && o.s.kmersWithheld == 0 && spells(o.g, A.substr(290, 40)), "the link stays");
        // The same pairs beside the wrong contig: their molecule is one of A, and does not show the way to B.
        thin(p, B, 300, 620);
        const SequenceStore both = load(p);
        MateWords again;
        again.find(both, 2);
        const Outcome w = gate(both, {wrong}, kStep, 1, again);
        check(at(w, 20).runs == 1 && at(w, 20).backByMates == 0 && !spells(w.g, across), "a molecule of A is no witness for a link from A to B");
    }

    std::printf("more letters than the first word length: every link was read\n");
    {
        for (const size_t shared : {22u, 25u}) {
            Pairs p;
            thin(p, A, 0, 300 + shared);
            thin(p, A, 300, 620);
            const SequenceStore reads = load(p);
            for (const int k : {33, 55}) {
                const Outcome off = gate(reads, {A}, k, 0, nobody), on = gate(reads, {A}, k, 1, nobody);
                check(on.s.runs == 1 && at(on, shared).runs == 1 && on.s.runsUnshown == 0 && on.solid.size() == off.solid.size() && spells(on.g, A.substr(290, 60)),
                      std::to_string(shared) + " letters at k = " + std::to_string(k) + ": left alone");
            }
        }
        Pairs p;
        thin(p, A, 0, 321);
        thin(p, A, 300, 620);
        check(at(gate(load(p), {A}, kStep, 1, nobody), 21).heldUnshown == 1, "21 letters: held back, the words of 23 letters stand in no read");
    }

    std::printf("a competitor: the rule from before, and its judge\n");
    {
        Pairs p;
        thin(p, A, 0, 620);
        thin(p, B, 300, 620);
        const SequenceStore reads = load(p);
        size_t asked = 0;
        const CarryJudge yes = [&](const std::vector<CarryRun>& r) { asked += r.size(); return std::vector<char>(r.size(), 1); };
        const Outcome held = gate(reads, {wrong}, kStep, 1, nobody), kept = gate(reads, {wrong}, kStep, 1, nobody, 1, yes);
        check(at(held, 20).rival == 1 && at(held, 20).heldRival == 1 && at(held, 20).heldUnshown == 0 && held.s.runsGated == 1, "held back for the competitor, counted once");
        check(asked == 1 && at(kept, 20).backByJudge == 1 && at(kept, 20).heldRival == 0 && kept.s.kmersWithheld == 0, "what the judge gives back is given back");
        Pairs q;
        thin(q, A, 0, 320);
        thin(q, B, 300, 620);
        asked = 0;
        const Outcome open = gate(load(q), {wrong}, kStep, 1, nobody, 1, yes);
        check(asked == 0 && at(open, 20).heldUnshown == 1, "without a competitor the judge is not asked, and cannot give it back");
    }

    std::printf("who holds a word: against a plain search\n");
    {
        Pairs p;
        const std::string g = drawn(4000);
        for (int i = 0; i < 300; ++i) {
            std::string r = g.substr(rng() % 3900, 20 + rng() % 80);
            if (rng() % 3 == 0) r[rng() % r.size()] = 'N';
            p.push_back({rng() % 2 ? r : turned(r), "N"});
        }
        const SequenceStore reads = load(p);
        std::set<std::string> in;
        for (size_t r = 0; r < reads.size(); ++r) {
            const std::string t = reads.decode(r);
            for (size_t x = 0; x + 23 <= t.size(); ++x) if (t.find('N', x) >= x + 23) in.insert(std::min(t.substr(x, 23), turned(t.substr(x, 23))));
        }
        std::vector<Kmer> words;
        bool ok = true;
        for (size_t x = 0; x + 23 <= g.size(); x += 3) words.push_back(canonical(stringToKmer(g.substr(x, 23), 23, ok), 23));
        for (int i = 0; i < 500; ++i) words.push_back(canonical(stringToKmer(drawn(23), 23, ok), 23));
        std::sort(words.begin(), words.end());
        words.erase(std::unique(words.begin(), words.end()), words.end());
        const std::vector<uint8_t> one = links::standIn(reads, words, 23, 1), four = links::standIn(reads, words, 23, 4);
        size_t yes = 0, bad = 0;
        for (size_t i = 0; i < words.size(); ++i) {
            const std::string w = kmerToString(words[i], 23);
            bad += (one[i] != 0) != (in.count(std::min(w, turned(w))) != 0);
            yes += one[i];
        }
        check(bad == 0 && yes > 300 && yes < words.size(), std::to_string(yes) + " of " + std::to_string(words.size()) + " words, " + std::to_string(bad) + " wrong answers");
        check(one == four, "one thread and four say the same");
    }

    std::printf("switch 3: what the gate asks, and what it does with the answer\n");
    {
        const std::string C = drawn(620);                           // a thin place whose reads share 24 letters: read as little, on more letters
        Pairs p;
        thin(p, A, 0, 320);
        thin(p, B, 300, 620);
        thin(p, C, 0, 324);
        thin(p, C, 300, 620);
        const SequenceStore reads = load(p);
        const std::vector<std::string> carry{wrong, C};
        LinkExamples got;
        size_t calls = 0;
        uint8_t answer = 1;
        std::vector<Kmer> settled;
        LinkQuestion odds;
        odds.fork = 20;
        odds.settled = &settled;
        odds.weigh = [&](const LinkExamples& e) { got = e; ++calls; return std::vector<uint8_t>(e.asked.size(), answer); };
        const Outcome back = gate(reads, carry, kStep, 3, nobody, 1, nullptr, &odds);
        check(calls == 1 && got.asked.size() == 1 && got.asked[0].seq == wrong.substr(267, 86) && got.asked[0].begin == 33 && got.asked[0].end == 53, "asked: the link with a word of the step on either side of its 20 letters");
        check(got.right.size() == 1 && got.right[0].seq == C.substr(267, 90) && got.right[0].end - got.right[0].begin == 24, "example of a right link: the stretch on 24 letters");
        check(at(back, 20).backByOdds == 1 && back.s.kmersWithheld == 0 && back.s.runsUnshown == 0 && spells(back.g, across), "given back: it stays");
        check(settled.size() == 2, "and the two words of 23 letters that show it are kept");
        calls = 0;
        answer = 0;
        const Outcome later = gate(reads, carry, 55, 3, nobody, 1, nullptr, &odds);
        check(calls == 0 && at(later, 20).backByOdds == 1 && spells(later.g, across), "at k = 55 it is not asked again");
        settled.clear();
        const Outcome no = gate(reads, carry, kStep, 3, nobody, 1, nullptr, &odds), one = gate(reads, carry, kStep, 1, nobody);
        check(calls == 1 && at(no, 20).heldUnshown == 1 && !spells(no.g, across) && settled.empty() && no.solid.size() == one.solid.size(), "not given back: as with switch 1");
        calls = 0;
        const Outcome log = gate(reads, carry, kStep, 2, nobody, 1, nullptr, &odds);
        check(calls == 0 && log.s.kmersWithheld == 0, "switch 2 only counts");
        // A read that shows the link: nothing is asked, and the answer of the odds cannot open it.
        p.push_back({wrong.substr(296, 28), "N"});
        const Outcome shown = gate(load(p), carry, kStep, 3, nobody, 1, nullptr, &odds);
        check(calls == 0 && at(shown, 20).backByRead == 1 && shown.s.kmersWithheld == 0, "a link that a read shows is not asked about, and stays");
        // A competitor: the older rule and its judge decide, not the odds.
        answer = 1;
        Pairs q;
        thin(q, A, 0, 620);
        thin(q, B, 300, 620);
        const Outcome rival = gate(load(q), {wrong}, kStep, 3, nobody, 1, nullptr, &odds);
        check(calls == 0 && at(rival, 20).heldRival == 1 && !spells(rival.g, across), "a link with a competitor is not asked about, and stays held back");
    }

    std::printf("examples of wrong links: ends that meet at a fork\n");
    {
        const std::vector<std::string> ends{A.substr(100, 220), turned(A.substr(300, 220)), B.substr(100, 220), B.substr(300, 220)};
        const std::string link = drawn(620);
        std::vector<std::string> carry = ends;
        carry.push_back(link);
        LinkExamples got;
        size_t calls = 0;
        LinkQuestion odds;
        odds.fork = 20;
        odds.weigh = [&](const LinkExamples& e) { got = e; ++calls; return std::vector<uint8_t>(e.asked.size(), 0); };
        const auto ask = [&](int ofA, int ofB, const std::string& more = "") {     // so many reads show the way of A, and that of B
            Pairs p;
            thin(p, link, 0, 320);
            thin(p, link, 300, 620);
            for (int i = 0; i < ofA; ++i) p.push_back({A.substr(262 + static_cast<size_t>(i), 100), "N"});
            for (int i = 0; i < ofB; ++i) p.push_back({turned(B.substr(262 + static_cast<size_t>(i), 100)), "N"});
            if (!more.empty()) p.push_back({more, "N"});
            calls = 0;
            got = {};
            gate(load(p), carry, kStep, 3, nobody, 1, nullptr, &odds);
            return got.wrong.size();
        };
        const auto wrongOnes = [&] {
            size_t n = 0;
            const std::string ab = A.substr(287, 33) + B.substr(320, 13), ba = B.substr(287, 33) + A.substr(320, 13);
            for (const LinkText& t : got.wrong) for (const std::string& x : {t.seq, turned(t.seq)}) n += x.find(ab) != std::string::npos || x.find(ba) != std::string::npos;
            return n;
        };
        check(ask(0, 0) == 0 && calls == 1, "no read leads on: no example");
        check(ask(1, 0) == 2 && wrongOnes() == 2 && got.otherEnd == std::vector<uint8_t>({0, 0}), "one read shows the way of A: A to B and B to A are wrong, one end of each is led");
        check(ask(1, 1) == 2 && wrongOnes() == 2 && got.otherEnd == std::vector<uint8_t>({2, 2}), "and one that of B: both ends are led");
        char third = 'A';
        while (third == A[320] || third == B[320]) third = other(third);
        const bool two = ask(1, 0, B.substr(262, 58) + third + drawn(40)) == 2;
        std::sort(got.otherEnd.begin(), got.otherEnd.end());
        check(two && got.otherEnd == std::vector<uint8_t>({0, 1}), "a read that leaves B for a place where no contig starts: that end is not silent, and not led either");
        check(ask(2, 2) == 0, "a way that two reads show has a competitor: no example, as such links are not asked about");
        check(ask(2, 1) == 0, "nor when only one of the two ends has one");
        bool shape = ask(1, 1) == 2;
        for (const LinkText& t : got.wrong) shape = shape && t.end - t.begin == 20 && (t.seq.substr(t.begin, 20) == W || t.seq.substr(t.begin, 20) == turned(W)) && t.begin == 33 && t.seq.size() == 86;
        check(shape, "the texts have the shared letters where they say");
    }

    std::printf("what the reads show past the shared letters: against a plain search\n");
    {
        std::vector<LinkText> texts;
        std::vector<std::string> genomes;
        for (int i = 0; i < 12; ++i) {
            genomes.push_back(drawn(400));
            texts.push_back({genomes.back().substr(157, 86), 33, 53});                 // shared letters at 190 to 210
        }
        Pairs p;
        for (int i = 0; i < 400; ++i) {
            std::string f = genomes[rng() % 12].substr(rng() % 180, 160 + rng() % 60);
            const size_t from = f.size() / 2;
            for (size_t x = from; x < f.size(); ++x) if (rng() % 12 == 0) f[x] = other(f[x]);
            p.push_back(cut(rng() % 2 ? f : turned(f), 100));
        }
        const SequenceStore reads = load(p);
        const ladder::ErrorModel err;
        const std::vector<linkodds::Past> one = linkodds::past(reads, nobody, texts, kStep, err, 1), four = linkodds::past(reads, nobody, texts, kStep, err, 4);
        std::vector<std::vector<size_t>> want;                       // text, side, same, other
        for (size_t i = 0; i < p.size(); ++i) for (size_t t = 0; t < texts.size(); ++t) for (size_t side = 0; side < 2; ++side) {
            const std::string s = side == 0 ? texts[t].seq : turned(texts[t].seq);
            size_t same = 0, not_ = 0;                               // behind the first letter
            bool any = false;
            for (const std::string& m : {p[i].first, p[i].second}) for (const std::string& r : {m, turned(m)}) {
                const size_t x = r.find(s.substr(20, 33));
                if (x == std::string::npos) continue;
                size_t a = 0, b = 0;
                for (size_t j = 1; j < 33 && x + 33 + j < r.size(); ++j) (r[x + 33 + j] == s[53 + j] ? a : b) += 1;
                any = any || x + 33 < r.size();
                if (a + b > same + not_) { same = a; not_ = b; }
            }
            if (any) want.push_back({t, side, same, not_});
        }
        std::vector<std::vector<size_t>> have;
        bool alike = one.size() == four.size();
        for (size_t i = 0; i < one.size(); ++i) {
            have.push_back({one[i].text, one[i].side, one[i].same, one[i].other});
            alike = alike && one[i].joined == four[i].joined && one[i].text == four[i].text;
        }
        std::sort(have.begin(), have.end());
        std::sort(want.begin(), want.end());
        check(want.size() > 100 && have == want, std::to_string(want.size()) + " molecules that go past, each once, the same letters");
        check(alike, "one thread and four say the same");
        std::vector<LinkText> links;                                   // of many lengths, some drawn, some at the very end of a text
        for (int i = 0; i < 60; ++i) {
            const std::string& g = genomes[static_cast<size_t>(i % 12)];
            const size_t begin = 1 + rng() % 40, end = begin + 20 + rng() % 12;
            LinkText l{i % 7 == 6 ? drawn(86) : g.substr(130 + rng() % 60, 86), begin, end};
            if (i % 11 == 10) l.seq.resize(l.end);                      // nothing on the right: cannot be shown
            links.push_back(l);
        }
        const std::vector<uint8_t> by = links::across(reads, links, 1), by4 = links::across(reads, links, 4);
        size_t yes = 0, bad = 0;
        for (size_t i = 0; i < links.size(); ++i) {
            const std::string w = links[i].seq.substr(links[i].begin - 1, links[i].end + 2 - links[i].begin);
            bool in = false;
            if (links[i].end < links[i].seq.size()) for (size_t r = 0; r < reads.size() && !in; ++r) { const std::string t = reads.decode(r); in = t.find(w) != std::string::npos || t.find(turned(w)) != std::string::npos; }
            yes += in;
            bad += in != (by[i] != 0);
        }
        check(bad == 0 && by == by4 && yes > 20 && yes < links.size(), "which links stand in a read: " + std::to_string(yes) + " of " + std::to_string(links.size()) + ", " + std::to_string(bad) + " wrong answers");
        const std::vector<double> s = linkodds::weigh(3, {}, linkodds::Likeness());
        check(s == std::vector<double>({0, 0, 0}), "no read past the letters: S = 0");
    }

    std::printf("the likeness of the other texts is learned\n");
    for (const double alike : {0.90, 0.95, 0.99}) {
        std::vector<linkodds::Past> no;
        for (int i = 0; i < 600; ++i) {
            linkodds::Past x;
            x.text = static_cast<uint32_t>(i);
            const double same = i % 3 == 0 ? 0.25 : alike;               // every third text is no relative
            for (int j = 0; j < 30; ++j) ++(rng() % 10000 < same * 10000 ? x.same : x.other);
            no.push_back(x);
        }
        const linkodds::Likeness l = linkodds::likeness(no);
        char say[160];
        std::snprintf(say, sizeof say, "drawn %.2f and a third unrelated; learned %.3f and %.3f", alike, l.ofRelatives(), l.unrelated());
        check(std::fabs(l.ofRelatives() - alike) < 0.015 && std::fabs(l.unrelated() - 1.0 / 3) < 0.06, say);
    }

    std::printf("the bar\n");
    {
        std::vector<double> right, no, asked;
        for (int i = 0; i < 1000; ++i) right.push_back(i % 50 == 0 ? -8.0 - i % 7 : i % 3 ? 0.0 : 1.5);
        for (int i = 0; i < 400; ++i) no.push_back(-3.0 - (i * 37) % 200);
        for (int i = 0; i < 300; ++i) asked.push_back(i % 10 ? 0.0 : -90.0);
        linkodds::Model m;
        linkodds::setBar(m, right, no, 1, asked, 50);
        check(m.bar > -8 && m.bar <= 0 && m.gives(0) && !m.gives(-20), "right and wrong links lie apart: what lies above is given back, from " + std::to_string(m.bar) + " on");
        check(m.falseShare > 0.05 && m.falseShare < 0.15, "one in ten of those asked is false, learned: " + std::to_string(m.falseShare));
        bool up = true;
        for (size_t i = 1; i < m.steps.size(); ++i) up = up && m.steps[i].from > m.steps[i - 1].from && m.steps[i].odds >= m.steps[i - 1].odds;
        check(up, "no higher S is worth less than a lower one");
        std::vector<double> far = right;                              // a few right ones far below, where no example happens to be false
        for (int i = 0; i < 8; ++i) far.push_back(-150.5 - i);
        std::vector<double> gap;
        for (double x : no) if (x < -160 || x > -140) gap.push_back(x);
        linkodds::Model low;
        linkodds::setBar(low, far, gap, 1, asked, 50);
        check(low.bar > -9, "a few right links far below do not live on the many above: from " + std::to_string(low.bar) + " on");
        linkodds::Model dear, few, mixed, none;
        linkodds::setBar(dear, right, no, 1, asked, 1e9);
        check(!dear.gives(1e9), "at a price that no example can pay nothing is given back");
        linkodds::setBar(few, right, {-50, -60, -40}, 0, std::vector<double>(300, 0.0), 1000);
        check(!few.gives(5), "three wrong examples: too few for a price of 1000");
        linkodds::setBar(mixed, right, right, 0, asked, 50);
        check(!mixed.gives(5), "wrong links that look like the right ones: nothing is given back");
        linkodds::setBar(none, right, {}, 0, asked, 50);
        check(!none.gives(5) && !linkodds::Model().gives(5), "without examples nothing is given back");
    }

    std::printf("too few examples in the whole rule: switch 3 is switch 1\n");
    {
        Pairs p;
        thin(p, A, 0, 320);
        thin(p, A, 300, 620);
        const SequenceStore reads = load(p);
        linkodds::Model m;
        LinkQuestion odds;
        odds.fork = 20;
        odds.weigh = [&](const LinkExamples& e) { return linkodds::giveBack(reads, nobody, e, kStep, 50, m, 1, false); };
        const Outcome three = gate(reads, {A}, kStep, 3, nobody, 1, nullptr, &odds), one = gate(reads, {A}, kStep, 1, nobody);
        check(!m.learned && at(three, 20).heldUnshown == 1 && three.solid.size() == one.solid.size(), "held back, and the same table");
    }

    std::printf("the gap closer inside the ladder leaves such ends open\n");
    for (const bool unique : {false, true}) for (const size_t shared : {15u, 21u, 22u}) {
        UnitigGraph g;
        g.setK(kStep);
        const std::string a = drawn(200), b = a.substr(200 - shared) + drawn(180);
        for (const std::string& s : {a, b}) { Unitig u; u.seq = s; u.coverage = 5; g.nodes.push_back(u); }
        const std::set<std::pair<uint64_t, uint64_t>> pair{{1, 2}};
        UnitigGraph before = g;
        size_t left = 0, stub = 0;
        const size_t joined = g.closeGapsByOverlap(10, &pair, nullptr, unique, 3, 10, &stub, kFirst, &left);
        const std::string say = std::to_string(shared) + " letters" + (unique ? ", unique partner" : "");
        check(before.closeGapsByOverlap(10, &pair, nullptr, unique) == 1, say + ": closed with the switch at 0");
        if (shared <= kFirst) check(joined == 0 && left == 1 && g.nodes.size() == 2, say + ": open, and counted");
        else check(joined == 1 && left == 0, say + ": closed");
    }

    std::printf("test_link_shown: %s (%d failures)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? 1 : 0;
}
