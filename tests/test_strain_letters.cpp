// Letters of a shared piece that only one of its two genomes has (src/meta/strain_letters.h): asked of the reads by the genome they belong to,
// and handed to the step that writes letters with the chance of being wrong.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

#include "dropout_single.h"
#include "steady_draws.h"
#include "strain_letters.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace ts;
namespace sl = ts::strainletters;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
constexpr double bar = 100.0 / 101;
lostarms::Rates rates() { lostarms::Rates r; r.error = 0.003; r.strand = 1e-5; r.between = 5e-4; r.alone = 3e-3; return r; }
sl::Heard heard(double own, double other) { sl::Heard h; h.own[0] = std::floor(own / 2); h.own[1] = own - h.own[0]; h.other[0] = std::floor(other / 2); h.other[1] = other - h.other[0]; return h; }
double of(const sl::Heard& thin, const sl::Heard& deep, const sl::Heard& loose, size_t which, double share = 0.3) {
    return sl::chances({thin, deep}, loose, {share, 1 - share}, 0.05, rates(), 0.1).other[which];
}

void whatTheReadsSay() {
    expect(of(heard(0, 4), heard(12, 0), heard(5, 1), 0) > bar, "all reads of the thin genome show the other letter: it has it");
    expect(of(heard(0, 4), heard(12, 0), heard(5, 1), 1) < 1 - bar, "and the deep one has not");
    expect(of(heard(5, 0), heard(12, 1), heard(6, 1), 0) < 1 - bar, "both genomes read alike, two letters misread: the thin one keeps its own");
    expect(of(heard(5, 0), heard(12, 0), heard(6, 2), 0) < of(heard(0, 0), heard(12, 0), heard(6, 2), 0), "reads of the thin genome with the common letter speak for it");
    const double open = of(heard(0, 0), heard(0, 0), heard(20, 3), 0);
    expect(open > 1 - bar && open < bar, "nothing says whose the reads are: the letter stays open");
    expect(of(heard(0, 0), heard(0, 0), heard(20, 6), 0) > of(heard(0, 0), heard(0, 0), heard(20, 6), 1), "a share that fits the thin genome is taken for its");
    const double both = of(heard(8, 9), heard(20, 0), heard(0, 0), 0);
    expect(std::fabs(both - 0.5) < 0.05, "two letters among the reads of one copy: neither is the one");
    for (const double through : {0.1, 0.7}) for (const double share : {0.3, 0.5}) {
        const sl::Chances x = sl::chances({heard(0, 0), heard(0, 0)}, heard(25, 2), {share, 1 - share}, 0.05, rates(), through);
        expect(x.one > 0 && std::fabs(x.two * (1 - through) - x.one * through) < 1e-9, "templates that are nobody's do not say how many genomes run through a copy");
    }
    sl::Heard one;                                           // twelve reads of one strand, four of them with the other letter, of both genomes
    one.own[0] = 4; one.own[1] = 6; one.other[0] = 2;
    expect(of(one, one, heard(0, 0), 0) < 0.5 && of(one, one, heard(0, 0), 1) < 0.5, "misread on one strand in both genomes: no letter of one of them");
}

char other(char c) { return "CGTA"[baseCode(c)]; }

// Two copies of a piece, each with a letter of its own at 400 letters from either end. The thin genome has another letter in the middle too, and one that
// nobody can assign further on.
void inTheGraph() {
    std::mt19937 rng(7);
    const std::string deep = v3r::dna(6000, 21);
    std::string thin = deep, copy;
    for (size_t p = 2500; p < 3600; p += 250) thin[p] = other(thin[p]);
    copy = thin;                                             // as the graph has it: without the letter at 2620
    const size_t lost = 2620;
    thin[lost] = other(thin[lost]);
    std::vector<wpr::Pair> p;
    draws::normal_distribution<double> ins(420, 60);
    std::vector<lostarms::Voice> said;
    for (int i = 0; i < 600; ++i) {
        const bool isThin = i >= 500;
        const size_t f = static_cast<size_t>(std::max(200.0, ins(rng))), at = rng() % (deep.size() - f);
        std::vector<wpr::Pair> one;
        wpr::fragment(one, isThin ? thin : deep, at, f, 150);
        if ((lost >= at + 15 && lost + 15 < at + 150) || (lost >= at + f - 135 && lost + 15 < at + f))
            said.push_back({0, static_cast<uint32_t>(p.size()), isThin, lost >= at + 150});
        p.push_back(one[0]);
    }
    const auto reads = v3r::store(p, "strain-letters");
    lostarms::Doubt d;
    d.own = deep.substr(lost, 1); d.other = thin.substr(lost, 1); d.sure = 0.5; d.said = said;
    d.texts = {{deep.substr(lost - lostarms::kAround, 2 * lostarms::kAround + 1), lostarms::kAround}};
    for (const bool turned : {false, true}) for (const int threads : {1, 5}) {
        UnitigGraph g;
        g.setK(77);
        for (const std::string& s : {deep, turned ? reverseComplement(copy) : copy}) { Unitig u; u.seq = s; u.coverage = 20; g.nodes.push_back(u); }
        std::vector<dsingle::Junction> out;
        const sl::Stats st = sl::settle(g, reads, threads, {d}, rates(), 0.05, bar, out, false);
        expect(st.copies == 2 && st.changed == 1 && g.nodes[0].seq == deep, "the copy of the deep genome keeps its letter");
        expect((turned ? reverseComplement(g.nodes[1].seq) : g.nodes[1].seq) == thin, "that of the thin one gets its own back");
        // four reads of it and no more: likely, not proven
        expect(st.open == 1 && out.size() == 1, "a letter that is not sure is handed on");
        if (out.size() == 1) {
            const dsingle::Junction& j = out[0];
            expect(j.blank && j.gap.size() == 1 && j.wrong > 1 - bar && j.wrong <= 0.5 && j.other != j.gap[0], "a letter that is not sure goes on with its chance and the other letter");
            // both records hold the flanks; the word beside them says which one is meant
            const std::vector<std::string> upper{deep, g.nodes[1].seq, reverseComplement(g.nodes[1].seq)};
            const std::vector<certainty::GenomeLetter> l = dsingle::genomeLetters(upper, out);
            expect(l.size() == 2 && l[0].record + l[1].record == 3 && l[0].record * l[1].record == 2, "only the copy that is meant is spoken of, on either strand");
        }
        // one read alone beside those of the deep genome is a misread letter
        lostarms::Doubt few = d;
        few.said.clear();
        size_t deepOnes = 0, thinOnes = 0;
        for (const auto& v : said) if (v.other ? thinOnes++ < 1 : deepOnes++ < 12) few.said.push_back(v);
        g.nodes[1].seq = turned ? reverseComplement(copy) : copy;
        out.clear();
        const sl::Stats one = sl::settle(g, reads, threads, {few}, rates(), 0.05, bar, out, false);
        expect(one.changed == 0 && g.nodes[0].seq == deep && (turned ? reverseComplement(g.nodes[1].seq) : g.nodes[1].seq) == copy, "one read alone changes nothing");
    }
}

// The text around a doubt is cut off where an arm ends, and that can be within the letters in doubt. The arm's unitig ends there, too.
void aTextThatEnds() {
    const std::string a = v3r::dna(1000, 51), own = v3r::dna(21, 52), c = v3r::dna(1000, 53);
    std::vector<wpr::Pair> p;
    for (size_t i = 0; i + 300 < 2000; i += 20) wpr::fragment(p, a + own + c, i, 300, 150);
    const auto reads = v3r::store(p, "strain-ends");
    lostarms::Doubt d;
    d.own = own; d.other = "ACGTTGCAGGTACCATTGACCAGTACCATGA"; d.sure = 0.5;
    d.texts = {{a.substr(970) + own.substr(0, 6), 30}};
    for (uint32_t q = 40; q < 48; ++q) d.said.push_back({0, q, q % 2 == 0, false});
    for (const bool turned : {false, true}) {
        UnitigGraph g;
        g.setK(77);
        for (const std::string& s : {a + own + c, v3r::dna(300, 54) + a.substr(500) + own.substr(0, 6), v3r::dna(300, 55) + a.substr(500) + own.substr(0, 6) + v3r::dna(400, 56)}) {
            Unitig u; u.seq = turned ? reverseComplement(s) : s; u.coverage = 20; g.nodes.push_back(u);
        }
        const UnitigGraph before = g;
        std::vector<dsingle::Junction> out;
        const sl::Stats st = sl::settle(g, reads, 2, {d}, rates(), 0.05, bar, out, false);
        bool same = true;
        for (size_t u = 0; u < 3; ++u) same = same && g.nodes[u].seq == before.nodes[u].seq;
        expect(st.copies == 0 && same, "a unitig that ends within the letters in doubt, or goes on otherwise, is no copy of them");
    }
}

// The thin genome has lost three letters of a shared piece, and few of its reads show it.
void aLengthInDoubt() {
    std::mt19937 rng(11);
    const std::string deep = v3r::dna(6000, 41);
    std::string thin = deep;
    for (size_t p = 2500; p < 3600; p += 250) thin[p] = other(thin[p]);
    const std::string copy = thin;
    const size_t lost = 2620;
    thin.erase(lost, 3);
    std::vector<wpr::Pair> p;
    draws::normal_distribution<double> ins(420, 60);
    std::vector<lostarms::Voice> said;
    size_t ofThin = 0;
    for (int i = 0; i < 700; ++i) {
        const bool isThin = i >= 500;
        const std::string& s = isThin ? thin : deep;
        const size_t f = static_cast<size_t>(std::max(200.0, ins(rng))), at = rng() % (s.size() - f);
        std::vector<wpr::Pair> one;
        wpr::fragment(one, s, at, f, 150);
        if ((lost >= at + 15 && lost + 15 < at + 150) || (lost >= at + f - 135 && lost + 15 < at + f)) { said.push_back({0, static_cast<uint32_t>(p.size()), isThin, lost >= at + 150}); ofThin += isThin; }
        p.push_back(one[0]);
    }
    const auto reads = v3r::store(p, "strain-lengths");
    lostarms::Doubt d;
    d.own = deep.substr(lost, 3); d.sure = 0.5;
    d.texts = {{deep.substr(lost - lostarms::kAround, 2 * lostarms::kAround + 3), lostarms::kAround}};
    for (const size_t keep : {ofThin, size_t{3}, size_t{1}}) {          // of the reads of the thin genome
        d.said.clear();
        size_t kept = 0;
        for (const auto& v : said) if (!v.other || kept++ < keep) d.said.push_back(v);
        UnitigGraph g;
        g.setK(77);
        for (const std::string& s : {deep, copy}) { Unitig u; u.seq = s; u.coverage = 20; g.nodes.push_back(u); }
        std::vector<dsingle::Junction> out;
        const sl::Stats st = sl::settle(g, reads, 2, {d}, rates(), 0.05, bar, out, false);
        if (keep == 1) {
            expect(st.changed == 0 && out.size() <= 2, "one read does not take it out; of the stretch in doubt the first and the last letter are open at most");
            continue;
        }
        expect(g.nodes[0].seq == deep && g.nodes[1].seq == thin && st.changed == 1, "a lost stretch is taken out of the copy of the genome that lost it");
        size_t in[2] = {0, 0};                               // of the deep genome, of the thin one
        for (const auto& j : out) for (const size_t w : {size_t{0}, size_t{1}}) in[w] += (w ? thin : deep).find(j.left + j.gap + j.right) != std::string::npos;
        expect(in[0] + in[1] == out.size(), "an open letter is named by what stands around it now");
        if (keep == 3) expect(in[0] <= 2 && in[1] <= 2, "and where that is not sure the letters on either side are open, no more");
    }
}

// How often two genomes differ in a letter that the graph has lost is learned from the places themselves: the same reads say more where such letters
// are real elsewhere in the sample, and less where they turn out to be misread.
void theSampleSaysHowOften() {
    const size_t size = 60000, probe = 30000;
    std::mt19937 rng(17);
    const std::string deep = v3r::dna(size, 51);
    std::string copy = deep;
    for (size_t p = 250; p < size; p += 250) if (p + 2000 < probe || p > probe + 2000) copy[p] = other(copy[p]);     // nothing tells the genomes apart around the probe
    std::vector<size_t> places;
    for (size_t p = 1120; p + 1000 < size; p += 500) if (p + 2500 < probe || p > probe + 2500) places.push_back(p);
    std::vector<wpr::Pair> p;
    draws::normal_distribution<double> ins(420, 60);
    std::vector<std::vector<lostarms::Voice>> real(places.size()), misread(places.size());
    std::vector<int> once[2] = {std::vector<int>(places.size()), std::vector<int>(places.size())};       // misread: by one template of each genome
    std::vector<lostarms::Voice> open;
    for (int i = 0; i < 6000; ++i) {
        const bool isThin = i >= 5000;
        const size_t f = static_cast<size_t>(std::max(200.0, ins(rng))), at = rng() % (size - f);
        std::vector<wpr::Pair> one;
        wpr::fragment(one, isThin ? copy : deep, at, f, 150);
        const auto sees = [&](size_t x) { return (x >= at + 15 && x + 15 < at + 150) || (x >= at + f - 135 && x + 15 < at + f); };
        for (size_t q = 0; q < places.size(); ++q) if (sees(places[q])) {
            real[q].push_back({0, static_cast<uint32_t>(p.size()), isThin, places[q] >= at + 150});
            misread[q].push_back({0, static_cast<uint32_t>(p.size()), isThin ? !once[1][q]++ : !once[0][q]++, places[q] >= at + 150});
        }
        if (sees(probe) && open.size() < 22) open.push_back({0, static_cast<uint32_t>(p.size()), open.size() % 11 == 3, probe >= at + 150});
        p.push_back(one[0]);
    }
    const auto reads = v3r::store(p, "strain-rate");
    const auto doubt = [&](size_t at, const std::vector<lostarms::Voice>& said) {
        lostarms::Doubt d;
        d.own = deep.substr(at, 1); d.other = std::string(1, other(deep[at])); d.sure = 0.5; d.said = said;
        d.texts = {{deep.substr(at - lostarms::kAround, 2 * lostarms::kAround + 1), lostarms::kAround}};
        if (copy.compare(at - lostarms::kAround, d.texts[0].first.size(), d.texts[0].first) != 0) d.texts.push_back({copy.substr(at - lostarms::kAround, 2 * lostarms::kAround + 1), lostarms::kAround});
        return d;
    };
    double lost[3], has[3];                                  // the chance that the copy of the thin genome has the other letter at the probe
    for (int world = 0; world < 3; ++world) {                // the probe alone; among real ones; among misread ones
        std::vector<lostarms::Doubt> doubts;
        if (world) for (size_t q = 0; q < places.size(); ++q) doubts.push_back(doubt(places[q], world == 1 ? real[q] : misread[q]));
        doubts.push_back(doubt(probe, open));
        std::vector<dsingle::Junction> first;
        for (const int threads : {1, 5}) {
            UnitigGraph g;
            g.setK(77);
            for (const std::string& s : {deep, copy}) { Unitig u; u.seq = s; u.coverage = 20; g.nodes.push_back(u); }
            std::vector<dsingle::Junction> out;
            const sl::Stats st = sl::settle(g, reads, threads, doubts, rates(), 0.05, bar, out, false);
            lost[world] = st.lost;
            has[world] = -1;
            for (const auto& j : out) if (g.nodes[1].seq.find(j.left + j.gap + j.right) == probe - j.left.size()) has[world] = j.gap[0] == deep[probe] ? j.wrong : 1 - j.wrong;
            if (threads == 1) first = out;
            bool same = first.size() == out.size();
            for (size_t i = 0; same && i < out.size(); ++i) same = first[i].left == out[i].left && first[i].gap == out[i].gap && first[i].wrong == out[i].wrong;
            expect(same, "the threads do not change it");
        }
    }
    std::printf("lost: alone %.2e, among real %.2e, among misread %.2e; the probe %.4f %.4f %.4f\n", lost[0], lost[1], lost[2], has[0], has[1], has[2]);
    expect(lost[0] < 3 * rates().between, "one place says little about the sample");
    expect(lost[1] > 10 * rates().between && lost[2] < rates().between, "letters that are real, or misread, everywhere else");
    expect(has[0] > 0 && has[1] > 2 * has[0] && has[2] < has[0], "the same reads say more where such letters are real");
}

// Two arms with the same flanks, a letter each: what is said of one arm's letter is said of that arm alone.
void theArmThatIsMeant() {
    const std::string a = v3r::dna(300, 31), b = v3r::dna(300, 32);
    const std::vector<std::string> upper{a + "A" + b, reverseComplement(a + "C" + b)};
    dsingle::Junction j;
    j.left = a.substr(240); j.gap = "C"; j.right = b.substr(0, 60); j.weak = {1}; j.blank = true;
    j.wrong = 0.2;
    std::vector<certainty::GenomeLetter> l = dsingle::genomeLetters(upper, {j});
    expect(l.size() == 1 && l[0].record == 1 && l[0].position == 300 && l[0].best == 'G' && l[0].wrong == 0.2, "a letter of one arm is spoken of in that arm");
    j.gap = "G";                                             // changed since: nobody has it
    l = dsingle::genomeLetters(upper, {j});
    expect(l.size() == 2 && l[0].wrong == 1 && l[1].wrong == 1, "a letter that is in neither leaves both open");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    whatTheReadsSay();
    inTheGraph();
    aLengthInDoubt();
    aTextThatEnds();
    theSampleSaysHowOften();
    theArmThatIsMeant();
    std::printf("strain letters: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
