// The evidence model as a part of the stage for contig ends (TESSERACT_EVIDENCE, src/evidence_stage.{h,cpp}).
//
// A made-up genome is cut into contigs that the graph does not tie: neighbours that overlap by a few letters, neighbours with letters
// between them that only reads show, neighbours too far apart for any read, and a repeat that two contigs begin with. The state is made
// from the reads by the engine's own state maker. Asked: what is joined and linked must stand so in the genome, letter by letter; pairs
// alone give a link and never a join; where the graph goes on behind an end nothing is written; and the answer does not depend on the run.
#include "end_samples.h"
#include "evidence_stage.h"
#include "test_env.h"

using namespace samples;
using v3r::expect;
namespace stage = ts::evidencestage;

namespace {

struct World {
    Raw raw;
    string genome;
    vector<int> from, to;                // of every contig in the genome
    vector<int> gap;                     // letters between contig i and i + 1 (negative: they overlap)
};

// Contigs of about 3,000 letters in a row; between them, in turn: an overlap of 25, 60 letters that no contig has, an overlap of 14,
// 320 letters that no contig has (more than the reads of both sides can show, less than a molecule spans).
World world(unsigned seed, double depth) {
    World w;
    std::mt19937 r(seed);
    w.genome = random(r, 150000);
    const int between[4] = {-25, 60, -14, 320};
    int at = 0;
    for (int i = 0; at + 3500 < static_cast<int>(w.genome.size()); ++i) {
        const int n = 2500 + static_cast<int>(r() % 1000), g = between[i % 4];
        w.from.push_back(at);
        w.to.push_back(at + n);
        w.gap.push_back(g);
        const string name = "c" + std::to_string(i);
        w.raw.contig(name, w.genome.substr(static_cast<size_t>(at), static_cast<size_t>(n)));
        w.raw.piece(name, w.raw.contigs.back());
        at += n + g;
    }
    w.raw.genomes.push_back(w.genome);
    w.raw.depth.push_back(depth);
    w.raw.graph.overlap = 30;
    w.raw.insert = 600;
    w.raw.spread = 80;
    w.raw.seed = seed + 7;
    w.raw.chromosome(40);                // teaches the library; it is contig number from.size()
    return w;
}

// The join as it would be written: both contigs read along it, with the text between.
string written(const World& w, const Decision& d) {
    const auto read = [&](int e, bool leaving) {
        const string& s = w.raw.contigs[static_cast<size_t>(e >> 1)];
        return ((e & 1) != 0) == leaving ? s : rc(s);
    };
    const string a = read(d.a, true), b = read(d.b, false);
    return a.substr(0, a.size() - static_cast<size_t>(d.trimA)) + d.text + b.substr(static_cast<size_t>(d.trimB));
}
// Letters of the join that the genome does not have at the place of the two contigs (N is no letter); -1: the lengths do not fit.
int otherLetters(const World& w, const Decision& d) {
    const int i = std::min(d.a, d.b) >> 1;
    string t = written(w, d);
    if (d.a > d.b) t = rc(t);
    if (w.from[static_cast<size_t>(i)] + t.size() != static_cast<size_t>(w.to[static_cast<size_t>(i) + 1])) return -1;
    int other = 0;
    for (size_t k = 0; k < t.size(); ++k) other += t[k] != 'N' && t[k] != w.genome[static_cast<size_t>(w.from[static_cast<size_t>(i)]) + k];
    return other;
}

struct Seen { int joins = 0, links = 0, wrong = 0, lettersN = 0, letters = 0, lettersWrong = 0; std::map<int, int> byGap; };
Seen judge(const World& w, const Answer& a) {
    Seen out;
    const int n = static_cast<int>(w.from.size());
    for (const Decision& d : a.d) {
        if (d.kind == Decision::Open) continue;
        const int lo = std::min(d.a, d.b), hi = std::max(d.a, d.b);
        const bool neighbours = (lo & 1) && hi == lo + 1 && (hi >> 1) < n;       // right end of contig i, left end of contig i + 1
        if (!neighbours) { ++out.wrong; std::fprintf(stderr, "  not neighbours: ends %d %d\n", d.a, d.b); continue; }
        const int gap = w.gap[static_cast<size_t>(lo >> 1)];
        if (d.kind == Decision::Join) {
            ++out.joins;
            ++out.byGap[gap];
            for (const char c : d.text) out.lettersN += c == 'N';
            out.letters += static_cast<int>(d.text.size());
            const int other = otherLetters(w, d);
            if (between(d) != gap || other < 0) { ++out.wrong; std::fprintf(stderr, "  join of ends %d %d: gap %d, true %d\n", d.a, d.b, between(d), gap); }
            else out.lettersWrong += other;
        } else {
            ++out.links;
            ++out.byGap[gap];
            if (std::fabs(d.length - gap) > 3 * std::max(d.spread, 30.0)) { ++out.wrong; std::fprintf(stderr, "  link of ends %d %d: distance %.0f +- %.0f, true %d\n", d.a, d.b, d.length, d.spread, gap); }
        }
    }
    return out;
}

void neighbours() {
    const World w = world(11, 12);
    const State s = state(w.raw);
    Answer a;
    const stage::Done d = stage::ask(s, a, 1);
    expect(d.idle.empty(), "the model is asked: " + d.idle);
    const Seen q = judge(w, a);
    const int n = static_cast<int>(w.from.size()) - 1;
    std::fprintf(stderr, "  %d places: joins %d, links %d, wrong %d; letters written %d, N %d, other than the genome %d; by true gap: -25: %d, -14: %d, 60: %d, 320: %d\n", n, q.joins, q.links,
                 q.wrong, q.letters, q.lettersN, q.lettersWrong, q.byGap.count(-25) ? q.byGap.at(-25) : 0, q.byGap.count(-14) ? q.byGap.at(-14) : 0, q.byGap.count(60) ? q.byGap.at(60) : 0,
                 q.byGap.count(320) ? q.byGap.at(320) : 0);
    expect(q.wrong == 0, "what is joined or linked are neighbours at that distance in the genome");
    expect(q.lettersWrong == 0, "at depth 12 every letter of a join is the genome's");
    expect(q.links > 0, "pairs alone tie two contigs that no read reaches across");
    expect(q.joins + q.links >= n / 2, "at least half of the places are found");
    expect(q.byGap.count(60) && q.byGap.at(60) > 0, "letters that only reads show close a place between two contigs");
    for (const Decision& x : a.d) {
        if (x.kind != Decision::Link) continue;
        const int gap = w.gap[static_cast<size_t>(std::min(x.a, x.b) >> 1)];
        expect(gap > 2 * w.raw.readLength, "a link is written only where no read shows the letters between");
    }
    // nothing but the open ends is touched: a second call finds them taken
    Answer again = a;
    const stage::Done e = stage::ask(s, again, 1);
    expect(e.madeJoins + e.madeLinks <= d.madeJoins + d.madeLinks && said(again).size() >= said(a).size(), "ends that have a statement are not asked again");
    // ends that the caller says the engine opened itself are not asked
    {
        Answer none, part;
        const stage::Done all = stage::ask(s, none, 1, vector<char>(s.contigs.size() * 2, 1));
        expect(all.left > 0 && all.madeJoins + all.madeLinks == 0 && said(none).empty(), "ends the caller says to leave are not asked");
        vector<char> one(s.contigs.size() * 2, 0);
        int end = -1;
        for (const Decision& x : a.d) if (x.kind == Decision::Join && end < 0) end = x.a;
        if (end >= 0) one[static_cast<size_t>(end)] = 1;
        const stage::Done rest = stage::ask(s, part, 1, one);
        bool touched = false;
        for (const Decision& x : part.d) touched = touched || (x.kind != Decision::Open && (x.a == end || x.b == end));
        expect(end >= 0 && rest.left == 1 && !touched && rest.madeJoins + 1 >= d.madeJoins, "one end left alone: no statement about it, the others as before");
    }
    // the same state, the same answer; and log only writes nothing
    Answer b, c;
    stage::ask(s, b, 1);
    expect(said(a) == said(b), "the same answer every time");
    const stage::Done l = stage::ask(s, c, 2);
    expect(c.d.empty() && l.madeJoins == d.madeJoins && l.madeLinks == d.madeLinks, "log only: the same statements, none written");
}

// Where the graph goes on behind an end the place belongs to the steps that read the graph.
void forks() {
    World w = world(12, 12);
    for (size_t i = 0; i + 1 < w.from.size(); ++i) w.raw.link("c" + std::to_string(i) + "+", "c" + std::to_string(i + 1) + "+");
    const State s = state(w.raw);
    Answer a;
    const stage::Done d = stage::ask(s, a, 1);
    expect(d.madeJoins + d.madeLinks == 0 && a.d.empty(), "no statement where the graph has a way on");
    expect(d.fork > 0, "the model would have been sure there, and says so");
}

// Two contigs begin with the same letters; only one of them follows. Pairs tell which, and the other one is never joined.
void repeat() {
    World w = world(13, 12);
    std::mt19937 r(5);
    const string other = random(r, 3000);
    // a contig that begins like contig 1 (which overlaps contig 0 by 25 letters) and goes on with letters of its own, which stand
    // somewhere else in the sample
    const string copy = w.raw.contigs[1].substr(0, 60) + other;
    w.raw.contig("copy", copy);
    w.raw.piece("copy", copy);
    { const auto behind = random(r, 2000); w.raw.genomes.push_back(random(r, 2000) + copy + behind); }
    w.raw.depth.push_back(12);
    const State s = state(w.raw);
    Answer a;
    stage::ask(s, a, 1);
    const int trap = static_cast<int>(w.raw.contigs.size()) - 1;
    bool joined = false;
    for (const Decision& x : a.d) joined = joined || (x.kind != Decision::Open && ((x.a >> 1) == trap || (x.b >> 1) == trap));
    expect(!joined, "the copy of a beginning is not joined to the contig before the other copy");
    expect(judge(w, a).wrong == 0, "and what is joined beside it stands so in the genome");
}

// A second copy of the end of contig 0, cut short where the overlap with contig 1 begins: by the letters contig 1 may follow either.
void secondCopy() {
    World w = world(15, 12);
    std::mt19937 r(6);
    const string& first = w.raw.contigs[0];
    const string stop = random(r, 1500) + first.substr(first.size() - 25 - 200, 200);
    w.raw.contig("stop", stop);
    w.raw.piece("stop", stop);
    { const auto behind = random(r, 2000); w.raw.genomes.push_back(random(r, 2000) + stop + behind); }
    w.raw.depth.push_back(12);
    const State s = state(w.raw);
    Answer a;
    const stage::Done d = stage::ask(s, a, 1);
    expect(d.third > 0, "an end that stops inside the text of another one, as its second copy, is seen");
    const int trap = static_cast<int>(w.raw.contigs.size()) - 1;
    bool joined = false;
    for (const Decision& x : a.d) joined = joined || (x.kind != Decision::Open && ((x.a >> 1) == trap || (x.b >> 1) == trap));
    expect(!joined && judge(w, a).wrong == 0, "the second copy is not joined, and what is joined beside it stands so in the genome");
}

// A second genome holds the beginning of contig 0 once more: its first 120 letters as they are, then every 50th letter another one. A
// contig of that genome stops just before it. The letters beyond its end are those of contig 0, and its molecules reach into contig 0: but
// the mates that lie there differ from it at letters they show well. They are not at home, so the pairs do not tie the two contigs.
// (Without that rule the stage joins them: checked when the test was written.)
void otherPlace() {
    World w = world(16, 12);
    std::mt19937 r(8);
    const string head = w.raw.contigs[0].substr(0, 700);
    string copy = head;
    for (size_t i = 120; i < copy.size(); i += 50) copy[i] = copy[i] == 'A' ? 'C' : 'A';
    const string before = random(r, 2500);
    w.raw.contig("before", before);
    w.raw.piece("before", before);
    { const auto behind = random(r, 2000); w.raw.genomes.push_back(random(r, 2000) + before + copy + behind); }
    w.raw.depth.push_back(12);
    const State s = state(w.raw);
    Answer a;
    const stage::Done d = stage::ask(s, a, 1);
    expect(d.strange > 0, "pairs with a read that is not at home on its contig are seen");
    const int trap = static_cast<int>(w.raw.contigs.size()) - 1;
    bool tied = false;
    for (const Decision& x : a.d) tied = tied || (x.kind != Decision::Open && ((x.a >> 1) == trap || (x.b >> 1) == trap));
    std::fprintf(stderr, "  another place: pairs with a read not at home %zu; the contig before the copy is %s\n", d.strange, tied ? "tied" : "left open");
    expect(!tied, "a contig is not tied to the copy of what follows it in another genome");
    expect(judge(w, a).wrong == 0, "and what is joined beside it stands so in the genome");
}

// The price is one value. A lower price (bold) makes every statement of the normal run and more; the same price, the same answer.
void bold() {
    const World w = world(14, 3);
    const State s = state(w.raw);
    Answer normal, cheap, dear;
    const stage::Done n = stage::ask(s, normal, 1);
    setenv("TESSERACT_EVIDENCE_PRICE", "5", 1);
    const stage::Done b = stage::ask(s, cheap, 1);
    setenv("TESSERACT_EVIDENCE_PRICE", "100000", 1);
    const stage::Done h = stage::ask(s, dear, 1);
    setenv("TESSERACT_EVIDENCE_PRICE", "100", 1);
    Answer stated;
    stage::ask(s, stated, 1);
    unsetenv("TESSERACT_EVIDENCE_PRICE");
    std::fprintf(stderr, "  price 100000: joins %zu, links %zu; 100: %zu, %zu; 5: %zu, %zu\n", h.madeJoins, h.madeLinks, n.madeJoins, n.madeLinks, b.madeJoins, b.madeLinks);
    expect(said(stated) == said(normal), "price 100 stated is the price when none is stated");
    expect(h.madeJoins <= n.madeJoins && n.madeJoins <= b.madeJoins, "the lower the price, the more joins");
    expect(h.madeJoins + h.madeLinks < b.madeJoins + b.madeLinks, "the price decides: from a very high to a very low one statements are added");
    const auto joins = [](const Answer& x) { std::set<std::pair<int, int>> o; for (const Decision& y : x.d) if (y.kind == Decision::Join) o.insert({std::min(y.a, y.b), std::max(y.a, y.b)}); return o; };
    const auto jn = joins(normal), jb = joins(cheap), jh = joins(dear);
    expect(std::includes(jn.begin(), jn.end(), jh.begin(), jh.end()) && std::includes(jb.begin(), jb.end(), jn.begin(), jn.end()), "a join made at a price is made at every lower price");
}

// A thin sample: one or two reads at a place.
void thin() {
    const World w = world(14, 3);
    const State s = state(w.raw);
    Answer a;
    stage::ask(s, a, 1);
    const Seen q = judge(w, a);
    std::fprintf(stderr, "  depth 3: joins %d, links %d, wrong %d; letters written %d, N %d, other than the genome %d\n", q.joins, q.links, q.wrong, q.letters, q.lettersN, q.lettersWrong);
    expect(q.wrong == 0, "thin: what is joined or linked are neighbours at that distance in the genome");
    // a letter that one read alone shows is as often wrong as the reads are (0.3 % here): the stage hands the text on, and the judgement of the
    // bases (base_certainty.h) writes such letters small or as N
    expect(q.lettersWrong * 100 <= q.letters, "thin: letters of single reads are wrong no more often than reads are");
    expect(q.joins + q.links > 0, "thin: places are found");
}

// TESSERACT_END_KINDS: 1 writes to the log what the kinds of ends would change and changes nothing; 2 changes it. Where most neighbours sit between dead
// ends nothing right is lost and nothing wrong is added; a sample whose graph has only one place with two dead ends is answered as before.
void kinds() {
    const auto asked = [](const State& s, const char* mode, Answer& a) {
        if (mode) setenv("TESSERACT_END_KINDS", mode, 1);
        const stage::Done d = stage::ask(s, a, 1);
        unsetenv("TESSERACT_END_KINDS");
        return d;
    };
    for (const double depth : {3.0, 12.0}) {
        const World w = world(14, depth);
        const State s = state(w.raw);
        Answer off, log, on;
        asked(s, nullptr, off);
        asked(s, "1", log);
        asked(s, "2", on);
        const Seen q0 = judge(w, off), q = judge(w, on);
        std::fprintf(stderr, "  depth %.0f, kinds of ends: joins %d, links %d before; %d, %d now, wrong %d\n", depth, q0.joins, q0.links, q.joins, q.links, q.wrong);
        expect(said(log) == said(off), "log only: the same statements");
        expect(q.wrong == 0 && q.lettersWrong * 100 <= q.letters, "kinds of ends: what is joined or linked are neighbours at that distance in the genome");
        expect(q.joins + q.links >= q0.joins + q0.links, "kinds of ends: no place fewer");
    }
    World few = world(14, 3);
    for (size_t i = 0; i + 1 < few.from.size(); ++i) if (i != 5) few.raw.link("c" + std::to_string(i) + "+", "c" + std::to_string(i + 1) + "+");
    const State s = state(few.raw);
    Answer off, on;
    asked(s, nullptr, off);
    asked(s, "2", on);
    expect(said(off) == said(on), "one place with two dead ends in the whole sample: the answer without the kinds");
}

// With --meta the state's texts hold N where a letter of one read is wrong more often than once in 100, and a thin end is one read
// deep: about every sixth letter of it. An overlap with one unknown letter is not seen. The caller hands the stage a second set of texts
// in which every letter that a read shows and none contradicts stands (`shown`): the stage reads its ends from them.
void shownTexts() {
    const World w = world(11, 12);
    const State whole = state(w.raw);
    Answer full;
    stage::ask(whole, full, 1);
    const Seen f = judge(w, full);
    Raw masked = w.raw;
    const size_t n = w.from.size();                                  // the chromosome behind them teaches the library and keeps its letters
    for (size_t c = 0; c < n; ++c) {
        string& t = masked.contigs[c];
        for (size_t i = 2; i < 60 && i < t.size(); i += 6) { t[i] = 'N'; t[t.size() - 1 - i] = 'N'; }
    }
    const State s = state(masked);
    expect(s.contigs.size() == whole.contigs.size(), "the masked state has the same contigs");
    Answer blindOne;
    const stage::Done b = stage::ask(s, blindOne, 1);
    const Seen q0 = judge(w, blindOne);
    const auto overlaps = [](const Seen& q) { return (q.byGap.count(-25) ? q.byGap.at(-25) : 0) + (q.byGap.count(-14) ? q.byGap.at(-14) : 0); };
    expect(b.lettersShown == -1, "without second texts the stage reads the state's");
    vector<string> shown;
    for (const auto& c : whole.contigs) shown.push_back(c.seq);
    Answer seeing;
    const stage::Done d = stage::ask(s, seeing, 1, {}, 1, &shown);
    const Seen q = judge(w, seeing);
    std::fprintf(stderr, "  every sixth letter of the ends unknown: joins %d (places that overlap %d), links %d; with the letters shown: joins %d (%d), links %d, wrong %d, "
                         "letters other than the genome %d; all letters known: joins %d (%d), links %d; letters only the shown texts hold %lld\n",
                 q0.joins, overlaps(q0), q0.links, q.joins, overlaps(q), q.links, q.wrong, q.lettersWrong, f.joins, overlaps(f), f.links, d.lettersShown);
    expect(d.lettersShown > 0, "the letters that only the shown texts hold are counted");
    expect(q.joins > q0.joins, "ends whose letters are shown are joined where the masked texts hide the overlap");
    expect(q.wrong == 0 && q.lettersWrong == 0, "shown letters: what is joined stands so in the genome, letter by letter");
    expect(overlaps(q) >= overlaps(f) - 1 && q.joins >= f.joins - 1, "with the letters shown the stage sees what it sees when the state knows them");
    // texts that do not fit are not used: another number, another length, a letter the state knows otherwise
    const auto same = [&](const vector<string>& texts, const char* what) {
        Answer x;
        const stage::Done r = stage::ask(s, x, 1, {}, 1, &texts);
        expect(r.lettersShown == -1 && said(x) == said(blindOne), what);
    };
    vector<string> fewer(shown.begin(), shown.end() - 1), shorter = shown, other = shown;
    shorter[0].pop_back();
    size_t at = 100;
    while (s.contigs[0].seq[at] == 'N') ++at;
    other[0][at] = other[0][at] == 'A' ? 'C' : 'A';
    same(fewer, "second texts of another number are not used");
    same(shorter, "a second text of another length is not used");
    same(other, "second texts with a letter that the state knows otherwise are not used");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    neighbours();
    forks();
    repeat();
    secondCopy();
    otherPlace();
    bold();
    thin();
    kinds();
    shownTexts();
    return v3r::finish("test_evidence_stage");
}
