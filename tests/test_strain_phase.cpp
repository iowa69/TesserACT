// The chain of two genomes (src/strain_phase.h) on drawn chains where the truth is known: how often a pairing is
// given, and how often a given one is wrong. The bar is the one of the engine, 100 to 1.
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

#include "steady_draws.h"
#include "strain_phase.h"

using namespace ts;
using strainphase::Chain;
using strainphase::Model;
using strainphase::Verdict;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
std::mt19937 rng(23);
double count(double m) { return m > 0 ? draws::poisson_distribution<int>(m)(rng) : 0; }
double unit() { return static_cast<double>(rng() >> 5) / 134217728.0; }

struct Drawn { std::vector<Chain> chains; std::vector<std::vector<char>> same; };
// n chains of `places` shared pieces; a share `reach` of the pieces is short enough for templates (`ties` of them on average)
Drawn draw(int n, int places, double deep, double thin, double reach, double ties, double reads, double spread = 0.0) {
    Drawn d;
    for (int c = 0; c < n; ++c) {
        Chain ch;
        std::vector<char> same;
        std::vector<int> turn;
        for (int j = 0; j <= places; ++j) {
            strainphase::Side s;
            turn.push_back(static_cast<int>(rng() & 1));
            for (int q = 0; q < 2; ++q) {
                double m = (q == turn.back() ? deep : thin);
                if (spread > 0) m *= draws::gamma_distribution<double>(1 / spread, spread)(rng);
                s.reads[q] = reads;
                s.depth[q] = count(m * reads) / reads;
            }
            ch.sides.push_back(s);
        }
        for (int i = 0; i < places; ++i) {
            const bool eq = turn[static_cast<size_t>(i)] == turn[static_cast<size_t>(i) + 1];
            same.push_back(eq);
            strainphase::Site t;
            if (unit() < reach) { (eq ? t.same : t.swapped) = count(ties); (eq ? t.swapped : t.same) = count(ties * 0.01); }
            ch.sites.push_back(t);
        }
        d.chains.push_back(std::move(ch));
        d.same.push_back(std::move(same));
    }
    return d;
}
struct Score { int given = 0, wrong = 0, all = 0; };
Score judge(const Drawn& d, const Model& m) {
    Score s;
    const auto v = strainphase::solve(d.chains, m, 4);
    for (size_t c = 0; c < v.size(); ++c) for (size_t i = 0; i < v[c].size(); ++i) {
        ++s.all;
        if (std::max(v[c][i].same, v[c][i].swapped) < 100.0 / 101) continue;
        ++s.given;
        s.wrong += (v[c][i].same > v[c][i].swapped) != static_cast<bool>(d.same[c][i]);
    }
    return s;
}
void one(const char* what, const Drawn& d, double least, double most = 1.0) {
    const Model m = strainphase::learn(d.chains, 4);
    const Score s = judge(d, m);
    std::printf("  %-66s given %5d of %5d, wrong %d (spread %.4f mixed %.3f noise %.4f odd %.4f drift %.4f)\n", what, s.given, s.all, s.wrong, m.spread, m.mixed[0], m.noise, m.odd, m.drift);
    expect(s.given >= least * s.all && s.given <= most * s.all, std::string(what) + ": share given");
    expect(s.wrong <= 0.01 * s.given + 3 * std::sqrt(0.01 * s.given) + 0.5, std::string(what) + ": wrong ones");
}

}  // namespace

int main() {
    one("24x and 36x, half of the pieces in reach", draw(60, 40, 12.6, 8.4, 0.5, 8, 2.2), 0.56);
    one("24x and 36x, three of four pieces in reach", draw(60, 40, 12.6, 8.4, 0.75, 8, 2.2), 0.80);
    one("20x and 60x, few pieces in reach", draw(60, 40, 21, 7, 0.05, 8, 2.2), 0.75);
    one("20x and 60x, not one template: how often a piece is mixed is unknown", draw(60, 40, 21, 7, 0.0, 0, 2.2), 0.0, 0.0);
    one("equal depths, pairs reach nothing: the depth has nothing to say", draw(60, 40, 12, 12, 0.0, 0, 2.2), 0.0, 0.02);
    one("equal depths, half in reach: only those with pairs", draw(60, 40, 12, 12, 0.5, 8, 2.2), 0.40, 0.55);
    one("24x and 36x, uneven library", draw(60, 40, 12.6, 8.4, 0.5, 8, 2.2, 0.05), 0.50);
    one("equal depths, uneven library, no pairs", draw(60, 40, 12, 12, 0.0, 0, 2.2, 0.05), 0.0, 0.02);
    one("single places between long arms, 24x and 36x", draw(600, 1, 12.6, 8.4, 0.05, 8, 40), 0.70);
    one("single places between short arms, 24x and 36x", draw(600, 1, 12.6, 8.4, 0.05, 8, 2.2), 0.0, 0.4);

    // Isolates: two copies of equal depth in one genome, and an arm without a word of its own. Its reads leave no template, so the
    // pair seen beside it may be all there is, or a third copy goes from the silent arm to the arm that is seen.
    {
        int given[2] = {0, 0}, wrong[2] = {0, 0}, silent = 0, seen = 0, seenGiven = 0;
        for (int sample = 0; sample < 20; ++sample) {
            std::vector<Chain> chains;
            std::vector<int> third, blind;
            for (int c = 0; c < 60; ++c) {
                const bool quiet = unit() < 0.4, more = unit() < 0.25;   // a third copy may pass at any place
                const double one = 35;
                Chain ch;
                ch.sides.resize(2);
                for (int e = 0; e < 2; ++e) for (int q = 0; q < 2; ++q) {
                    const double m = one * (more && q != e ? 2 : 1);        // it enters by arm 1 and leaves by arm 0
                    ch.sides[static_cast<size_t>(e)].reads[q] = 5;
                    ch.sides[static_cast<size_t>(e)].depth[q] = count(m * draws::gamma_distribution<double>(100, 0.01)(rng) * 5) / 5;
                }
                strainphase::Site t;
                t.same = count(quiet ? 25 : 50);                         // quiet: arm 1 before the piece shows nothing
                t.swapped = count(more && !quiet ? 25 : 0.1);
                if (quiet) t.unseen[0] = t.unseen[1] = 0.5;
                ch.sites.push_back(t);
                chains.push_back(ch);
                third.push_back(more);
                blind.push_back(quiet);
            }
            for (int aware = 0; aware < 2; ++aware) {
                std::vector<Chain> asked = chains;
                if (!aware) for (Chain& c : asked) c.sites[0].unseen[0] = c.sites[0].unseen[1] = 0;
                const auto v = strainphase::solve(asked, strainphase::learn(asked, 4), 4);
                for (size_t c = 0; c < v.size(); ++c) {
                    const bool sure = std::max(v[c][0].same, v[c][0].swapped) >= 100.0 / 101;
                    if (!blind[c]) { if (aware) { ++seen; seenGiven += sure; expect(!(sure && third[c]), "a third copy that shows is never cut"); } continue; }
                    silent += aware;
                    given[aware] += sure;
                    wrong[aware] += sure && third[c];
                }
            }
        }
        std::printf("  silent arms, equal depths: %d places; told so: given %d, wrong %d; not told: given %d, wrong %d; arms that show: given %d of %d\n",
                    silent, given[1], wrong[1], given[0], wrong[0], seenGiven, seen);
        expect(wrong[1] <= 0.01 * given[1] + 3 * std::sqrt(0.01 * given[1]) + 0.5, "nothing is cut on the silence of an arm that cannot speak");
        expect(seenGiven > 0.4 * seen, "where all arms show, the pairs still decide");
        // Such a place of a real genome (rRNA, K. pneumoniae), under the values learned there: 51x and 261x go in, 179x and 136x come out,
        // 75 templates tie the first to the last, and the 261x arm cannot show any. Its depth fits only if it feeds both.
        Chain r;
        r.sides.resize(2);
        r.sides[0].depth[0] = 51.1; r.sides[0].depth[1] = 261.5; r.sides[1].depth[0] = 178.9; r.sides[1].depth[1] = 136.5;
        r.sides[0].reads[0] = r.sides[0].reads[1] = 3.4; r.sides[1].reads[0] = 2.9; r.sides[1].reads[1] = 1.1;
        r.sites.push_back({0, 75, 0, {0, 0}});
        Model m;
        m.spread = 0.0087; m.noise = 0.0035; m.odd = 0.32; m.drift = 0.0001; m.mixed[0] = 0.109; m.mixed[1] = 0.354; m.mixed[2] = 0.341;
        const double before = strainphase::solve({r}, m, 1)[0][0].swapped;
        r.sites[0].unseen[0] = r.sites[0].unseen[1] = 0.5;
        const double now = strainphase::solve({r}, m, 1)[0][0].swapped;
        std::printf("  the rRNA place: %.4f without the knowledge that an arm is silent, %.4f with it\n", before, now);
        expect(before >= 100.0 / 101 && now < 100.0 / 101, "the rRNA place is left whole");
    }

    // across unsure places: the pairing of the two ends of a bridge must be right, whatever lies in between
    {
        int spanned = 0, inside = 0, wrong = 0, left = 0, all = 0, plain = 0;
        double stated[2] = {0, 0}, truly[2] = {0, 0}, sides[2] = {0, 0};       // sides inside, those said to be right with 95 % and the others
        for (const double reach : {0.5, 0.05}) {
            const Drawn e = draw(80, 40, 12.6, 8.4, reach, 8, 3.5);
            const Model m = strainphase::learn(e.chains, 4);
            std::vector<std::vector<double>> open;
            for (const Chain& c : e.chains) { open.emplace_back(c.sides.size(), 1.0); open.back()[7] = -1; }
            const auto found = strainphase::bridges(e.chains, m, open, 100.0 / 101, 4);
            plain += judge(e, m).given;
            for (size_t c = 0; c < found.size(); ++c) {
                all += 40;
                size_t end = 0;
                for (const auto& b : found[c]) {
                    expect(b.from >= end && b.to > b.from && b.swapped.size() == b.to - b.from, "bridges follow one another");
                    expect(!(b.from < 7 && b.to > 7), "a side that must not lie inside does not");
                    end = b.to;
                    bool said = false, is = false;
                    expect(b.wrong.size() + 1 == b.to - b.from, "one chance for every side inside");
                    for (size_t i = b.from; i < b.to; ++i) {
                        said = said != (b.swapped[i - b.from] != 0);
                        is = is != (e.same[c][i] == 0);
                        if (i + 1 == b.to) break;
                        const double w = b.wrong[i - b.from];
                        expect(w >= 0 && w <= 0.6, "the likelier letter is taken");
                        stated[w > 0.05] += w; truly[w > 0.05] += said != is; ++sides[w > 0.05];
                    }
                    ++spanned;
                    inside += static_cast<int>(b.to - b.from) - 1;
                    left += static_cast<int>(b.to - b.from);
                    wrong += said != is;
                }
            }
        }
        std::printf("  bridges: %d over %d of %d places (alone sure: %d), %d sides left open inside, wrong %d\n", spanned, left, all, plain, inside, wrong);
        expect(left > plain, "bridges join more than single places do");
        for (int q = 0; q < 2; ++q) {
            std::printf("  letters inside, %s: %.0f, said to be wrong %.1f, wrong %.0f\n", q ? "unsure" : "clear", sides[q], stated[q], truly[q]);
            expect(sides[q] > 0 && std::fabs(truly[q] - stated[q]) <= 4 * std::sqrt(stated[q]) + 1, "the stated chance of the letters inside a bridge is true");
        }
        expect(wrong <= 0.01 * spanned + 3 * std::sqrt(0.01 * spanned) + 0.5, "wrong bridges");
        const Drawn e = draw(60, 40, 12, 12, 0.0, 0, 3.5);
        const auto none = strainphase::bridges(e.chains, strainphase::learn(e.chains, 4), std::vector<std::vector<double>>(60, std::vector<double>(41, 1.0)), 100.0 / 101, 4);
        size_t n = 0;
        for (const auto& c : none) n += c.size();
        expect(n == 0, "equal depths and no templates: no bridge");
    }

    // a third path through the piece: all four ties are seen, nothing may be given
    Drawn d = draw(60, 40, 12.6, 8.4, 0.5, 8, 2.2);
    for (auto& c : d.chains) c.sites[20] = {9, 8};
    const Model four = strainphase::learn(d.chains, 4);
    const auto v = strainphase::solve(d.chains, four, 4);
    int split = 0;
    std::printf("  four paths at one place of forty: mixed %.3f noise %.4f odd %.4f spread %.4f, first: %.4f %.4f %.4f\n", four.mixed[0], four.noise, four.odd, four.spread, v[0][20].same, v[0][20].swapped, v[0][20].mixed);
    for (const auto& c : v) split += std::max(c[20].same, c[20].swapped) > 100.0 / 101;
    expect(split == 0, "a piece with four paths is left whole");
    // the same answer whatever the number of threads and the order of the arms
    const Model m = strainphase::learn(d.chains, 1);
    const auto a = strainphase::solve(d.chains, m, 1), b = strainphase::solve(d.chains, m, 7);
    bool equal = true;
    for (size_t c = 0; c < a.size(); ++c) for (size_t i = 0; i < a[c].size(); ++i) equal = equal && a[c][i].same == b[c][i].same;
    expect(equal, "one thread and seven say the same");
    Drawn t = d;
    for (auto& c : t.chains) { std::swap(c.sides[5].depth[0], c.sides[5].depth[1]); std::swap(c.sites[4].same, c.sites[4].swapped); std::swap(c.sites[5].same, c.sites[5].swapped); }
    const auto w = strainphase::solve(t.chains, m, 4);
    double off = 0;
    for (size_t c = 0; c < a.size(); ++c) off = std::max({off, std::fabs(a[c][4].same - w[c][4].swapped), std::fabs(a[c][5].same - w[c][5].swapped), std::fabs(a[c][7].same - w[c][7].same)});
    expect(off < 1e-9, "the order of the two arms does not matter");

    // How many templates there are. Depths alone make this pairing sure; whether the templates it should leave are there says more.
    {
        const Model even = strainphase::learn(d.chains, 4, 6.0);
        auto sure = [&](double seen, double expected, const Model& x) {
            Chain c;
            strainphase::Side s;
            s.depth[0] = 40; s.depth[1] = 12; s.reads[0] = s.reads[1] = 30;
            c.sides = {s, s};
            strainphase::Site p;
            p.same = seen;
            p.expected[0] = p.expected[1] = expected;
            c.sites = {p};
            return strainphase::solve({c}, x, 1)[0][0].same;
        };
        const double alone = sure(0, 0, even), silent = sure(0, 20, even), few = sure(0, 0.3, even), all = sure(18, 20, even), one = sure(1, 20, even);
        std::printf("  silence: nothing expected %.4f, 0.3 expected %.4f, 20 expected and none seen %.4f, one seen %.4f, 18 seen %.4f\n", alone, few, silent, one, all);
        expect(alone > 100.0 / 101, "two clear depths make a pairing sure");
        expect(few > 100.0 / 101, "silence says nothing where nothing was to be heard");
        expect(silent < 0.9, "many templates expected and none seen: the pairing is not believed");
        expect(one < 100.0 / 101, "one of twenty is not enough either");
        expect(all > alone, "as many as expected: surer than before");
        Model plain = even;
        plain.even = 0;
        expect(sure(0, 20, plain) == sure(0, 0, plain), "without the spread of the counts their number is not judged");
    }

    // Templates that go from an arm into the inside of the piece. None where eight are due speak against it, half of them do not; that all are there
    // is no proof of two genomes and changes nothing.
    {
        const double none = strainphase::notInside(0, 8, 0.02, 8), half = strainphase::notInside(4, 8, 0.02, 8), full = strainphase::notInside(8, 8, 0.02, 8);
        std::printf("  inside: 0 of 8 speak against it by %.1f, 4 by %.1f, 8 by %.1f\n", none, half, full);
        expect(none > std::log(100.0) && half == 0 && full == 0, "only silence speaks, and never for it");
        expect(strainphase::notInside(0, 0.3, 0.02, 8) < 0.5 && strainphase::notInside(0, 0, 0.02, 8) == 0, "nothing due: nothing said");
        const Model x = strainphase::learn(d.chains, 4);
        Chain c;
        strainphase::Side s;
        s.depth[0] = 40; s.depth[1] = 12; s.reads[0] = s.reads[1] = 30;
        c.sides = {s, s};
        c.sites = {strainphase::Site()};
        const double before = strainphase::solve({c}, x, 1)[0][0].same;
        c.sites[0].against = 2 * none;
        expect(before > 100.0 / 101 && strainphase::solve({c}, x, 1)[0][0].same < 0.5, "two arms that do not go in: the depths no longer decide");
        std::vector<Chain> odd = d.chains;
        for (size_t i = 0; i < odd.size(); i += 3) odd[i].sites[0].against = none;
        const Model y = strainphase::learn(odd, 4);
        expect(y.evidence == x.evidence && y.mixed[0] == x.mixed[0] && y.noise == x.noise, "what is learned stays what it was: the evidence speaks for its own place");
    }

    // Copies of a repeat instead of two genomes: one goes in by one arm and five by the other. The depths of both sides fit one another as if two
    // genomes passed; the templates, where a piece is short enough for any, show that all go on by either arm. That has to be learned from
    // those and hold for the pieces that no template reaches across.
    {
        Drawn d = draw(60, 40, 16, 10, 0.5, 8, 3);
        const size_t genomes = d.chains.size();
        const int clean = judge(d, strainphase::learn(d.chains, 4)).given;
        for (int c = 0; c < 400; ++c) {
            Chain ch;
            for (int j = 0; j < 2; ++j) {
                strainphase::Side s;
                s.reads[0] = s.reads[1] = 3;
                s.depth[0] = count(12 * 3.0) / 3; s.depth[1] = count(60 * 3.0) / 3;
                ch.sides.push_back(s);
            }
            strainphase::Site t;
            if (c % 2) { t.same = 1 + count(6); t.swapped = 1 + count(3); }
            ch.sites.push_back(t);
            d.chains.push_back(std::move(ch));
        }
        const Model m = strainphase::learn(d.chains, 4);
        Model blind = m;
        blind.uneven = 0;
        const auto given = [&](const Model& x, bool copies) {
            const auto v = strainphase::solve(d.chains, x, 4);
            int n = 0;
            for (size_t c = copies ? genomes : 0; c < (copies ? v.size() : genomes); ++c) for (const Verdict& q : v[c]) n += std::max(q.same, q.swapped) > 100.0 / 101;
            return n;
        };
        const int copies = given(m, true), two = given(m, false), before = given(blind, true), places = static_cast<int>(genomes) * 40;
        std::printf("  copies of a repeat: uneven %.2f mixed %.4f, given %d of 400 (unequal arms not asked: %d), two genomes %d of %d (without the copies %d)\n", m.uneven, m.mixed[0], copies, before, two, places, clean);
        expect(copies == 0, "copies of a repeat are not taken for two genomes");
        expect(before >= 150, "by the depths alone they would be");
        expect(two > 0.95 * clean, "two genomes are followed as before");
        const Model off = strainphase::learn(d.chains, 4, 0, false);
        const int plain = given(off, false);
        std::printf("  without TESSERACT_STRAIN_UNEQUAL: mixed %.4f, two genomes %d instead of %d, copies %d\n", off.mixed[0], plain, two, given(off, true));
        expect(!off.unequal && off.uneven == 0 && plain < 0.8 * two, "without the switch one share stands for all pieces, and the two genomes lose pairings to the copies");
        const Model none = strainphase::learn(draw(60, 40, 40, 6, 0.5, 8, 3).chains, 4);
        std::printf("  two genomes as unequal, no copies: uneven %.2f mixed %.4f\n", none.uneven, none.mixed[0]);
        expect(none.mixed[0] < 0.01 && none.uneven < 0.5, "unequal genomes alone are no copies");
    }

    std::printf("strain phase: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
