// Genes as a witness (src/gene_model.h, src/gene_witness.h) on drawn genomes: a stop codon in the middle of a gene is told from the letter that keeps the
// gene, on either strand; the step on the uncertain places of a run and its rows; a text without genes makes the witness silent; TGA is no stop where genes go on behind it; two organisms; threads change nothing.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "../src/gene_model.h"
#include "gene_veto.h"
#include "../src/gene_witness.h"
#include "../src/steady_random.h"
#include "test_env.h"

using namespace ts::genes;
using std::string;
using std::vector;

namespace {
int checks = 0, failed = 0;
void expect(bool ok, const string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
const string kLetters = "ACGT";
string turnedText(const string& s) {
    string r(s.rbegin(), s.rend());
    for (char& c : r) c = kLetters[3 - kLetters.find(c)];
    return r;
}

struct Gene { size_t from, codons; bool left; };          // from: first letter of the start codon, on the strand of the genome from left to right
struct Genome { string text; vector<Gene> genes; };
// Genes of 150 to 450 codons, on either strand, 20 to 150 letters between them. Codons are drawn by `taste` (one weight per codon); with `recoded`, TGA is one.
Genome draw(std::mt19937& g, size_t length, const vector<double>& taste, bool recoded) {
    Genome x;
    double all = 0;
    for (const double w : taste) all += w;
    const auto codon = [&] {
        double at = ts::steady::uniform(g) * all;
        size_t i = 0;
        while (i + 1 < 64 && at >= taste[i]) at -= taste[i++];
        return string{kLetters[i >> 4], kLetters[i >> 2 & 3], kLetters[i & 3]};
    };
    const auto isStop = [&](const string& c) { return c == "TAA" || c == "TAG" || (c == "TGA" && !recoded); };
    while (x.text.size() < length) {
        for (uint32_t n = 20 + ts::steady::below(g, 130); n; --n) x.text += kLetters[ts::steady::below(g, 4)];
        const size_t codons = 150 + ts::steady::below(g, 300);
        string gene = "ATG";
        while (gene.size() < 3 * codons) { const string c = codon(); if (!isStop(c)) gene += c; }
        const uint32_t end = ts::steady::below(g, recoded ? 2 : 3);
        gene += end == 0 ? "TAA" : end == 1 ? "TAG" : "TGA";
        const bool left = ts::steady::below(g, 2);
        x.genes.push_back({x.text.size(), codons, left});
        x.text += left ? turnedText(gene) : gene;
    }
    return x;
}
vector<double> tasteOf(std::mt19937& g) {
    vector<double> t(64);
    for (double& w : t) { const double u = ts::steady::uniform(g); w = 0.02 + u * u * u; }
    return t;
}
// Places in the middle of genes: the genome's letter, and one that makes a stop there. Every other place gives the stop first.
vector<Place> stopsInGenes(const Genome& x, size_t text, vector<bool>& first) {
    vector<Place> p;
    for (const Gene& e : x.genes) {
        const size_t end = e.from + 3 * e.codons + 3;
        for (size_t c = e.codons / 3; c < e.codons; ++c) {
            // the codon from left to right on its own strand
            string own = e.left ? turnedText(x.text.substr(end - 3 * c - 3, 3)) : x.text.substr(e.from + 3 * c, 3);
            size_t at = 3;
            char stop = 0;
            for (size_t k = 0; k < 3 && at == 3; ++k) for (const char l : kLetters) {
                string s = own;
                s[k] = l;
                if (l != own[k] && (s == "TAA" || s == "TAG")) { at = k; stop = l; break; }
            }
            if (at == 3) continue;
            Place q;
            q.text = text;
            q.at = e.left ? end - 3 * c - 1 - at : e.from + 3 * c + at;
            const char real = x.text[q.at], wrong = e.left ? kLetters[3 - kLetters.find(stop)] : stop;
            const bool f = p.size() % 2;
            q.letters = f ? std::array<char, 2>{{real, wrong}} : std::array<char, 2>{{wrong, real}};
            p.push_back(q);
            first.push_back(f);
            break;
        }
    }
    return p;
}
bool same(const Heard& a, const Heard& b) {
    if (a.said.size() != b.said.size() || a.kinds != b.kinds || a.silent != b.silent || a.stops.bits != b.stops.bits || a.codons.bits != b.codons.bits) return false;
    for (size_t i = 0; i < a.said.size(); ++i) if (a.said[i].odds != b.said[i].odds || a.said[i].stop != b.said[i].stop) return false;
    return true;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    expect(stopCodon(3, 0, 0) == 0 && stopCodon(3, 0, 2) == 1 && stopCodon(3, 2, 0) == 2 && stopCodon(3, 2, 2) == -1 && stopCodon(4, 0, 0) == -1, "stop codons");
    expect(coded("ACgtNx", 1, 4) == Text({1, 2, 3, 4}) && turned({0, 1, 4, 3}) == Text({0, 4, 2, 3}), "letters as numbers");

    std::mt19937 g(11);
    const vector<double> taste = tasteOf(g);
    const Genome x = draw(g, 250000, taste, false);
    vector<bool> first;
    const vector<Place> places = stopsInGenes(x, 0, first);
    expect(places.size() > 150, "places to ask at");
    const vector<string> texts{x.text};
    {
        vector<Place> all = places;              // and a third letter at the same places, one that mostly makes no stop
        for (size_t i = 0; i < places.size(); ++i) {
            const char real = places[i].letters[first[i] ? 0 : 1], wrong = places[i].letters[first[i] ? 1 : 0];
            Place q = places[i];
            for (const char l : kLetters) if (l != real && l != wrong) q.letters = {{real, l}};
            all.push_back(q);
        }
        const size_t n = places.size();
        const Heard h = hear(texts, all, false, 2);
        size_t right = 0, stops = 0, sure = 0, spoke = 0;
        for (size_t i = 0; i < n; ++i) { right += h.said[i].odds != 0 && (h.said[i].odds > 0) == first[i]; stops += h.said[i].stop; sure += std::fabs(h.said[i].odds) > std::log(10); }
        for (size_t i = n; i < 2 * n; ++i) { expect(h.said[i].stop || h.said[i].odds == 0, "no stop in play: silent"); spoke += h.said[i].odds != 0; }
        std::printf("one organism: %zu places, stop in play at %zu, right %zu, 10 to 1 at %zu; test: %zu letters, %.3f bits, scale %.2f, %zu kinds [%s]\n", n, stops, right, sure, h.stops.places, h.stops.bits, h.stops.scale, h.kinds, h.silent.c_str());
        expect(h.silent.empty() && h.stops.holds() && h.stops.bits > 0.5, "the test on certain letters holds");
        expect(stops * 100 >= n * 95 && right * 100 >= n * 97 && sure * 100 >= n * 80, "the letter that keeps the gene is preferred, on both strands");
        expect(h.codons.places == 0, "codon use is not asked for");
        expect(spoke * 4 < n, "few of the other letters make a stop");
        const Heard c = hear(texts, all, true, 2);
        size_t good = 0, asked = 0;
        for (size_t i = n; i < 2 * n; ++i) { asked += c.said[i].odds != 0; good += c.said[i].odds > 0; }
        std::printf("codon use: %zu of %zu right; test: %zu letters, %.3f bits, scale %.2f\n", good, asked, c.codons.places, c.codons.bits, c.codons.scale);
        expect(c.codons.holds() && asked == n && good * 100 > asked * 60, "with codon use the frequent codon is preferred");
    }
    {   // the step on the uncertain places of a run: the record holds the letter that makes the stop, the reads are nearly even
        using ts::certainty::Action;
        using ts::certainty::Site;
        vector<string> records = texts;
        vector<Site> sites;
        const auto base = [](char c) { return kLetters.find(c); };
        for (size_t i = 0; i < places.size(); ++i) {
            const char real = places[i].letters[first[i] ? 0 : 1], wrong = places[i].letters[first[i] ? 1 : 0];
            Site y;
            y.position = places[i].at;
            y.written = i % 4 < 2 ? wrong : real;                       // ... of the record; the reads prefer the wrong one but for every fifth place
            y.best = i % 4 < 2 ? real : wrong;
            y.action = i % 3 ? Action::Mask : Action::Doubt;
            y.fragments = 1 + i % 2;                                    // two molecules, or two mates of one
            y.forWritten = y.forBest = 1;
            y.chance = {{0.01f, 0.01f, 0.01f, 0.01f}};
            y.chance[base(wrong)] = i % 5 ? 0.55f : 0.40f;
            y.chance[base(real)] = i % 5 ? 0.43f : 0.58f;
            if (i % 7 == 6) { y.fragments = 3; (y.written == wrong ? y.forWritten : y.forBest) = 2; }        // two molecules show the stop: it may be real
            if (i % 11 == 10) y.settled = true;
            records[0][y.position] = y.written;
            sites.push_back(y);
        }
        const vector<Site> before = sites;
        const Chosen c = choose(sites, records, false, 2);
        size_t changed = 0;
        for (size_t i = 0; i < sites.size(); ++i) {
            const char real = places[i].letters[first[i] ? 0 : 1], wrong = places[i].letters[first[i] ? 1 : 0], now = ts::certainty::likeliest(sites[i]), was = ts::certainty::likeliest(before[i]);
            const bool may = sites[i].fragments < 3 && !sites[i].settled;
            changed += sites[i].gene != 0;
            expect(may || (!sites[i].gene && now == was && sites[i].chance == before[i].chance), "a letter of two molecules, and a settled one, are not asked for");
            expect(now == was ? !sites[i].gene : sites[i].gene == 's' && was == wrong && now == real && sites[i].byReads == wrong && sites[i].readOdds >= 1 && sites[i].geneOdds > 1, "only a stop is changed, and into the other letter");
        }
        std::printf("the step: %zu places asked, %zu of %zu changed\n", c.heard.said.size(), changed, sites.size());
        expect(changed == c.byStop && c.byCodon == 0 && changed * 100 > sites.size() * 55, "most of the stops that one molecule shows are gone");
        // The files: one small letter instead of another, and a row that says why; the same in a turned text.
        size_t at = 0;
        while (at < sites.size() && !(sites[at].gene && sites[at].written == sites[at].byReads)) ++at;
        expect(at < sites.size(), "a letter of the record was changed");
        const Site& y = sites[at];
        string text = records[0].substr(y.position - 200, 400), back = turnedText(text);
        vector<Site> one{y};
        vector<string> rows;
        size_t low = 0;
        ts::certainty::applyMask(text, "c", records, one, 0, y.position - 200, &rows, 2, &low);
        expect(low == 1 && text[200] == static_cast<char>(ts::certainty::likeliest(y) + 32), "the letter of the gene stands, small");
        const string want = string("\treads ") + y.byReads + " ", then = string(":1, gene ") + ts::certainty::likeliest(y) + " ";
        expect(rows.size() == 1 && rows[0].rfind("c\t200\tgene_stop\t", 0) == 0 && rows[0].find(want) != string::npos && rows[0].find(then) != string::npos, "the row tells the letter of the reads and both odds: " + (rows.empty() ? "" : rows[0]));
        rows.clear();
        ts::certainty::applyMask(back, "c", records, one, 0, 0, &rows, 2, &low);
        const string turned = turnedText(string(1, y.byReads));
        expect(back[199] == static_cast<char>(turnedText(string(1, ts::certainty::likeliest(y)))[0] + 32) && rows.size() == 1 && rows[0].find("\treads " + turned + " ") != string::npos, "the same in a turned text");
    }
    {   // a guess that breaks a gene is taken back (src/isolate/gene_veto.h): every second place holds the wrong letter, which makes a stop
        vector<string> t = texts;
        vector<Doubtful> guess, sure;
        for (size_t i = 0; i < places.size(); ++i) {
            const char real = places[i].letters[first[i] ? 0 : 1], wrong = places[i].letters[first[i] ? 1 : 0], own = i % 2 ? real : wrong;
            t[0][places[i].at] = own;
            Doubtful d;
            d.at = places[i].at;
            for (size_t b = 0; b < 4; ++b) d.chance[b] = kLetters[b] == own ? 0.88 : 0.04;
            guess.push_back(d);
            for (size_t b = 0; b < 4; ++b) d.chance[b] = kLetters[b] == own ? 1 - 3e-7 : 1e-7;
            sure.push_back(d);
        }
        // The stop codons that end the genes, three small letters each: these are right.
        const size_t inside = guess.size();
        for (const Gene& e : x.genes) for (size_t k = 0; k < 3; ++k) {
            Doubtful d;
            d.at = e.left ? e.from + k : e.from + 3 * e.codons + k;
            for (size_t b = 0; b < 4; ++b) d.chance[b] = kLetters[b] == t[0][d.at] ? 0.97 : 0.01;
            guess.push_back(d);
        }
        const Veto v = veto(t, guess, 2);
        size_t good = 0, bad = 0, ends = 0;
        for (const Broken& b : v.broken) {
            ++(b.letter >= inside ? ends : b.letter % 2 ? bad : good);
            expect(b.stop > 1 && b.gene > 1 && b.reads > 1, "a letter that the reads prefer and the gene does not");
        }
        std::printf("the veto: %zu of %zu wrong stops taken back, %zu right letters, %zu of %zu true ends\n", good, (inside + 1) / 2, bad, ends, x.genes.size());
        expect(good * 100 >= (inside + 1) / 2 * 95 && bad == 0, "a small letter that ends a gene in its middle is taken back, one that does not is left");
        expect(ends * 50 <= x.genes.size(), "the stop at the end of a gene stays");
        const size_t few = veto(t, sure, 2).broken.size();
        expect(few * 4 < good, "a letter that the reads are sure of is left: a gene can be broken");
        const Veto one = veto(t, guess, 1);
        bool alike = one.broken.size() == v.broken.size() && one.stops == v.stops;
        for (size_t i = 0; alike && i < one.broken.size(); ++i) alike = one.broken[i].letter == v.broken[i].letter && one.broken[i].stop == v.broken[i].stop;
        expect(alike, "threads change nothing");

        // One stop, three small letters: one N. The most doubtful letter of the three.
        vector<Doubtful> three;
        const Broken* clear = nullptr;
        for (const Broken& b : v.broken) if (b.letter < inside && places[b.letter].at > 2000 && (!clear || b.stop > clear->stop)) clear = &b;
        expect(clear, "a stop that is taken back");
        const size_t at = clear ? clear->letter : 0;
        for (size_t p = places[at].at - 2; p <= places[at].at + 2; ++p) {
            Doubtful d;
            d.at = p;
            for (size_t b = 0; b < 4; ++b) d.chance[b] = p == places[at].at ? 0.04 : 0.02;
            d.chance[kLetters.find(t[0][p])] = p == places[at].at ? 0.88 : 0.94;
            three.push_back(d);
        }
        const Veto w = veto(t, three, 2);
        expect(w.broken.size() == 1 && w.broken[0].letter == 2, "one N for one stop, on its most doubtful letter");

        // The places of a run: what is shown, on both strands, and what is left alone.
        using ts::certainty::Action;
        using ts::certainty::Site;
        ::setenv("TESSERACT_SMALL_LETTERS", "2", 1);
        vector<Site> sites;
        for (size_t i = 0; i < inside; i += 2) {
            Site y;
            y.position = places[i].at;
            y.written = y.best = t[0][y.position];
            y.fragments = y.forWritten = y.forBest = 1;
            y.action = Action::Mask;
            y.wrong = 0.12;
            if (i % 10 == 2) { y.action = Action::Doubt; y.oneMolecule = true; }        // of the second layer
            if (i % 10 == 4) { y.written = 'N'; for (const char l : kLetters) if (l != y.best && y.written == 'N') y.written = l; }      // the record holds another letter than the reads
            if (i % 10 == 6) y.closed = true;                                           // two molecules agreed: a capital
            if (i % 10 == 8) y.otherGenome = 'A';
            y.chance = {{0.04f, 0.04f, 0.04f, 0.04f}};
            y.chance[kLetters.find(y.best)] = 0.88f;
            if (y.written != y.best) t[0][y.position] = y.written;
            sites.push_back(y);
        }
        const Veto r = takeBack(sites, t, 2);
        size_t taken = 0, may = 0;
        for (size_t i = 0; i < sites.size(); ++i) {
            const size_t kind = 2 * i % 10;
            may += kind < 6;
            taken += sites[i].gene == 'n';
            expect(kind < 6 || !sites[i].gene, "capitals and letters of two genomes are not touched");
        }
        std::printf("... of %zu small letters of a run %zu\n", may, taken);
        expect(taken == r.broken.size() && taken * 100 >= may * 90, "every kind of small letter can be taken back");
        for (size_t k = 0; k < 6; k += 2) {
            size_t i = k / 2;
            while (i < sites.size() && sites[i].gene != 'n') i += 5;
            expect(i < sites.size(), "one of each kind");
            if (i >= sites.size()) break;
            const Site& y = sites[i];
            const vector<Site> only{y};
            string text = t[0].substr(y.position - 200, 400), back = turnedText(text), edge = t[0].substr(y.position, 300);
            vector<string> rows;
            size_t low = 0;
            const size_t n = ts::certainty::applyMask(text, "c", t, only, 0, y.position - 200, &rows, 2, &low);
            expect(n == 1 && low == 0 && text[200] == 'N', "N, and no small letter");
            const string begins = string("c\t200\tbreaks_gene\t") + y.best + "\tN\t0.", ends_ = string("\t1\t1\t0\treads ") + y.best + " 7.33:1, gene against it ";
            expect(rows.size() == 1 && rows[0].rfind(begins, 0) == 0 && rows[0].find(ends_) != string::npos, "the row keeps the letter: " + (rows.empty() ? "" : rows[0]));
            rows.clear();
            ts::certainty::applyMask(back, "c", t, only, 0, 0, &rows, 2, &low);
            expect(back[199] == 'N' && rows.size() == 1 && rows[0].find("\tbreaks_gene\t" + turnedText(string(1, y.best)) + "\t") != string::npos, "the same in a turned text");
            rows.clear();
            ts::certainty::applyMask(edge, "c", t, only, 0, y.position, &rows, 2, &low);
            expect(edge[0] == static_cast<char>(y.best + 32) && rows.size() == 1 && rows[0].find("breaks_gene") == string::npos, "a sequence does not begin with N: the letter stays small there");
            string steps = t[0].substr(y.position - 200, 400);
            vector<Site> bare{y};
            bare[0].gene = 0;
            string plain = steps;
            ts::certainty::applyMask(steps, "c", t, only, 0, y.position - 200, nullptr, ts::certainty::kForSteps);
            ts::certainty::applyMask(plain, "c", t, bare, 0, y.position - 200, nullptr, ts::certainty::kForSteps);
            expect(steps == plain, "the steps before see what they saw");
        }
        ::unsetenv("TESSERACT_SMALL_LETTERS");
        expect(veto(t, {}, 2).broken.empty(), "no small letter: nothing is asked");
    }
    {
        const Heard none = hear(texts, {}, true, 2);
        expect(none.said.empty() && !none.silent.empty() && none.letters == 0, "no place: nothing is learned");
    }
    {   // letters without genes
        string s;
        for (int i = 0; i < 200000; ++i) s += kLetters[ts::steady::below(g, 4)];
        vector<Place> p;
        for (size_t i = 1000; i < 199000; i += 1000) p.push_back({0, i, {{s[i], s[i] == 'A' ? 'C' : 'A'}}});
        const Heard h = hear({s}, p, true, 2);
        size_t spoke = 0;
        for (const Said& q : h.said) spoke += q.odds != 0;
        std::printf("no genes: %zu of %zu spoken; stops %zu letters, %.4f bits (least %.4f), codons %.4f (least %.4f) [%s]\n", spoke, p.size(), h.stops.places, h.stops.bits, h.stops.least, h.codons.bits, h.codons.least, h.silent.c_str());
        expect(!h.silent.empty() && spoke == 0, "no gain in the test: silent, with a reason");
    }
    {   // contigs that are too short
        vector<string> s;
        for (size_t i = 0; i < 100; ++i) s.push_back(x.text.substr(i * 1000, 1000));
        const Heard h = hear(s, {{0, 500, {{'A', 'C'}}}}, true, 2);
        expect(!h.silent.empty() && h.said[0].odds == 0, "short contigs only: silent");
    }
    {   // TGA is an amino acid
        std::mt19937 d(12);
        vector<double> t = tasteOf(d);
        for (size_t i = 0; i < 64; ++i) t[i] *= std::pow(0.4, ((i >> 4) % 3 != 0) + ((i >> 2 & 3) % 3 != 0) + ((i & 3) % 3 != 0));     // many A and T, as in Mycoplasma
        t[3 << 4 | 2 << 2] = 0.12;                 // one codon in sixty: tryptophan
        const Genome m = draw(d, 300000, t, true);
        vector<bool> f;
        const vector<Place> p = stopsInGenes(m, 0, f);
        vector<Place> tga;                       // TGA of a gene against TGG
        for (const Gene& e : m.genes) if (!e.left) for (size_t c = 60; c + 60 < e.codons; ++c) if (m.text.compare(e.from + 3 * c, 3, "TGA") == 0) { tga.push_back({0, e.from + 3 * c + 2, {{'A', 'G'}}}); break; }
        vector<Place> all = p;
        all.insert(all.end(), tga.begin(), tga.end());
        const Heard h = hear({m.text}, all, false, 2);
        size_t right = 0, spoke = 0;
        for (size_t i = 0; i < p.size(); ++i) right += h.said[i].odds != 0 && (h.said[i].odds > 0) == f[i];
        for (size_t i = p.size(); i < all.size(); ++i) spoke += h.said[i].stop;
        std::printf("TGA an amino acid: recoded %zu, TAA and TAG right at %zu of %zu, TGA taken for a stop at %zu of %zu [%s]\n", h.recoded, right, p.size(), spoke, tga.size(), h.silent.c_str());
        expect(h.recoded == h.kinds && right * 100 >= p.size() * 95 && tga.size() > 50 && spoke * 50 < tga.size(), "TGA is no stop where genes go on behind it, the other two are");
    }
    {   // two organisms with other codons
        std::mt19937 d(13);
        vector<double> a = tasteOf(d), b = tasteOf(d);
        const Genome u = draw(d, 400000, a, false), v = draw(d, 400000, b, false);
        vector<string> s;
        for (const Genome* o : {&u, &v}) for (size_t i = 0; i + 20000 <= o->text.size(); i += 20000) s.push_back(o->text.substr(i, 20000));
        vector<Place> p;
        for (size_t i = 0; i < s.size(); ++i) for (size_t at = 3000; at < 17000; at += 1000) p.push_back({i, at, {{s[i][at], s[i][at] == 'A' ? 'C' : 'A'}}});
        const Heard h = hear(s, p, true, 2);
        std::printf("two organisms: %zu kinds, codon use %.3f bits [%s]\n", h.kinds, h.codons.bits, h.silent.c_str());
        expect(h.kinds >= 2 && h.codons.holds(), "two organisms make two kinds or more");
        expect(same(h, hear(s, p, true, 1)), "threads change nothing with several kinds");
    }
    std::printf("test_gene_witness: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
