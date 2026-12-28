// Made-up samples for the solver of contig ends: molecules are rows of named pieces, the graph has the pieces and their links, contigs
// hold one piece or several. Everything the solver is asked with is made from the reads by the engine's own state maker. The judge
// writes every chain of joins out base by base and looks for it in the molecules.
#pragma once
#include "end_solver.h"
#include "steady_draws.h"
#include "test_v3_resolve_util.h"

#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <set>

namespace samples {

using namespace ts::endstate;
using ts::oneplace::Graph;
using ts::oneplace::Pair;
using ts::oneplace::PairSource;

inline string random(std::mt19937& r, int n) { string t(n, 'A'); for (char& c : t) c = "ACGT"[r() & 3]; return t; }

// What the assembler would hand over, and what it does not know: the molecules.
struct Raw {
    vector<string> names, contigs;
    vector<char> closed;
    std::map<string, int> segment;
    Graph graph;
    vector<string> genomes;                                   // the molecules
    vector<double> depth;                                     // of reads, by molecule
    struct Hole { int genome, lo, hi; double keep; };         // hardly any read here
    vector<Hole> holes;
    int readLength = 150, insert = 350, spread = 60;
    double error = 0.003;
    unsigned seed = 1;

    void contig(const string& name, const string& text) { names.push_back(name); contigs.push_back(text); closed.push_back(0); }
    void piece(const string& name, const string& text) {
        segment[name] = static_cast<int>(graph.seq.size());
        graph.seq.push_back(text);
        graph.depth.push_back(1);
        graph.out.resize(2 * graph.seq.size());
    }
    int oriented(const string& n) const { return 2 * segment.at(n.substr(0, n.size() - 1)) + (n.back() == '-'); }
    void link(const string& from, const string& to) {         // "a+", "b-"
        const int x = oriented(from), y = oriented(to);
        auto add = [&](int a, int b) { auto& o = graph.out[a]; if (std::find(o.begin(), o.end(), b) == o.end()) o.push_back(b); };
        add(x, y);
        add(y ^ 1, x ^ 1);
    }
    void unlink(const string& from, const string& to) {
        const int x = oriented(from), y = oriented(to);
        auto rm = [&](int a, int b) { auto& o = graph.out[a]; o.erase(std::remove(o.begin(), o.end(), b), o.end()); };
        rm(x, y);
        rm(y ^ 1, x ^ 1);
    }
    void swapContigs(int a, int b) { std::swap(names[a], names[b]); std::swap(contigs[a], contigs[b]); std::swap(closed[a], closed[b]); }
    // a molecule and a contig of its own that teach the library
    void chromosome(double reads) {
        std::mt19937 r(977);
        const string t = random(r, 60000);
        genomes.push_back(t);
        depth.push_back(reads);
        contig("chromosome", t);
        piece("chromosome", t);
    }
    std::shared_ptr<vector<Pair>> sequence() const {
        auto out = std::make_shared<vector<Pair>>();
        std::mt19937 rng(seed);
        draws::normal_distribution<double> length(insert, spread);
        draws::uniform_real_distribution<double> u(0, 1);
        const int R = readLength;
        for (size_t g = 0; g < genomes.size() && g < depth.size(); ++g) {
            const int n = static_cast<int>(genomes[g].size());
            const long N = static_cast<long>(depth[g] * n / (2 * R));
            for (long i = 0; i < N; ++i) {
                const int l = std::max(R + 1, static_cast<int>(length(rng)));
                if (l >= n) continue;
                const int at = static_cast<int>(rng() % static_cast<unsigned>(n - l));
                bool lost = false;
                for (const Hole& h : holes)
                    for (const int p : {at, at + l - R}) lost = lost || (h.genome == static_cast<int>(g) && p < h.hi && p + R > h.lo && u(rng) >= h.keep);
                if (lost) continue;
                Pair p;
                p.seq[0] = genomes[g].substr(at, R);
                p.seq[1] = rc(genomes[g].substr(at + l - R, R));
                if (rng() & 1) std::swap(p.seq[0], p.seq[1]);
                for (int m = 0; m < 2; ++m) {
                    for (char& c : p.seq[m]) if (error > 0 && u(rng) < error) c = "ACGT"[(code(c) + 1 + rng() % 3) & 3];
                    p.qual[m].assign(R, static_cast<char>(33 + 35));
                }
                out->push_back(std::move(p));
            }
        }
        return out;
    }
};

inline std::function<PairSource()> source(const std::shared_ptr<vector<Pair>>& pairs) {
    return [pairs]() -> PairSource {
        const auto at = std::make_shared<size_t>(0);
        return [pairs, at](Pair& p) { if (*at == pairs->size()) return false; p = (*pairs)[(*at)++]; return true; };
    };
}
inline State state(const Raw& r, const std::shared_ptr<vector<Pair>>& pairs, int threads = 1) {
    State s = makeState(r.contigs, r.closed, r.graph, source(pairs), threads);
    for (size_t i = 0; i < r.names.size(); ++i) s.contigs[i].name = r.names[i];
    return s;
}
inline State state(const Raw& r) { return state(r, r.sequence()); }

// The contigs in another order, and some of them the other way round. back: new end -> old end.
struct Shuffled { Raw raw; vector<int> back; };
inline Shuffled shuffled(const Raw& r, unsigned seed) {
    std::mt19937 rng(seed);
    const int n = static_cast<int>(r.contigs.size());
    vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    for (int i = n - 1; i > 0; --i) std::swap(order[i], order[rng() % static_cast<unsigned>(i + 1)]);
    Shuffled z{r, {}};
    for (int i = 0; i < n; ++i) {
        const int old = order[i], turn = static_cast<int>(rng() & 1);
        z.raw.names[i] = r.names[old];
        z.raw.closed[i] = r.closed[old];
        z.raw.contigs[i] = turn ? rc(r.contigs[old]) : r.contigs[old];
        z.back.push_back(2 * old + turn);
        z.back.push_back(2 * old + 1 - turn);
    }
    return z;
}
// What an answer says, in the ends of the first order, one line for a join seen from either side.
inline std::map<std::pair<int, int>, string> said(const Answer& a, const vector<int>* back = nullptr) {
    std::map<std::pair<int, int>, string> out;
    for (Decision d : a.d) {
        if (d.kind == Decision::Open) continue;
        if (back) { d.a = (*back)[d.a]; d.b = (*back)[d.b]; }
        if (d.a > d.b) { std::swap(d.a, d.b); std::swap(d.trimA, d.trimB); d.text = rc(d.text); d.guess = rc(d.guess); }
        char b[160];
        snprintf(b, sizeof b, "kind %d trims %d %d p %.9f length %.3f spread %.3f ", static_cast<int>(d.kind), d.trimA, d.trimB, d.p, d.length, d.spread);
        out[{d.a, d.b}] = b + d.text + " " + d.guess;
    }
    return out;
}

// ---- samples made of pieces -----------------------------------------------------------------------------------------------------------
struct Molecule { vector<string> row; double depth; };
struct Sample {
    string name;
    std::map<string, int> length;
    vector<Molecule> molecules;
    vector<vector<string>> contigs;
    vector<std::pair<string, string>> cut;                    // links that the graph has lost
    std::set<string> hidden;                                  // pieces that it does not have
    struct Hole { string piece; int lo, hi; double keep; };
    vector<Hole> holes;
    double library = 60;                                      // depth of the chromosome beside it
};
constexpr int kOverlap = 30;

inline Raw raw(const Sample& k, unsigned seed) {
    std::mt19937 rng(seed);
    Raw o;
    o.seed = seed + 1000;
    o.graph.overlap = kOverlap;
    std::map<string, string> t;
    for (const auto& l : k.length) t[l.first] = random(rng, l.second);
    // Neighbours share k - 1 bases: all pieces that meet at one place, over any chain of neighbours, share the same ones.
    std::map<string, int> id;
    vector<int> up;
    auto number = [&](const string& x) { const auto it = id.emplace(x, static_cast<int>(up.size())); if (it.second) up.push_back(it.first->second); return it.first->second; };
    std::function<int(int)> top = [&](int x) { return up[x] == x ? x : top(up[x]); };
    for (const Molecule& m : k.molecules)
        for (size_t i = 0; i + 1 < m.row.size(); ++i) { const int a = top(number(m.row[i] + ">")), b = top(number("<" + m.row[i + 1])); up[a] = b; }
    std::map<int, string> word;
    for (auto& x : t) {
        for (const int e : {0, 1}) {
            const int c = top(number(e ? x.first + ">" : "<" + x.first));
            if (!word.count(c)) word[c] = random(rng, kOverlap);
            x.second.replace(e ? x.second.size() - kOverlap : 0, kOverlap, word[c]);
        }
        if (!k.hidden.count(x.first)) o.piece(x.first, x.second);
    }
    auto glued = [&](const vector<string>& row) { string q = t[row[0]]; for (size_t i = 1; i < row.size(); ++i) q += t[row[i]].substr(kOverlap); return q; };
    for (const Molecule& m : k.molecules) {
        for (size_t i = 0; i + 1 < m.row.size(); ++i)
            if (!k.hidden.count(m.row[i]) && !k.hidden.count(m.row[i + 1])) o.link(m.row[i] + "+", m.row[i + 1] + "+");
        int at = 0;
        for (const string& p : m.row) {
            for (const Sample::Hole& h : k.holes) if (h.piece == p) o.holes.push_back({static_cast<int>(o.genomes.size()), at + h.lo, at + h.hi, h.keep});
            at += static_cast<int>(t[p].size()) - kOverlap;
        }
        o.genomes.push_back(glued(m.row));
        o.depth.push_back(m.depth);
    }
    for (const auto& c : k.cut) o.unlink(c.first + "+", c.second + "+");
    for (const auto& c : k.contigs) { string n; for (const string& p : c) n += p; o.contig(n, glued(c)); }
    if (k.library > 0) o.chromosome(k.library);
    return o;
}

// Every chain of joins, written out, must stand in one of the first `mains` molecules (N fits everything); a link must bring together two
// contigs that stand there in this order at about this distance. Returns the wrong ones in words.
inline vector<string> wrong(const Raw& o, const Answer& a, int mains, int* right = nullptr) {
    const int ends = 2 * static_cast<int>(o.contigs.size());
    mains = std::min(mains, static_cast<int>(o.genomes.size()));
    vector<string> bad;
    vector<const Decision*> at(ends, nullptr);
    auto name = [&](int e) { return o.names[e >> 1] + ((e & 1) ? ":R" : ":L"); };
    for (const Decision& d : a.d) if (d.kind == Decision::Join) at[d.a] = at[d.b] = &d;
    auto fits = [](const string& G, const string& x) {
        if (x.size() > G.size()) return false;
        if (x.find('N') == string::npos) return G.find(x) != string::npos;
        for (size_t p = 0; p + x.size() <= G.size(); ++p) {
            size_t j = 0;
            while (j < x.size() && (x[j] == 'N' || x[j] == G[p + j])) ++j;
            if (j == x.size()) return true;
        }
        return false;
    };
    auto inside = [&](const string& t) { for (int g = 0; g < mains; ++g) if (fits(o.genomes[g], t) || fits(o.genomes[g], rc(t))) return true; return false; };
    auto reads = [&](int e) { return (e & 1) ? rc(o.contigs[e >> 1]) : o.contigs[e >> 1]; };      // walking in through end e
    vector<char> seen(o.contigs.size(), 0);
    for (int e0 = 0; e0 < ends; ++e0) {                       // e0: an open end that starts a chain
        if (at[e0] || seen[e0 >> 1] || !at[e0 ^ 1]) continue;
        string t, words;
        int n = 0;
        for (int in = e0, cut = 0;;) {
            const int out = in ^ 1;
            seen[in >> 1] = 1;
            words += " " + name(in) + "-" + name(out);
            string c = reads(in);
            c.erase(0, cut);
            const Decision* d = at[out];
            if (!d) { t += c; break; }
            const bool on = d->a == out;
            const int trim = on ? d->trimA : d->trimB;
            if (static_cast<int>(c.size()) < trim) { t = "?"; break; }
            c.resize(c.size() - trim);
            t += c + (on ? d->text : rc(d->text));
            in = on ? d->b : d->a;
            cut = on ? d->trimB : d->trimA;
            ++n;
            if (cut > static_cast<int>(o.contigs[in >> 1].size())) { t = "?"; break; }
        }
        if (!inside(t)) bad.push_back("chain" + words);
        else if (right) *right += n;
    }
    for (int e = 0; e < ends; e += 2) if (!seen[e >> 1] && at[e]) bad.push_back("circle through " + name(e));
    for (const Decision& d : a.d) {
        if (d.kind != Decision::Link) continue;
        const string x = reads(d.a ^ 1), y = reads(d.b);
        bool ok = false;
        for (int g = 0; g < 2 * mains && !ok; ++g) {
            const string G = (g & 1) ? rc(o.genomes[g >> 1]) : o.genomes[g >> 1];
            for (size_t p = G.find(x); p != string::npos && !ok; p = G.find(x, p + 1)) {
                const size_t end = p + x.size(), q = G.find(y, end > 200 ? end - 200 : 0);
                ok = q != string::npos && std::fabs(static_cast<double>(q) - static_cast<double>(end) - d.length) <= std::max(100.0, 4 * d.spread);
            }
        }
        if (!ok) bad.push_back("link " + name(d.a) + " " + name(d.b));
    }
    return bad;
}
inline string words(const Answer& a, const State& s) {
    string t;
    for (const Decision& d : a.d) {
        if (d.kind == Decision::Open) continue;
        char b[80];
        snprintf(b, sizeof b, "%s(%d, p %.3f) ", d.kind == Decision::Link ? "~" : "", between(d), d.p);
        t += s.endName(d.a) + ">" + s.endName(d.b) + b;
    }
    return t.empty() ? "nothing said" : t;
}

}  // namespace samples
