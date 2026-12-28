// See gene_witness.h.
#include "gene_witness.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>

#include "envflags.h"
#include "gene_model.h"
#include "shares.h"
#include "steady_random.h"

namespace ts {
namespace genes {

namespace {
constexpr size_t kLeast = 2000;                  // letters of a contig that teaches: about two genes, so that one is seen whole with what is around it
constexpr size_t kPiece = 50000;                 // contigs teach, or are asked in the test, in pieces of this size
constexpr size_t kTeach = 100000000;             // letters are enough for 81 kinds; more are drawn from
constexpr size_t kAround = 1000;                 // letters on either side: farther ones do not change the answer
constexpr size_t kAtOnce = 20000;                // places asked at a time, 2 KB of text each: gene_veto.h asks for every small letter
constexpr size_t kStopTest = 40000, kCodonTest = 12000;      // letters drawn; at one in forty a stop codon is in play

struct Asked { Text before, behind; std::array<uint8_t, 2> letters{{4, 4}}; };
// What a gene says: by the use of codons, or that a letter would end it. Where it asks FOR a stop it is a coin (62 % right, stated 80 %): not heard.
enum class Why : uint8_t { Codons, AgainstStop, ForStop };
struct Reply { double odds = 0; Why why = Why::Codons; };
uint8_t code(char c) { return coded(std::string(1, c))[0]; }

// Whether exactly one of the two letters makes one of the three stop codons, in any frame of either strand: without that no stop is in play.
bool touchesStop(const Asked& a) {
    const auto at = [&](long i, uint8_t own) -> uint8_t {
        if (!i) return own;
        if (i < 0) return static_cast<size_t>(-i) <= a.before.size() ? a.before[a.before.size() - static_cast<size_t>(-i)] : 4;
        return static_cast<size_t>(i) <= a.behind.size() ? a.behind[static_cast<size_t>(i) - 1] : 4;
    };
    const auto turn = [](uint8_t x) -> uint8_t { return x < 4 ? static_cast<uint8_t>(3 - x) : x; };
    for (long f = -2; f <= 0; ++f) {
        std::array<bool, 2> right, left;
        for (size_t v = 0; v < 2; ++v) {
            const uint8_t x = at(f, a.letters[v]), y = at(f + 1, a.letters[v]), z = at(f + 2, a.letters[v]);
            right[v] = stopCodon(x, y, z) >= 0;
            left[v] = stopCodon(turn(z), turn(y), turn(x)) >= 0;
        }
        if (right[0] != right[1] || left[0] != left[1]) return true;
    }
    return false;
}

std::vector<Reply> ask(const Model& m, const std::vector<Asked>& asked, int threads) {
    std::vector<Reply> r(asked.size());
    shares::parallel(asked.size(), threads, [&](size_t i) {
        const Asked& a = asked[i];
        if (a.letters[0] > 3 || a.letters[1] > 3 || a.letters[0] == a.letters[1] || a.before.empty()) return;
        const std::vector<Answer> w = m.weigh(a.before, {Text{a.letters[0]}, Text{a.letters[1]}}, a.behind);
        r[i].odds = w[0].log - w[1].log;
        if (const double more = w[0].stop - w[1].stop; std::fabs(more) > 0.5) r[i].why = (more > 0) == (r[i].odds < 0) ? Why::AgainstStop : Why::ForStop;
    });
    return r;
}

// bits gained when odds x were stated for the true letter
double gain(double x) { return 1 - std::log1p(std::exp(-std::max(-700.0, x))) / std::log(2.0); }

Proof prove(const std::vector<double>& odds) {   // stated for the true letter
    Proof p;
    p.places = odds.size();
    if (odds.empty()) return p;
    // What the odds are worth: the factor under which the letters would have been the likeliest, but never more than the model itself states.
    const auto slope = [&](double w) {
        double g = 0;
        for (const double x : odds) g += x / (1 + std::exp(std::min(700.0, w * x)));
        return g;
    };
    if (slope(1) >= 0) p.scale = 1;
    else if (slope(0) > 0) {
        double low = 0, high = 1;
        for (int i = 0; i < 40; ++i) (slope((low + high) / 2) > 0 ? low : high) = (low + high) / 2;
        p.scale = low;
    }
    double sum = 0, square = 0;
    for (const double x : odds) { const double g = gain(p.scale * x); sum += g; square += g * g; p.right += x > 0; }
    const double n = static_cast<double>(odds.size());
    p.bits = sum / n;
    p.least = odds.size() < 2 ? 0 : p.bits - 2 * std::sqrt(std::max(0.0, square / n - p.bits * p.bits) / (n - 1));
    return p;
}

struct Tested { Proof stops, codons; std::vector<double> gains; };       // gains: by letter of the test, in the order drawn
Tested test(const Model& m, const std::vector<Asked>& asked, bool codonUse, int threads) {
    const std::vector<Reply> r = ask(m, asked, threads);
    Tested t;
    std::vector<double> stops, codons;
    for (const Reply& x : r) if (x.why != Why::ForStop) (x.why == Why::AgainstStop ? stops : codons).push_back(x.odds);
    t.stops = prove(stops);
    if (codonUse) t.codons = prove(codons);
    t.gains.reserve(r.size());
    for (const Reply& x : r) t.gains.push_back(x.why == Why::AgainstStop ? gain(t.stops.scale * x.odds) : codonUse && x.why == Why::Codons ? gain(t.codons.scale * x.odds) : 0.0);
    return t;
}
// By more than chance?
bool better(const std::vector<double>& now, const std::vector<double>& before) {
    double sum = 0, square = 0;
    for (size_t i = 0; i < now.size(); ++i) { const double d = now[i] - before[i]; sum += d; square += d * d; }
    return sum > 2 * std::sqrt(square);
}
}  // namespace

Heard hear(const std::vector<std::string>& texts, const std::vector<Place>& places, bool codonUse, int threads) {
    Heard h;
    h.said.resize(places.size());
    if (places.empty()) { h.silent = "no letter to ask for"; return h; }
    threads = std::max(1, threads);
    std::mt19937 draw(1);

    // Every contig in pieces; one piece in five teaches nothing and is asked.
    std::vector<Piece> pieces;
    size_t letters = 0;
    for (size_t i = 0; i < texts.size(); ++i) {
        if (texts[i].size() < kLeast) continue;
        const size_t parts = (texts[i].size() + kPiece - 1) / kPiece;
        for (size_t k = 0; k < parts; ++k) {
            const size_t from = texts[i].size() * k / parts, to = texts[i].size() * (k + 1) / parts;
            pieces.push_back({i, from, to - from});
        }
        letters += texts[i].size();
    }
    if (letters > kTeach)
        pieces.erase(std::remove_if(pieces.begin(), pieces.end(), [&](const Piece&) { return steady::uniform(draw) * static_cast<double>(letters) > static_cast<double>(kTeach); }), pieces.end());
    std::vector<Piece> teach, kept;
    for (size_t i = 0; i < pieces.size(); i += 5) {
        const size_t n = std::min<size_t>(5, pieces.size() - i), one = steady::below(draw, i ? 5 : static_cast<uint32_t>(n));      // the first few always give one
        for (size_t k = 0; k < n; ++k) {
            if (k == one) kept.push_back(pieces[i + k]);
            else { teach.push_back(pieces[i + k]); h.letters += pieces[i + k].length; }
        }
    }
    if (kept.empty() || teach.empty()) { h.silent = "the contigs are too short to learn from"; return h; }

    // The letters of the test, each with as much text around it as one of the places has.
    std::vector<size_t> begin{0};
    for (const Piece& p : kept) begin.push_back(begin.back() + p.length);
    std::vector<Asked> certain;
    size_t others = 0;
    for (size_t i = 0; i < kStopTest; ++i) {
        const Place& like = places[i % places.size()];
        const size_t x = static_cast<size_t>(steady::uniform(draw) * static_cast<double>(begin.back()));
        const uint32_t step = 1 + steady::below(draw, 3);
        const size_t k = static_cast<size_t>(std::upper_bound(begin.begin(), begin.end(), x) - begin.begin()) - 1;
        const Piece& p = kept[k];
        const std::string& t = texts[p.text];
        const size_t at = p.from + (x - begin[k]), length = texts[like.text].size();
        const uint8_t own = code(t[at]);
        const size_t before = std::min({kAround, at - p.from, like.at}), behind = std::min({kAround, p.from + p.length - at - 1, length - std::min(length, like.at + 1)});
        if (own > 3 || !before) continue;
        Asked a{coded(t, at - before, before), coded(t, at + 1, behind), {{own, static_cast<uint8_t>((own + step) % 4)}}};
        if (!touchesStop(a) && !(codonUse && others++ < kCodonTest)) continue;
        certain.push_back(std::move(a));
    }

    Model best;
    Tested proof;
    for (int kinds = 1; kinds <= 81; kinds *= 3) {
        Settings s;
        s.kinds = kinds;
        Model m = Model::learn(texts, teach, s, threads);
        Tested t = test(m, certain, codonUse, threads);
        if (kinds > 1 && !better(t.gains, proof.gains)) break;
        best = std::move(m);
        proof = std::move(t);
        if (static_cast<size_t>(kinds) >= teach.size()) break;
    }
    h.stops = proof.stops;
    h.codons = proof.codons;
    h.kinds = best.kinds();
    h.recoded = best.recoded();
    if (!h.stops.holds() && !h.codons.holds()) { h.silent = "it does not tell the certain letters of this sample from others"; return h; }

    for (size_t first = 0; first < places.size(); first += kAtOnce) {
        std::vector<Asked> asked(std::min(kAtOnce, places.size() - first));
        for (size_t i = 0; i < asked.size(); ++i) {
            const Place& q = places[first + i];
            const std::string& t = texts[q.text];
            const size_t from = q.at > kAround ? q.at - kAround : 0;
            asked[i].before = coded(t, from, q.at - from);
            asked[i].behind = coded(t, q.at + 1, kAround);
            for (size_t v = 0; v < 2; ++v) asked[i].letters[v] = code(q.letters[v]);
        }
        const std::vector<Reply> r = ask(best, asked, threads);
        for (size_t i = 0; i < r.size(); ++i) {
            const bool stop = r[i].why == Why::AgainstStop;
            const Proof& p = stop ? h.stops : h.codons;
            if (r[i].why != Why::ForStop && p.holds()) h.said[first + i] = {p.scale * r[i].odds, stop};
        }
    }
    return h;
}

int mode() { return static_cast<int>(env::integer("TESSERACT_GENE_WITNESS", 0)); }

Chosen choose(std::vector<certainty::Site>& sites, const std::vector<std::string>& records, bool codonUse, int threads) {
    using certainty::Action;
    using certainty::Site;
    const auto began = std::chrono::steady_clock::now();
    const auto open = [&](const Site& s) {
        if ((s.action != Action::Mask && s.action != Action::Doubt) || s.fragments < 1 || s.fragments > 2 || s.forWritten != 1 || s.forBest != 1 || s.written == s.best) return false;
        if (s.placeholder || s.oneMolecule || s.settled || s.bothReal || s.otherGenome || code(s.written) > 3 || code(s.best) > 3) return false;
        if (s.record >= records.size() || s.position >= records[s.record].size() || code(records[s.record][s.position]) != code(s.written)) return false;
        return s.chance[code(s.written)] > 0 && s.chance[code(s.best)] > 0;
    };
    std::vector<size_t> of;
    std::vector<Place> places;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (!open(sites[i])) continue;
        of.push_back(i);
        places.push_back({sites[i].record, sites[i].position, {{sites[i].best, sites[i].written}}});
    }
    Chosen c;
    c.heard = hear(records, places, codonUse, threads);
    for (size_t i = 0; i < places.size(); ++i) {
        const Said& said = c.heard.said[i];
        c.stops += said.stop;
        if (said.odds == 0) continue;
        Site s = sites[of[i]];
        float &best = s.chance[code(s.best)], &written = s.chance[code(s.written)];
        const double reads = std::log(static_cast<double>(best) / static_cast<double>(written)), all = reads + said.odds;
        const char now = certainty::likeliest(s), then = all > 0 ? s.best : s.written;
        if (now == then || (now != s.best && now != s.written)) continue;
        const double both = static_cast<double>(best) + static_cast<double>(written), share = 1 / (1 + std::exp(-all));
        best = static_cast<float>(both * share);
        written = static_cast<float>(both * (1 - share));
        s.wrong = 1 - static_cast<double>(written);
        s.bestWrong = 1 - static_cast<double>(best);
        s.gene = said.stop ? 's' : 'c';
        s.byReads = now;
        s.readOdds = static_cast<float>(std::exp(std::fabs(reads)));
        s.geneOdds = static_cast<float>(std::exp(std::min(80.0, std::fabs(said.odds))));
        if (certainty::likeliest(s) != then) continue;       // a letter that neither of them shows is likelier than both
        ++(said.stop ? c.byStop : c.byCodon);
        sites[of[i]] = s;
    }
    c.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return c;
}

void log(const Chosen& c, int mode) {
    const Heard& h = c.heard;
    const auto share = [](const Proof& p) { return p.places ? 100.0 * static_cast<double>(p.right) / static_cast<double>(p.places) : 0.0; };
    std::fprintf(stderr, "[gene-witness] mode=%d places=%zu against_stop=%zu changed_by_stop=%zu changed_by_codons=%zu learned_from=%zu kinds=%zu recoded=%zu "
                 "test_stops=%zu right=%.1f%% bits=%.3f scale=%.3f test_codons=%zu right=%.1f%% bits=%.3f scale=%.3f seconds=%.1f%s%s\n",
                 mode, h.said.size(), c.stops, c.byStop, c.byCodon, h.letters, h.kinds, h.recoded, h.stops.places, share(h.stops), h.stops.bits, h.stops.scale,
                 h.codons.places, share(h.codons), h.codons.bits, h.codons.scale, c.seconds, h.silent.empty() ? "" : " silent=", h.silent.c_str());
}

}  // namespace genes
}  // namespace ts
