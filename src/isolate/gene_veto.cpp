// See gene_veto.h.
#include "gene_veto.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>

#include "envflags.h"
#include "gene_model.h"
#include "steady_sort.h"

namespace ts {
namespace genes {

namespace {
constexpr double kNever = 1e-6;                  // no letter is surer than this, or less sure
const std::string kLetters = "ACGT";

struct Codon {                                   // its first letter on the strand of the text, whichever strand it is read on
    size_t text = 0, from = 0;
    bool left = false;
    bool operator<(const Codon& o) const { return text != o.text ? text < o.text : from != o.from ? from < o.from : left < o.left; }
};
// The stop codons of either strand that hold letter `at`.
std::vector<Codon> stopsAt(const std::vector<std::string>& texts, size_t text, size_t at) {
    std::vector<Codon> r;
    const std::string& t = texts[text];
    for (size_t from = at > 2 ? at - 2 : 0; from <= at && from + 3 <= t.size(); ++from) {
        const Text c = coded(t, from, 3), o = turned(c);
        if (stopCodon(c[0], c[1], c[2]) >= 0) r.push_back({text, from, false});
        if (stopCodon(o[0], o[1], o[2]) >= 0) r.push_back({text, from, true});
    }
    return r;
}
}  // namespace

Veto veto(const std::vector<std::string>& texts, const std::vector<Doubtful>& small, int threads) {
    const auto began = std::chrono::steady_clock::now();
    Veto v;
    std::vector<Place> places;                   // one for every other letter that may stand there
    std::vector<size_t> of;
    for (size_t i = 0; i < small.size(); ++i) {
        const Doubtful& d = small[i];
        if (d.text >= texts.size() || d.at >= texts[d.text].size()) continue;
        const char own = texts[d.text][d.at];
        if (kLetters.find(own) == std::string::npos || stopsAt(texts, d.text, d.at).empty()) continue;
        ++v.asked;
        for (size_t b = 0; b < 4; ++b) if (kLetters[b] != own && d.chance[b] > 0) { places.push_back({d.text, d.at, {{kLetters[b], own}}}); of.push_back(i); }
    }
    v.heard = hear(texts, places, false, threads);

    struct Weighed { double free = 0, held = 0, best = 0; };      // chance that another letter stands and the gene goes on, times what the gene gives for that; chance that the stop stands
    std::map<size_t, Weighed> letters;
    for (size_t i = 0; i < places.size(); ++i) {
        const Said& s = v.heard.said[i];
        const double chance = small[of[i]].chance[kLetters.find(places[i].letters[0])];
        Weighed& w = letters[of[i]];
        if (s.stop && s.odds > 0) {
            const double odds = std::exp(std::min(80.0, s.odds));
            w.free += chance * odds;
            w.best = std::max(w.best, odds);
        } else w.held += chance;
    }
    std::map<Codon, std::vector<size_t>> stops;
    std::map<size_t, double> odds;
    for (auto& [i, w] : letters) {
        if (w.free <= 0) continue;
        const Doubtful& d = small[i];
        w.held += d.chance[kLetters.find(texts[d.text][d.at])];
        odds[i] = w.free / std::max(kNever, w.held);
        for (const Codon& c : stopsAt(texts, d.text, d.at)) stops[c].push_back(i);
    }
    v.stops = stops.size();

    // The worst stop first. Its letters are answered for then: what the gene says about them it says for this codon, not for one that overlaps it.
    struct Sum { double odds; const Codon* codon; const std::vector<size_t>* letters; };
    std::vector<Sum> order;
    for (const auto& [c, l] : stops) {
        double sum = 0;
        for (const size_t i : l) sum += odds[i];
        order.push_back({sum, &c, &l});
    }
    ::steady::sort(order.begin(), order.end(), [](const Sum& a, const Sum& b) { return a.odds != b.odds ? a.odds > b.odds : *a.codon < *b.codon; });
    std::vector<bool> done(small.size(), false);
    for (const Sum& s : order) {
        if (s.odds <= 1) break;
        if (std::any_of(s.letters->begin(), s.letters->end(), [&](size_t i) { return done[i]; })) continue;
        size_t worst = s.letters->front();
        for (const size_t i : *s.letters) { done[i] = true; if (odds[i] > odds[worst]) worst = i; }
        const Doubtful& d = small[worst];
        const double own = std::min(1 - kNever, std::max(kNever, d.chance[kLetters.find(texts[d.text][d.at])]));
        v.broken.push_back({worst, s.odds, own / (1 - own), letters[worst].best});
    }
    ::steady::sort(v.broken.begin(), v.broken.end(), [](const Broken& a, const Broken& b) { return a.letter < b.letter; });
    v.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return v;
}

bool vetoes() { return env::on("TESSERACT_GENE_VETO", false); }

Veto takeBack(std::vector<certainty::Site>& sites, const std::vector<std::string>& records, int threads) {
    const std::vector<std::string> texts = certainty::shownText(sites, records);
    std::vector<Doubtful> small;
    std::vector<size_t> of;
    for (const certainty::Uncertain& u : certainty::uncertainLetters(sites)) {
        const certainty::Site& s = sites[u.site];
        if (u.record >= records.size() || u.position >= records[u.record].size() || s.otherGenome || s.bothReal || s.gene) continue;      // a letter that a gene chose has been weighed by it
        const size_t own = kLetters.find(u.letter);
        if (own == std::string::npos) continue;
        Doubtful d;
        d.text = u.record;
        d.at = u.position;
        double sum = 0;
        for (const float c : s.chance) sum += static_cast<double>(c);
        if (sum <= 0 && u.wrong >= 1) continue;          // nothing is known about it
        for (size_t b = 0; b < 4; ++b) d.chance[b] = std::max(kNever / 3, sum > 0 ? static_cast<double>(s.chance[b]) / sum : b == own ? 1 - u.wrong : u.wrong / 3);      // nobody weighed the four: any other letter is as good as the next
        small.push_back(d);
        of.push_back(u.site);
    }
    Veto v = veto(texts, small, threads);
    // No contig ends with N: applyMask() leaves the letter there, and it is not counted. (Asked it is, like all others: the test letters are drawn beside them.)
    v.broken.erase(std::remove_if(v.broken.begin(), v.broken.end(), [&](const Broken& b) {
        const Doubtful& d = small[b.letter];
        const std::string& t = records[d.text];
        return d.at == 0 || d.at + 1 >= t.size() || t[d.at - 1] == 'N' || t[d.at + 1] == 'N';
    }), v.broken.end());
    for (const Broken& b : v.broken) {
        certainty::Site& s = sites[of[b.letter]];
        s.gene = 'n';
        s.readOdds = static_cast<float>(b.reads);
        s.geneOdds = static_cast<float>(b.gene);
    }
    return v;
}

void log(const Veto& v) {
    const Proof& p = v.heard.stops;
    std::fprintf(stderr, "[gene-veto] small_letters_in_a_stop_codon=%zu stops_in_a_gene=%zu taken_back=%zu learned_from=%zu kinds=%zu test_stops=%zu right=%.1f%% bits=%.3f scale=%.3f seconds=%.1f%s%s\n",
                 v.asked, v.stops, v.broken.size(), v.heard.letters, v.heard.kinds, p.places, p.places ? 100.0 * static_cast<double>(p.right) / static_cast<double>(p.places) : 0.0, p.bits, p.scale, v.seconds,
                 v.heard.silent.empty() ? "" : " silent=", v.heard.silent.c_str());
}

}  // namespace genes
}  // namespace ts
