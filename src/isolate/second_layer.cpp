// See second_layer.h.
#include "second_layer.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>

#include "envflags.h"
#include "rule_count.h"
#include "second_layer_grow.h"
#include "second_layer_second.h"
#include "second_layer_local.h"
#include "second_layer_odds.h"
#include "second_layer_say.h"
#include "second_layer_trial.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {

using std::string;
using std::vector;

int mode() { return static_cast<int>(env::integer("TESSERACT_SECOND_LAYER", 0)); }

namespace { double barNow = oneplace::kLossRatio; }               // what a wrong join costs, in open ends
double bar() { return barNow; }
void readBar() { barNow = env::real("TESSERACT_LAYER_BAR", oneplace::kLossRatio); }

const char* solverName(int solver) {
    static const char* const n[kSolvers] = {"odds", "trial", "local"};
    return n[solver];
}

Join turned(const Join& j) {
    Join r = j;
    std::swap(r.a, r.b);
    std::swap(r.trimA, r.trimB);
    r.text = endstate::rc(j.text);
    std::reverse(r.through.begin(), r.through.end());
    for (Passed& q : r.through) { q.end ^= 1; q.gap = j.gap - q.gap - q.size; }
    std::reverse(r.lone.begin(), r.lone.end());
    for (Lone& q : r.lone) q.at = static_cast<int>(j.text.size()) - 1 - q.at;
    return r;
}

namespace {

// The last n letters before end e, read outwards.
string leave(const vector<string>& contigs, int e, int n) {
    const string& s = contigs[e >> 1];
    const size_t k = std::min(s.size(), static_cast<size_t>(std::max(n, 0)));
    return (e & 1) ? s.substr(s.size() - k) : endstate::rc(s.substr(0, k));
}
string enter(const vector<string>& contigs, int e, int n) { return endstate::rc(leave(contigs, e, n)); }

// The same join with `trimA` and `trimB` letters given up; not fewer than it gives up now. The letters that are given up in addition
// become part of the text.
Join widened(const vector<string>& contigs, Join j, int trimA, int trimB) {
    j.text = leave(contigs, j.a, trimA).substr(0, static_cast<size_t>(trimA - j.trimA)) + j.text + enter(contigs, j.b, trimB).substr(static_cast<size_t>(j.trimB));
    j.trimA = trimA;
    j.trimB = trimB;
    return j;
}
// Do both contigs say letter k of the text, and not the same? x: what a gives up, y: what b gives up, n: letters of the text.
bool disputed(const string& x, const string& y, size_t n, size_t k) {
    if (k >= x.size() || k + y.size() < n) return false;
    const char p = x[k], q = y[k + y.size() - n];
    return p != q && p != 'N' && q != 'N';
}
// The same join with as few letters given up as possible: what the text repeats of a contig stays with the contig. Where the two contigs share
// letters and differ in one, neither of them is right by itself: from the first such letter to the last it is a matter of the text.
Join trimmed(const vector<string>& contigs, Join j) {
    if (j.gap < 0) {
        const string x = leave(contigs, j.a, -j.gap), y = enter(contigs, j.b, -j.gap);
        for (size_t k = 0; k < x.size() && x.size() == y.size(); ++k)
            if (disputed(x, y, x.size(), k)) { j = widened(contigs, j, std::max(j.trimA, -j.gap), std::max(j.trimB, -j.gap)); break; }
    }
    const string x = leave(contigs, j.a, j.trimA), y = enter(contigs, j.b, j.trimB);
    const size_t n = j.text.size();
    size_t left = 0, right = 0;
    while (left < x.size() && left < n && x[left] == j.text[left] && x[left] != 'N' && !disputed(x, y, n, left)) ++left;
    while (right < y.size() && right + left < n && y[y.size() - 1 - right] == j.text[n - 1 - right] && y[y.size() - 1 - right] != 'N' && !disputed(x, y, n, n - 1 - right)) ++right;
    j.text = j.text.substr(left, n - left - right);
    j.trimA -= static_cast<int>(left);
    j.trimB -= static_cast<int>(right);
    return j;
}

using Ends = std::pair<int, int>;
Ends ends(const Join& j) { return std::minmax(j.a, j.b); }

// `first` leads out of a into the piece `text`, `next` out of its other end: both as one record.
Join chained(const Join& first, const string& text, const Join& next) {
    const string s = (first.b & 1) ? endstate::rc(text) : text;           // read along the way
    Join j = first;
    j.through.push_back({first.b, first.gap, static_cast<int>(s.size())});
    for (Passed q : next.through) { q.gap += first.gap + static_cast<int>(s.size()); j.through.push_back(q); }
    j.b = next.b;
    j.gap = first.gap + static_cast<int>(s.size()) + next.gap;
    j.p = first.p * next.p;
    j.sure = std::min(first.sure, next.sure);
    j.spread = std::sqrt(first.spread * first.spread + next.spread * next.spread);
    j.reason = first.reason + ", " + next.reason;
    j.exact = first.exact && next.exact;
    if (j.exact) {
        j.text += s.substr(static_cast<size_t>(first.trimB));
        const size_t given = static_cast<size_t>(next.trimA), here = std::min(given, j.text.size());
        j.text.resize(j.text.size() - here);
        j.trimA += static_cast<int>(given - here);            // the two reach over each other in s: the rest is of the contig before it
        while (!j.lone.empty() && j.lone.back().at >= static_cast<int>(j.text.size())) j.lone.pop_back();
        for (Lone q : next.lone) { q.at += static_cast<int>(j.text.size()); j.lone.push_back(q); }
        j.text += next.text;
        j.trimB = next.trimB;
        j.exact = j.text.find(string(kShortestRun, 'N')) == string::npos;     // for every program a gap
    }
    if (!j.exact) {
        j.trimA = j.trimB = 0;
        j.text.clear();
        j.lone.clear();
    }
    return j;
}

string endName(int e) { return std::to_string((e >> 1) + 1) + ((e & 1) ? ":R" : ":L"); }

// Why the reads do not bear a join out; empty = they do.
string doubt(const Proof& p) {
    if (p.weakest <= 0) return "no chain of reads leads across";
    if (p.copy) return "the letters between them stand twice, and no molecule reaches beyond them";
    if (!p.proven()) return say("another distance is possible, p=%.3g", p.wrong);
    return "";
}
string evidence(const Proof& p) {
    return say(" weakest=%.1f p_distance=%.2g other=%d row=%.2g slip=%.2g jumps=%d pairs=%d molecules=%d hanging=%d foreign=%d turned=%d", p.weakest, p.wrong, p.other, p.row, p.slip, p.jumps, p.pairs, p.molecules, p.hanging, p.foreign, p.turned);
}
// A join whose distance is not proven is a link.
Join loosened(Join j) {
    j.exact = false;
    j.trimA = j.trimB = 0;
    j.text.clear();
    j.lone.clear();
    return j;
}

}  // namespace

Decided throughPieces(const Decided& d, const vector<string>& texts, size_t contigs) {
    const int own = 2 * static_cast<int>(contigs), all = 2 * static_cast<int>(texts.size());
    const auto ofPiece = [&](int e) { return e >= own && e < all; };
    Decided out;
    out.log = d.log;
    out.idle = d.idle;
    out.quiet = d.quiet;
    out.through = d.through;
    out.stopped = d.stopped;
    for (const Growth& g : d.grown) if (g.end < own) out.grown.push_back(g);
    vector<vector<const Join*>> at(static_cast<size_t>(all - own));      // by end of a piece
    const auto here = [&](int e) -> const vector<const Join*>& { return at[static_cast<size_t>(e - own)]; };
    for (const vector<Join>* list : {&d.joins, &d.links})
        for (const Join& j : *list) {
            for (const int e : {j.a, j.b}) if (ofPiece(e)) at[static_cast<size_t>(e - own)].push_back(&j);
            if (!ofPiece(j.a) && !ofPiece(j.b)) (list == &d.joins ? out.joins : out.links).push_back(j);
        }
    const bool takes = env::on("TESSERACT_LAYER_END_PIECES", false);
    struct Taken { Growth g; vector<int> pieces; };
    vector<Taken> ending;                                     // contig ends whose way leads into a piece, and from there on nothing is proven
    vector<int> claims(texts.size(), 0);
    for (const vector<Join>* list : {&d.joins, &d.links})
        for (const Join& j : *list) {
            if (ofPiece(j.a) == ofPiece(j.b)) continue;       // every way begins at a contig
            Join way = ofPiece(j.b) ? j : turned(j);
            bool open = false;
            Taken best;
            while (!open && ofPiece(way.b)) {                 // no end stands in two records, so no way comes to a piece twice
                const string& s = texts[static_cast<size_t>(way.b >> 1)];
                const int far = way.b ^ 1;
                if (takes && way.exact && here(way.b).size() == 1 && way.p >= 1 - barRisk() && way.trimB < static_cast<int>(s.size())) {
                    Growth& g = best.g;
                    g.end = way.a;
                    g.text = way.text + ((way.b & 1) ? endstate::rc(s) : s).substr(static_cast<size_t>(way.trimB));
                    g.lone = way.lone;
                    g.wrong = 1 - way.p;
                    g.trim = way.trimA;
                    g.known = static_cast<int>(g.text.size());
                    g.last = here(far).empty() || !here(far)[0]->exact ? far : -1;
                    best.pieces.push_back(way.b >> 1);
                }
                open = here(way.b).size() != 1 || here(far).size() != 1;     // it stops here, or two records at one end speak against each other
                if (open) break;
                const Join next = here(far)[0]->a == far ? *here(far)[0] : turned(*here(far)[0]);
                open = std::max(way.trimB, next.trimA) >= static_cast<int>(s.size());     // nothing would be left of the piece
                if (!open) way = chained(way, s, next);
            }
            if (takes && (open || !way.exact) && !best.pieces.empty()) {
                for (const int x : best.pieces) ++claims[static_cast<size_t>(x)];
                ending.push_back(std::move(best));
            }
            if (open) { ++out.stopped; continue; }
            if (way.a > way.b) continue;                      // it is found from its other end too
            ++out.through;
            (way.exact ? out.joins : out.links).push_back(way);
        }
    for (Taken& x : ending) {                                 // a piece that two ends claim goes to neither
        if (std::any_of(x.pieces.begin(), x.pieces.end(), [&](int k) { return claims[static_cast<size_t>(k)] > 1; })) continue;
        fired::add(fired::LayerEndPieces);
        out.grown.push_back(std::move(x.g));
    }
    return out;
}

long price(const Join& j) { return static_cast<long>(std::min(1e6, j.sure / std::max(1e-9, 1 - j.sure)) + 1e-6); }

const char* madeBy(const Join& j) {
    if (j.reason.rfind(kLastLinks, 0) == 0) return ":rule=last_links";
    if (j.reason.rfind(kLastTips, 0) == 0) return ":rule=last_overlap";
    return j.reason.find("_outvoting") != string::npos ? ":rule=outvoted" : j.grows && j.reason.rfind(kEndPiece, 0) == 0 ? ":rule=end_piece" : "";
}

Decided vote(const vector<string>& contigs, const Named& named, Witnesses* witnesses, const Care& care) {
    struct Voice { const char* name; std::map<Ends, Join> joins, links, leaning; };
    vector<Voice> voices;                                        // the order decides whose text is the first
    for (int k = 0; k < kSolvers; ++k) {
        Voice v;
        v.name = solverName(k);
        for (const vector<Join>* list : {&named.by[k].joins, &named.by[k].links})
            for (Join j : *list) {
                if (j.a > j.b) j = turned(j);
                if (j.exact) j = trimmed(contigs, j);
                (j.exact && j.text.find(string(kShortestRun, 'N')) == string::npos ? v.joins : v.links)[ends(j)] = j;
            }
        for (Join j : named.by[k].leaning) {
            if (j.a > j.b) j = turned(j);
            j = trimmed(contigs, j);
            if (j.text.find(string(kShortestRun, 'N')) == string::npos) v.leaning[ends(j)] = j;
        }
        voices.push_back(std::move(v));
    }
    // Who agrees with whom?
    const Voice& trial = voices[Trial];
    Decided out;
    vector<Join> agreed;                                         // on the ends and the distance
    vector<std::set<int>> differ;                                // by join: letters behind the end of a on which the solvers differ
    // Two solvers that say the same are surer than each of them. Where the trial names a pair at the price of a wrong join, the others need not be as
    // sure once more, as if it had said nothing: it is enough that one of them holds the same pair, at the same distance, for more likely right than
    // wrong, and that nobody names another neighbour of either end. The distance is a matter of its own: it stays at the price for both, and the
    // reads are asked about it as always.
    const bool confirm = env::on("TESSERACT_LAYER_CONFIRM", false);
    // The trial asks of a pair that nothing else may be likely at its ends. Where that alone keeps it open, both others name the pair, each at the full
    // price, at the same distance, and nobody names another neighbour, the trial is outvoted.
    const bool outvoted = env::on("TESSERACT_LAYER_OUTVOTED", false);
    std::map<int, std::set<int>> beside;                         // by end: the neighbours that anybody names
    if (confirm || outvoted)
        for (const Voice& v : voices)
            for (const auto* list : {&v.joins, &v.links})
                for (const auto& x : *list) { beside[x.second.a].insert(x.second.b); beside[x.second.b].insert(x.second.a); }
    // The same pair at the same distance from several solvers, the first text with what the others know beside it. `sure`: the least sure thing that it
    // rests on; `all`: no solver's own chance says so.
    const auto agree = [&](const vector<const Join*>& same, const string& who, double sure, bool all) {
        int a = 0, b = 0;
        for (const Join* j : same) { a = std::max(a, j->trimA); b = std::max(b, j->trimB); }
        Join j = widened(contigs, *same[0], a, b);
        vector<char> doubt(j.text.size(), 0);             // letters on which they differ
        for (const Join* o : same) {
            const string t = widened(contigs, *o, a, b).text;
            for (size_t i = 0; i < t.size(); ++i) {
                if (t[i] == 'N' || doubt[i]) continue;
                if (j.text[i] == 'N' && care.letters && witnesses) j.text[i] = t[i];     // the reads are asked about it
                else if (t[i] != j.text[i]) { j.text[i] = 'N'; doubt[i] = 1; }
            }
        }
        differ.emplace_back();
        for (size_t i = 0; i < doubt.size(); ++i) if (doubt[i]) differ.back().insert(static_cast<int>(i) - j.trimA);
        j = trimmed(contigs, j);
        j.sure = sure;
        if (all) j.p = sure;
        j.reason = who;
        agreed.push_back(std::move(j));
    };
    const bool fair = env::on("TESSERACT_LAYER_FOREIGN", false);
    for (const auto* list : {&trial.joins, &trial.links})
        for (const auto& x : *list) {
            string who;
            vector<const Join*> exact;
            vector<double> gaps;
            double spread = 0;
            for (const Voice& v : voices) {
                const auto i = v.joins.find(x.first), k = v.links.find(x.first);
                if (i == v.joins.end() && k == v.links.end()) continue;
                who += (who.empty() ? "" : "+") + string(v.name);
                gaps.push_back(i != v.joins.end() ? i->second.gap : k->second.gap);
                if (i != v.joins.end()) exact.push_back(&i->second);
                if (k != v.links.end()) spread = std::max(spread, k->second.spread);
            }
            vector<const Join*> same;
            if (list == &trial.joins) for (const Join* j : exact) if (j->gap == x.second.gap) same.push_back(j);
            bool confirmed = false;
            const bool alone = confirm && beside[x.second.a].size() == 1 && beside[x.second.b].size() == 1;      // then only the distance counts of what the others say
            double other = 0;
            for (const Join* j : same) if (j != &x.second) other = std::max(other, alone ? j->pGap : j->p);
            if (alone && same.size() == 1)
                for (const Voice& v : voices) {
                    const auto i = v.leaning.find(x.first);
                    if (i == v.leaning.end() || i->second.gap != x.second.gap) continue;
                    who += string("+") + v.name + "_leaning";
                    same.push_back(&i->second);
                    other = std::max(other, i->second.pGap);
                    confirmed = true;
                }
            if (gaps.size() < 2 && !confirmed) continue;
            if (same.size() >= 2) {
                agree(same, who, std::min({x.second.p, x.second.pGap, other}), confirmed);
                continue;
            }
            Join j;
            j.a = x.second.a;
            j.b = x.second.b;
            ::steady::sort(gaps.begin(), gaps.end());
            j.gap = static_cast<int>(exact.size() == 1 ? exact[0]->gap : (gaps[(gaps.size() - 1) / 2] + gaps[gaps.size() / 2]) / 2);
            j.spread = spread;
            j.p = x.second.p;
            j.reason = who;
            out.links.push_back(std::move(j));
        }
    if (outvoted)
        for (Join t : named.by[Trial].torn) {
            if (t.a > t.b) t = turned(t);
            vector<const Join*> same;
            string who;
            double sure = 1;
            for (const Voice& v : voices) {
                const auto i = v.joins.find(ends(t));
                if (&v == &trial || i == v.joins.end() || (t.exact && i->second.gap != t.gap) || (!same.empty() && same[0]->gap != i->second.gap)) continue;
                same.push_back(&i->second);
                sure = std::min(sure, i->second.p);
                who += (who.empty() ? "" : "+") + string(v.name);
            }
            if (same.size() + 1 < voices.size() || beside[t.a].size() != 1 || beside[t.b].size() != 1) continue;
            agree(same, who + "_outvoting_trial", sure, true);
        }
    // Do the reads bear it out?
    const vector<Proof> proofs = witnesses ? witnesses->weigh(agreed, out.links) : vector<Proof>(agreed.size());
    size_t doubted = 0;
    for (size_t i = 0; i < agreed.size(); ++i) {
        Join j = agreed[i];
        const Proof& p = proofs[i];
        string why = witnesses ? doubt(p) : "", seen;
        if (witnesses) {
            seen = evidence(p);
            if (care.letters) {
                // Letters that the contigs have, and that are given up only because something behind them is wrong, need no new proof.
                const string x = leave(contigs, j.a, j.trimA), y = enter(contigs, j.b, j.trimB);
                const size_t n = j.text.size();
                const auto ofContig = [&](size_t k) { return !disputed(x, y, n, k) && ((k < x.size() && j.text[k] == x[k]) || (n - k <= y.size() && j.text[k] == y[y.size() - (n - k)])); };
                const int cut = j.trimA;
                for (const Lone& q : p.lone) if (!ofContig(static_cast<size_t>(q.at))) j.lone.push_back(q);
                // Where the solvers know no letter because of what a read says outside its molecule, the reads that lie in the join may well prove one.
                if (fair) for (size_t k = 0; k < n; ++k) if (j.text[k] == 'N' && p.text[k] != 'N' && !differ[i].count(static_cast<int>(k) - j.trimA)) { j.text[k] = p.text[k]; fired::add(fired::LayerForeign); }
                for (size_t k = 0; k < n; ++k) if (p.text[k] != j.text[k] && !ofContig(k)) j.text[k] = 'N';
                j.lone.erase(std::remove_if(j.lone.begin(), j.lone.end(), [&](const Lone& q) { return j.text[static_cast<size_t>(q.at)] == 'N'; }), j.lone.end());
                j = trimmed(contigs, j);
                vector<Lone> lone;                               // letters that went back to the contigs are theirs
                for (Lone q : j.lone) { q.at -= cut - j.trimA; if (q.at >= 0 && q.at < static_cast<int>(j.text.size())) lone.push_back(q); }
                j.lone.swap(lone);
            }
            if (why.empty()) { j.p = std::min(j.p, 1 - p.wrong); j.sure = std::min(j.sure, 1 - p.wrong); }
        }
        if (why.empty() && j.text.find(string(kShortestRun, 'N')) != string::npos) why = "too many letters are not proven";    // for every program a gap
        out.log.push_back(say("place a=%s b=%s by=%s gap=%d cut=%d,%d p=%.5f%s agreed=%s text=%s -> %s%s%s", endName(j.a).c_str(), endName(j.b).c_str(), j.reason.c_str(), j.gap, j.trimA, j.trimB, j.p, seen.c_str(),
                              agreed[i].text.empty() ? "-" : agreed[i].text.c_str(), j.text.empty() ? "-" : j.text.c_str(), why.empty() ? "joined" : p.copy ? "open" : "linked", why.empty() ? "" : ": ", why.c_str()));
        if (why.empty()) {
            if (j.reason.find("_leaning") != string::npos) fired::add(fired::LayerConfirm);
            if (*madeBy(j)) fired::add(fired::LayerOutvoted);
            out.joins.push_back(std::move(j));
            continue;
        }
        ++doubted;
        if (p.copy) continue;                                    // it may be the neighbour of the other copy: not even a link
        j.reason += ", " + why;
        out.links.push_back(loosened(std::move(j)));
    }
    auto order = [](const Join& x, const Join& y) { return ends(x) < ends(y); };
    ::steady::sort(out.joins.begin(), out.joins.end(), order);
    ::steady::sort(out.links.begin(), out.links.end(), order);
    for (const Join& j : out.links) out.log.push_back(say("place a=%s b=%s by=%s gap=%d spread=%.0f p=%.5f -> linked", endName(j.a).c_str(), endName(j.b).c_str(), j.reason.c_str(), j.gap, j.spread, j.p));
    if (out.joins.empty() && out.links.empty()) {
        size_t others = 0;
        for (const Voice& v : voices) if (&v != &trial) others += v.joins.size() + v.links.size();
        if (trial.joins.empty() && trial.links.empty()) out.quiet = others ? "the step that learns from this sample's own contigs found no place sure enough" : "no reads lead from one open end to another";
        else out.quiet = "no two ways of reading the evidence agree on a place";
    }
    out.log.push_back(say("sum joins=%zu links=%zu agreed=%zu doubted=%zu named odds=%zu+%zu trial=%zu+%zu local=%zu+%zu", out.joins.size(), out.links.size(), agreed.size(), doubted, voices[0].joins.size(), voices[0].links.size(),
                          voices[1].joins.size(), voices[1].links.size(), voices[2].joins.size(), voices[2].links.size()));
    return out;
}

endstate::Learning learning(const Care& care) {
    endstate::Learning w;
    w.shortContigs = care.thin;
    w.ownNumbers = true;
    return w;
}

Named ask(const vector<string>& contigs, const vector<char>& closed, const endstate::State& s, const std::function<oneplace::PairSource()>& open, int threads, const Care& care) {
    Named n;
    n.by[Odds] = odds::solve(s, threads);
    n.by[Trial] = trial::solve(contigs, closed, open, threads, learning(care));
    n.by[Local] = local::solve(s, threads);
    return n;
}

namespace {

// A way through short pieces was proven step by step. A stretch that is longer than each of its steps, and that the genome has twice there, shows
// only when all of it is laid out: the reads are asked once more, about the distance from contig to contig. The letters stay.
Decided whole(const Decided& d, Witnesses& witnesses) {
    vector<Join> ways;
    for (const Join& j : d.joins) if (!j.through.empty()) ways.push_back(j);
    if (ways.empty()) return d;
    const vector<Proof> proofs = witnesses.weigh(ways, d.links);
    Decided r = d;
    r.joins.clear();
    size_t k = 0;
    for (Join j : d.joins) {
        if (j.through.empty()) { r.joins.push_back(std::move(j)); continue; }
        const Proof& p = proofs[k++];
        const string why = doubt(p);
        r.log.push_back(say("place a=%s b=%s pieces=%zu gap=%d p=%.5f%s -> %s%s%s", endName(j.a).c_str(), endName(j.b).c_str(), j.through.size(), j.gap, j.p, evidence(p).c_str(), why.empty() ? "joined" : p.copy ? "open" : "linked", why.empty() ? "" : ": ", why.c_str()));
        if (why.empty()) { j.p = std::min(j.p, 1 - p.wrong); j.sure = std::min(j.sure, 1 - p.wrong); r.joins.push_back(std::move(j)); continue; }
        if (p.copy) continue;
        j.reason += ", " + why;
        r.links.push_back(loosened(std::move(j)));
    }
    return r;
}

// The solvers see the contigs in an order and on a strand that the letters choose: the longest first. This is the way there and back.
struct Order {
    vector<int> from, to;                // number there -> number here, and back
    vector<char> turn;                   // by number here: the other strand
    Order(const vector<string>& contigs) : to(contigs.size()), turn(contigs.size(), 0) {
        vector<string> x(contigs);
        for (size_t c = 0; c < x.size(); ++c) {
            string other = endstate::rc(x[c]);
            if (other < x[c]) { x[c].swap(other); turn[c] = 1; }
            from.push_back(static_cast<int>(c));
        }
        std::stable_sort(from.begin(), from.end(), [&](int a, int b) { return x[a].size() != x[b].size() ? x[a].size() > x[b].size() : x[a] < x[b]; });
        for (size_t k = 0; k < from.size(); ++k) to[static_cast<size_t>(from[k])] = static_cast<int>(k);
    }
    int there(int e) const { return 2 * to[static_cast<size_t>(e >> 1)] + ((e & 1) ^ turn[static_cast<size_t>(e >> 1)]); }
    int back(int e) const { const int c = from[static_cast<size_t>(e >> 1)]; return 2 * c + ((e & 1) ^ turn[static_cast<size_t>(c)]); }
    // Names of ends in a line of the log: 12:R
    string line(const string& l, bool home) const {
        string r;
        for (size_t i = 0; i < l.size();) {
            size_t j = i;
            while (j < l.size() && l[j] >= '0' && l[j] <= '9') ++j;
            if (j > i && j - i < 9 && j + 1 < l.size() && l[j] == ':' && (l[j + 1] == 'L' || l[j + 1] == 'R') && (i == 0 || l[i - 1] == '=' || l[i - 1] == ',' || l[i - 1] == ' ')) {
                const int c = std::stoi(l.substr(i, j - i)) - 1;
                if (c >= 0 && c < static_cast<int>(from.size())) {
                    const int e = 2 * c + (l[j + 1] == 'R');
                    r += endName(home ? back(e) : there(e));
                    i = j + 2;
                    continue;
                }
            }
            j = std::max(j, i + 1);
            r += l.substr(i, j - i);
            i = j;
        }
        return r;
    }
    void move(Decided& d, bool home) const {
        for (auto* list : {&d.joins, &d.links, &d.leaning, &d.torn}) {
            for (Join& j : *list) {
                j.a = home ? back(j.a) : there(j.a);
                j.b = home ? back(j.b) : there(j.b);
                for (Passed& q : j.through) q.end = home ? back(q.end) : there(q.end);
                if (j.a > j.b) j = turned(j);
            }
            ::steady::sort(list->begin(), list->end(), [](const Join& x, const Join& y) { return ends(x) < ends(y); });
        }
        for (Growth& g : d.grown) {
            g.end = home ? back(g.end) : there(g.end);
            if (g.last >= 0) g.last = home ? back(g.last) : there(g.last);
        }
        ::steady::sort(d.grown.begin(), d.grown.end(), [](const Growth& x, const Growth& y) { return x.end < y.end; });
        for (string& l : d.log) l = line(l, home);
    }
};

// Leaves open what may have a second neighbour that no molecule has shown (second_layer_second.h). Not even a link: the neighbour itself is in doubt.
void onlyWay(Decided& d, const endstate::State& s) {
    vector<Join> all(d.joins);
    all.insert(all.end(), d.links.begin(), d.links.end());
    string learned;
    const vector<Second> r = seconds(s, all, &learned);
    d.log.push_back(learned);
    size_t k = 0;
    for (vector<Join>* list : {&d.joins, &d.links}) {
        vector<Join> kept;
        for (Join& j : *list) {
            const Second& z = r[k++];
            if (z.p <= barRisk()) { kept.push_back(std::move(j)); continue; }
            d.log.push_back(say("place a=%s b=%s gap=%d molecules=%d other_ways=%d p_other=%.3g -> open: another end goes on with the same letters", endName(j.a).c_str(), endName(j.b).c_str(), j.gap, z.molecules, z.ways, z.p));
            fired::add(fired::LayerSecond);
        }
        list->swap(kept);
    }
}

// Which of the two mates the machine read first says nothing about the molecule: here the one that is smaller by its letters comes first. Else
// the pairs would have other numbers when the two read files are given the other way round, and with them the draws of the trial.
oneplace::PairSource smallerFirst(oneplace::PairSource next) {
    if (!next) return next;
    return [next](oneplace::Pair& p) {
        if (!next(p)) return false;
        if (std::tie(p.seq[1], p.qual[1]) < std::tie(p.seq[0], p.qual[0])) { p.seq[0].swap(p.seq[1]); p.qual[0].swap(p.qual[1]); }
        return true;
    };
}

}  // namespace

Decided solve(const vector<string>& contigs, const vector<char>& closed, const oneplace::Graph& graph, const std::function<oneplace::PairSource()>& source, int threads, const Care& care, Named* named, bool known, size_t own) {
    readBar();
    const auto open = [&] { return smallerFirst(source()); };
    const Order order(contigs);
    vector<string> x;
    vector<char> done;
    for (const int c : order.from) {
        x.push_back(order.turn[static_cast<size_t>(c)] ? endstate::rc(contigs[static_cast<size_t>(c)]) : contigs[static_cast<size_t>(c)]);
        done.push_back(static_cast<size_t>(c) < closed.size() && closed[static_cast<size_t>(c)]);
    }
    const endstate::State s = endstate::makeState(x, done, graph, open, threads, learning(care));
    Named fresh;
    Named& n = named ? *named : fresh;
    if (known) for (Decided& d : n.by) order.move(d, false);
    else n = ask(x, done, s, open, threads, care);
    Witnesses witnesses(s, threads);
    Decided out = vote(x, n, &witnesses, care);
    if (env::on("TESSERACT_LAYER_SECOND", false)) onlyWay(out, s);
    order.move(out, true);
    if (own < contigs.size()) {
        out = throughPieces(out, contigs, own);
        order.move(out, false);
        out = whole(out, witnesses);
        order.move(out, true);
    }
    if (env::on("TESSERACT_LAYER_GROW", false)) {
        vector<char> taken(2 * contigs.size(), 0);
        for (const Join& j : out.joins) taken[static_cast<size_t>(j.a)] = taken[static_cast<size_t>(j.b)] = 1;
        for (const Growth& g : out.grown) taken[static_cast<size_t>(g.end)] = 1;
        const vector<Grown> all = grow(s, threads);
        const auto more = [&](Growth& g, const Grown& x) {
            const int from = static_cast<int>(g.text.size());
            g.text += x.text;
            for (size_t i = 0; i < x.text.size(); ++i) {
                g.wrong = std::max(g.wrong, static_cast<double>(x.wrong[i]));
                const auto row = std::find_if(x.counted.begin(), x.counted.end(), [&](const Lone& l) { return l.at == static_cast<int>(i); });
                if (row != x.counted.end()) g.lone.push_back({from + row->at, row->wrong, row->count});
                else if (x.molecules[i] == 1) g.lone.push_back({from + static_cast<int>(i), x.wrong[i]});
            }
        };
        for (Growth& g : out.grown) if (g.last >= 0) more(g, all[static_cast<size_t>(order.there(g.last))]);      // behind the piece it goes on
        for (size_t e = 0; e < all.size(); ++e) {
            Growth g;
            g.end = order.back(static_cast<int>(e));
            if (all[e].text.size() < 2 || taken[static_cast<size_t>(g.end)] || static_cast<size_t>(g.end >> 1) >= own) continue;
            more(g, all[e]);
            out.grown.push_back(std::move(g));
        }
        ::steady::sort(out.grown.begin(), out.grown.end(), [](const Growth& x, const Growth& y) { return x.end < y.end; });
        const Breaks k = learnBreaks(s);
        out.log.push_back(say("learned a_read_breaks_off_per_letter towards_its_first=%.3g towards_its_last=%.3g wrong_at_the_rim=%.3g,%.3g", k.five, k.three, k.rimFive, k.rimThree));
    }
    for (Decided& d : n.by) order.move(d, true);
    vector<string> learned{witnesses.learned()};
    for (int k = 0; k < kSolvers; ++k) {
        if (!n.by[k].idle.empty()) learned.push_back(string(solverName(k)) + " idle: " + n.by[k].idle);
        for (const string& l : n.by[k].log) if (l.compare(0, 6, "place ") != 0) learned.push_back(string(solverName(k)) + " " + l);
    }
    out.log.insert(out.log.begin(), learned.begin(), learned.end());
    out.idle = n.by[Trial].idle;                                 // without it nothing can be agreed on
    return out;
}

}  // namespace secondlayer
}  // namespace ts
