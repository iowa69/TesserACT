// The route solver (route_solution.h) behind the general connection of knot_solver.h.
//
// route_solution.h is the solver as it passed its blind test (the design notes); the
// mathematics is not touched here. This file holds what surrounds it, taken over from the program of that test
// (drive.cpp, ask.h): how the library is learned when only a part of its pairs was drawn, how one knot is asked
// from every exit, and when a knot is given up. One thing is added: an answer that wants to be sure is weighed a second
// time with depth silenced (onPairsAlone), which can only make it less sure.
#include "knot_solver.h"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmisleading-indentation"      // many short statements on one line
#include "route_solution.h"
#include "steady_sort.h"
#pragma GCC diagnostic pop

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace ts {
namespace knots {

namespace {

constexpr int kPhantoms = 60;            // knots cut from the library itself, with a known answer: the self-test
constexpr int kLeastPhantoms = 30;       // fewer than this tell nothing about how far the solver may be trusted
constexpr int kLarge = 10;               // in a knot with more pieces the first run says which exits have no hope
constexpr double kKnotLimit = 5;         // no further exit of a knot is asked after this many limits of a single solve
constexpr double kSelfTestLimit = 1200;  // work allowed for the whole self-test
constexpr double kWeighAgain = 0.99;     // from this probability on an answer is weighed again with depth silenced

class RouteSolver : public Solver {
public:
    explicit RouteSolver(double limit) : limit_(limit) {}
    const char* name() const override { return "route"; }

    bool learn(Library&& in, std::string& report) override {
        std::vector<route::Pair> pairs(in.pairs.size());
        for (size_t i = 0; i < pairs.size(); ++i) { pairs[i].a = std::move(in.pairs[i].a); pairs[i].b = std::move(in.pairs[i].b); }
        in.pairs = std::vector<Pair>();
        if (!lib_.learn(in.single, pairs, in.threads)) { report = "learning failed: " + lib_.why; return false; }
        if (in.kept < 1) correctForSample(in.kept);
        route::Work& w = route::work();
        w = {0, kSelfTestLimit, nullptr};
        bool whole = true;
        try { route::calibrate(lib_, in.single, pairs, in.word, kPhantoms, in.threads); }
        catch (const route::OutOfWork&) { whole = false; }
        const double used = w.used;
        w = route::Work();
        lib_.mapped = std::vector<route::Library::Mapped>();
        char b[700];
        std::snprintf(b, sizeof b,
                      "read=%d fragment=%.0f+-%.0f longest=%d fragments_per_base=%.4f glued=%.2e twins=%.3f errors=%.4f/%.4f traps=%.1e unevenness=%.3f/%.0f,%.3f/%.0f "
                      "shift=%.1f self_test=%d right=%d temperature=%.3f lapse=%.4f work=%.1f",
                      lib_.readLen, lib_.meanL, lib_.sdL, lib_.Lmax, lib_.rho, lib_.h, lib_.twin, lib_.errAt(0, 50, 100), lib_.errAt(1, 50, 100), lib_.trapDen, lib_.s1, lib_.l1,
                      lib_.s2, lib_.l2, lib_.shiftSd, lib_.phantoms, lib_.phantomRight, lib_.temp, lib_.lapse, used);
        report = b;
        if (!whole) { report += " (self-test cut short)"; return false; }
        if (lib_.phantoms < kLeastPhantoms) { report += " (self-test too small)"; return false; }
        return true;
    }

    std::vector<Answer> solve(Knot&& k) const override {
        std::vector<Answer> out;
        route::Place place;
        for (Piece& p : k.pieces) place.pieces.push_back({std::move(p.seq), p.end});
        for (const Link& l : k.links) place.links.push_back({l.from, l.to, l.overlap});
        for (Pair& p : k.pairs) place.pairs.push_back({std::move(p.a), std::move(p.b)});
        k.pairs = std::vector<Pair>();
        const size_t inner = static_cast<size_t>(std::count_if(place.pieces.begin(), place.pieces.end(), [](const route::Piece& p) { return !p.anchor; }));
        const bool large = inner > static_cast<size_t>(kLarge);
        std::set<int> hopeless;
        double spent = 0;
        for (const int from : k.exits) {
            Answer a;
            a.from = from;
            if (hopeless.count(from)) a.why = "no hope in the first run";
            else if (spent > kKnotLimit * limit_) a.why = "work limit of the knot";
            else ask(place, k, from, large ? &hopeless : nullptr, a, spent);
            out.push_back(std::move(a));
        }
        return out;
    }

private:
    // The sample is thinner than the library: undo its own correction for fragments that share both ends by chance,
    // scale, correct again.
    void correctForSample(double kept) {
        double r0 = 0;
        for (int L = 1; L <= lib_.Lmax; L++) r0 += 2 * (1 - std::exp(-lib_.rho * lib_.f[L] / 2));
        r0 /= kept;
        double x = r0;
        for (int it = 0; it < 50; it++) {
            double y = 0;
            for (int L = 1; L <= lib_.Lmax; L++) y += 2 * (1 - std::exp(-x * lib_.f[L] / 2));
            if (y <= 0) break;
            x *= r0 / y;
            if (x > 5 * r0) break;
        }
        const double nat = std::min(5.0, x / r0);
        lib_.twin = std::min(0.95, std::max(0.0005, 1 - (1 - lib_.dup) * nat));
        lib_.rho = x;
    }

    // One exit: first towards the nearest other end, then towards the end where the best solution leads.
    void ask(route::Place& P, const Knot& k, int from, std::set<int>* hopeless, Answer& out, double& spent) const {
        std::vector<int> dist(2 * P.pieces.size(), -1), queue{from};
        dist[static_cast<size_t>(from)] = 0;
        for (size_t h = 0; h < queue.size(); ++h) {
            const int at = queue[h];
            if (h && P.pieces[static_cast<size_t>(at / 2)].anchor) continue;
            for (const route::Link& l : P.links)
                for (int r = 0; r < 2; ++r) {
                    const int u = r ? l.to ^ 1 : l.from, v = r ? l.from ^ 1 : l.to;
                    if (u == at && dist[static_cast<size_t>(v)] < 0) { dist[static_cast<size_t>(v)] = dist[static_cast<size_t>(u)] + 1; queue.push_back(v); }
                }
        }
        std::vector<int> goals;
        for (const int e : k.exits) if (e / 2 != from / 2 && dist[static_cast<size_t>(e ^ 1)] > 0) goals.push_back(e ^ 1);
        if (goals.empty()) { out.why = "no other end within reach"; return; }
        ::steady::sort(goals.begin(), goals.end(), [&](int x, int y) { return dist[static_cast<size_t>(x)] != dist[static_cast<size_t>(y)] ? dist[static_cast<size_t>(x)] < dist[static_cast<size_t>(y)] : x < y; });

        route::Work& w = route::work();
        route::Answer best;
        bool have = false, cut = false, silent = false;
        double used = 0, margin = 0, bestMargin = 0;
        std::set<int> tried;
        for (int turn = 0, goal = goals[0]; turn < 3 && !tried.count(goal) && !cut; ++turn) {
            tried.insert(goal);
            P.A = from;
            P.E = goal;
            route::Options opt;
            opt.elsewhere = k.elsewhere;
            w = {0, limit_};
            try {
                route::Solver s(lib_, opt);
                s.build(P);
                route::Answer a = s.run();
                margin = 0;
                if (hopeless && turn == 0) judge(s, k.exits, *hopeless);
                double top = -1e300;
                int next = goal;
                for (const auto& x : s.all)
                    if (!x.st.empty() && x.total() > top) {
                        const int z = s.back(x.st[0]).back();
                        if (z != from && P.pieces[static_cast<size_t>(z / 2)].anchor && z / 2 != from / 2) { top = x.total(); next = z; }
                    }
                if (a.p >= kWeighAgain) {
                    used += w.used;
                    w = {0, limit_};
                    const double p = onPairsAlone(s, a.walk, margin);
                    if (p < a.p) { a.apart = std::max(a.apart, 1 - p); a.p = p; a.raw = std::min(a.raw, p); silent = true; }
                }
                if (!have || a.p > best.p) { best = std::move(a); bestMargin = margin; have = true; }
                goal = next;
            } catch (const route::OutOfWork&) { cut = true; }
            used += w.used;
        }
        w = route::Work();
        spent += std::max(used, 1e-9);
        out.work = used;
        if (!have) { out.why = "work limit"; return; }
        out.walk = best.walk;
        out.second = best.second;
        out.p = best.p;
        out.p2 = best.p2;
        out.why = silent && best.p < kWeighAgain ? "only depth speaks for it, not the pairs" : against(best, cut);
        char alone[24] = "-", b[440];                              // log odds of the pairs alone, when they were asked
        if (bestMargin != 0) std::snprintf(alone, sizeof alone, "%.1f", bestMargin);
        std::snprintf(b, sizeof b, "among=%.5f apart=%.4f other=%.4f hole=%.4f letters=%.4f misfit=%.1f/%.1f pairs=%s loose=%d walks=%d%s used=%d work=%.2f", best.raw, best.apart, best.other,
                      best.hole, best.letters, best.misfit, best.expect, alone, best.loose, best.walks, best.capped ? "(cut)" : "", best.used, used);
        out.more = b;
    }

    // How sure the pairs alone are of `walk`. A repeat no molecule crosses can be left by every way out: the same pieces,
    // joined to each other in another way. Between such solutions only the pairs may decide. The depth may not: it is the
    // same in all of them, but the solver lays its cells along each walk anew, and where the coverage is ragged the same
    // pairs in other cells were worth 8 nats and more (a real case: 739 bases twice, 4.6 kb apart, the piece between left out
    // with p = 0.994 and not one pair for it). So the solution is set against every other way to join its own pieces,
    // with one level of depth for the whole place. What all of them explain alike cancels; what is left are the pairs that
    // cross in one and not in the other. margin: log odds against the best other way (999: there is none). The temperature
    // of the self-test has no part in it: it answers for the depth, and that is out.
    static double onPairsAlone(route::Solver& s, const std::vector<int>& walk, double& margin) {
        using State = route::Solver::State;
        int top = -1;
        for (size_t i = 0; i < s.all.size(); ++i)
            if (!s.all[i].st.empty() && s.back(s.all[i].st[0]) == walk && (top < 0 || s.all[i].total() > s.all[static_cast<size_t>(top)].total())) top = static_cast<int>(i);
        if (top < 0) return 0;
        const State mine = s.all[static_cast<size_t>(top)].st;
        const std::vector<int> pieces = route::Solver::contents(mine);
        std::vector<State> others;
        for (const auto& x : s.all) if (!x.st.empty() && x.st[0] != mine[0] && route::Solver::contents(x.st) == pieces) others.push_back(x.st);
        joinedAnew(s, mine, others);
        std::set<State> seen;
        s.mood = 0;
        s.setShift(0);
        s.flatLevel = true;
        const double here = s.score(mine);
        std::map<std::vector<int>, double> rival;                  // by the walk from our exit: the best solution with it
        for (State& t : others) {
            route::Solver::normal(t);
            if (t[0] == mine[0] || !seen.insert(t).second) continue;
            double& q = rival.insert({t[0], -1e300}).first->second;
            q = std::max(q, s.score(t) - here);
        }
        s.flatLevel = false;
        double sum = 1;
        margin = 999;
        for (const auto& r : rival) { sum += std::exp(std::min(700.0, r.second)); margin = std::min(margin, -r.second); }
        return 1 / sum;
    }

    // Every way to join the pieces of a solution anew by one cut: the first walk and another one exchange what follows a
    // piece both visit; in the first walk alone a stretch between two opposite visits is turned round, or stretches between
    // visits of one piece change places.
    static void joinedAnew(const route::Solver& s, const route::Solver::State& mine, std::vector<route::Solver::State>& out) {
        const std::vector<int>& w = mine[0];
        const auto at = [](const std::vector<int>& v, size_t i) { return v.begin() + static_cast<std::ptrdiff_t>(i); };
        for (size_t q = 1; q < mine.size(); ++q)
            for (const std::vector<int>& v : {mine[q], route::Solver::flip(mine[q])})
                for (size_t i = 1; i + 1 < w.size(); ++i)
                    for (size_t j = 1; j + 1 < v.size(); ++j) {
                        if (w[i] != v[j]) continue;
                        route::Solver::State t = mine;
                        t[0].assign(w.begin(), at(w, i));
                        t[0].insert(t[0].end(), at(v, j), v.end());
                        t[q].assign(v.begin(), at(v, j));
                        t[q].insert(t[q].end(), at(w, i), w.end());
                        out.push_back(std::move(t));
                    }
        for (size_t i = 1; i + 1 < w.size(); ++i)
            for (size_t j = i + 1; j + 1 < w.size(); ++j) {
                if (w[i] != (w[j] ^ 1)) continue;
                route::Solver::State t = mine;
                std::reverse(t[0].begin() + static_cast<std::ptrdiff_t>(i), t[0].begin() + static_cast<std::ptrdiff_t>(j) + 1);
                for (size_t k = i; k <= j; ++k) t[0][k] ^= 1;
                out.push_back(std::move(t));
            }
        std::vector<route::Solver::State> order;
        s.reorder(route::Solver::State{w}, order, 600);
        for (const auto& o : order) {
            route::Solver::State t = mine;
            t[0] = o[0];
            out.push_back(std::move(t));
        }
    }

    static const char* against(const route::Answer& a, bool cut) {
        if (a.p >= 0.99) return "";
        if (cut) return "work limit";
        if (a.walk.empty()) return "the ends do not belong together";
        const std::pair<double, const char*> most = std::max({std::make_pair(a.apart, "another end"), std::make_pair(a.p2, "another walk"), std::make_pair(a.hole, "a hole in the graph"),
                                                               std::make_pair(a.letters, "letters in doubt"), std::make_pair(a.other - a.hole - a.letters, "pairs it cannot explain or a search cut short")},
                                                              [](const auto& x, const auto& y) { return x.first < y.first; });
        return most.second;
    }

    // A large knot: one solution of the whole already says for every exit whether its best walk stands out.
    static void judge(route::Solver& s, const std::vector<int>& exits, std::set<int>& hopeless) {
        double top = -1e300;
        for (const auto& x : s.all) top = std::max(top, x.total());
        std::map<int, std::map<std::vector<int>, double>> by;
        for (const auto& x : s.all) {
            if (!(x.total() > top - 30)) continue;
            for (const auto& walk : x.st) {
                if (walk.size() < 2) continue;
                const std::vector<int> a = s.back(walk);
                for (const std::vector<int>& v : {a, route::Solver::flip(a)}) {
                    double& q = by[v.front()].insert({v, -1e300}).first->second;
                    q = std::max(q, x.total() - top);
                }
            }
        }
        for (const int e : exits) {
            double sum = 0, most = 0;
            for (const auto& y : by[e]) { const double q = std::exp(y.second); sum += q; most = std::max(most, q); }
            if (sum <= 0 || most / sum < 0.3 || most < 0.1) hopeless.insert(e);
        }
    }

    double limit_;
    route::Library lib_;
};

}  // namespace

std::unique_ptr<Solver> makeRouteSolver(double limit) { return std::unique_ptr<Solver>(new RouteSolver(limit)); }
std::unique_ptr<Solver> makeKnotSolver() { return makeRouteSolver(); }

}  // namespace knots
}  // namespace ts
