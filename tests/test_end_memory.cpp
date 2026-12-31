// The questions at the contig ends of a large sample (TESSERACT_LEAN): the bridge prover, the solver and the evidence stage answer the same as before, with less
// memory: many short thin contigs, some joined by the graph and some parted at a thin place. And without memory for a part of it that part is left out,
// and the answers of the others stay.
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <new>

namespace {
std::atomic<long long> inUse{0}, most{0}, allowed{0};       // of everything that is taken with new; 0: as much as is asked
constexpr std::size_t kHead = 16;
void* take(std::size_t n) {
    const long long limit = allowed;
    if (limit && inUse + static_cast<long long>(n) > limit) throw std::bad_alloc();
    char* p = static_cast<char*>(std::malloc(n + kHead));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const long long now = inUse += static_cast<long long>(n);
    for (long long m = most; now > m && !most.compare_exchange_weak(m, now);) {}
    return p + kHead;
}
void give(void* p) noexcept {
    if (!p) return;
    char* q = static_cast<char*>(p) - kHead;
    inUse -= static_cast<long long>(*reinterpret_cast<std::size_t*>(q));
    std::free(q);
}
}  // namespace
void* operator new(std::size_t n) { return take(n); }
void* operator new[](std::size_t n) { return take(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept { try { return take(n); } catch (const std::bad_alloc&) { return nullptr; } }      // of std::stable_sort
void* operator new[](std::size_t n, const std::nothrow_t&) noexcept { try { return take(n); } catch (const std::bad_alloc&) { return nullptr; } }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { give(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { give(p); }

#include "test_env.h"
#include "end_bridge.h"
#include "end_samples.h"
#include "evidence_stage.h"
#include "util.h"

using namespace samples;

namespace {
int checks = 0, failed = 0;
void check(bool ok, const string& what) { ++checks; if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); } }
void lean(bool on) { setenv("TESSERACT_LEAN", on ? "1" : "0", 1); }
template <class Fn> long long peakOf(Fn&& fn) { const long long before = inUse; most = before; fn(); return most - before; }

// every answer in all its letters
string all(const Answer& a) {
    string t;
    char b[256];
    for (const Decision& d : a.d) {
        std::snprintf(b, sizeof b, "%d %d %d %d %d %a %a %a %d ", static_cast<int>(d.kind), d.a, d.b, d.trimA, d.trimB, d.p, d.length, d.spread, static_cast<int>(d.offReads));
        t += b + d.text + " " + d.guess + " " + d.why + "\n";
    }
    return t;
}

// genomes in contigs of about a thousand letters: of three neighbours one pair meets in the graph, one lost its link, one is parted by a gap that hardly a read shows
Raw thin(int contigs) {
    std::mt19937 rng(4242);
    Raw o;
    o.seed = 77;
    o.graph.overlap = kOverlap;
    for (int g = 0; g < contigs / 40; ++g) {
        const string t = random(rng, 40 * 1000);
        const int genome = static_cast<int>(o.genomes.size());
        o.genomes.push_back(t);
        o.depth.push_back(6 + g % 9);
        string last;
        int at = 0;
        for (int i = 0; i < 40; ++i) {
            const int end = i == 39 ? static_cast<int>(t.size()) : at + 700 + static_cast<int>(rng() % 500);
            if (end >= static_cast<int>(t.size()) - 200) { o.contig("g" + std::to_string(genome) + "last", t.substr(at)); o.piece("g" + std::to_string(genome) + "last", t.substr(at)); break; }
            const string name = "g" + std::to_string(genome) + "c" + std::to_string(i);
            o.contig(name, t.substr(at, end - at));
            o.piece(name, t.substr(at, end - at));
            if (!last.empty()) o.link(last + "+", name + "+");
            last = i % 3 == 0 ? name : "";
            if (i % 3 == 2) { o.holes.push_back({genome, end, end + 20, 0.3}); at = end + 20; }
            else at = end - kOverlap;
        }
    }
    o.chromosome(40);
    return o;
}

}  // namespace

int main() {
    using ts::endsolver::Params;
    const Raw r = thin(1200);
    const State s = state(r, r.sequence(), 3);
    const double ends = s.ends();
    Params params;
    params.relatives = 50;

    lean(false);
    Answer bridge0, solved0, asked0;
    const long long before = peakOf([&] { bridge0 = ts::endbridge::solve(s, 3); });
    solved0 = ts::endsolver::solve(s, 3, params);
    asked0 = solved0;
    ts::evidencestage::ask(s, asked0, 1, {}, 3);

    lean(true);
    Answer bridge1, solved1, asked1;
    const long long after = peakOf([&] { bridge1 = ts::endbridge::solve(s, 3); });
    solved1 = ts::endsolver::solve(s, 3, params);
    asked1 = solved1;
    const long long evidence = peakOf([&] { ts::evidencestage::ask(s, asked1, 1, {}, 3); });

    size_t joins = 0, more = 0;
    for (const Decision& d : solved0.d) joins += d.kind != Decision::Open;
    for (const Decision& d : asked0.d) more += d.kind != Decision::Open;
    std::printf("%.0f ends, %zu molecules, %zu joins and links by the solver, %zu with the evidence\n", ends, s.fragments.size(), joins, more);
    check(joins > 300 && more > joins, "the sample asks all of them");
    check(all(bridge0) == all(bridge1), "the bridge prover answers the same");
    check(all(solved0) == all(solved1), "the solver answers the same");
    check(all(asked0) == all(asked1), "the evidence stage answers the same");
    std::printf("bridge prover: %.0f bytes an end, before %.0f; evidence stage %.0f\n", static_cast<double>(after) / ends, static_cast<double>(before) / ends, static_cast<double>(evidence) / ends);
    check(static_cast<double>(after) < 0.35 * static_cast<double>(before), "the bridge prover keeps of an end what is asked later: " + std::to_string(after) + " of " + std::to_string(before));

    // a part that finds no room is left out, and what the others have said stays
    Params alone = params;
    alone.bridges = false;
    const string without = all(ts::endsolver::solve(s, 3, alone));
    const size_t left = ts::util::stepsLeftOut().size();
    std::vector<std::pair<double, string>> asked;
    Params short_ = params;
    short_.room = [&](double bytes, const char* step) { asked.push_back({bytes, step}); return false; };
    check(all(ts::endsolver::solve(s, 3, short_)) == without, "no room for the bridges: the solver's answers stay");
    check(asked.size() == 1 && asked[0].first >= static_cast<double>(after), "the bridge prover asks for what it takes");
    check(ts::evidencestage::needs(s) >= static_cast<double>(evidence), "the evidence stage asks for what it takes");
    short_.room = [&](double, const char*) { allowed = inUse + after / 2; return true; };
    const string denied = all(ts::endsolver::solve(s, 1, short_));
    allowed = 0;
    check(denied == without, "the memory ends within the bridges: the solver's answers stay");
    check(ts::util::stepsLeftOut().size() == left + 1, "and the log says so once");
    asked1 = solved1;
    allowed = inUse + evidence / 2;
    bool thrown = false;
    try { ts::evidencestage::ask(s, asked1, 1, {}, 1); } catch (const std::bad_alloc&) { thrown = true; }
    allowed = 0;
    check(thrown && all(asked1) == all(solved1), "the memory ends within the evidence stage: the answer is as it was");

    std::printf("%d checks, %d failed\n", checks, failed);
    return failed != 0;
}
