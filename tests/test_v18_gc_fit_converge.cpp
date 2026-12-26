// R1 (v1.8, TESSERACT_GC_FIT_CONVERGE, default off): the GC-depth fit behind the GC-aware
// repeat test iterates to a damped, smoothed fixed point and decides "biased" from gc_bias.
//
// The release fit is eight undamped multiplicative rounds gated on the spread of the fitted
// curve. On an unbiased library the per-bin medians feed back on each other, the spread grows
// past the gate and the thresholds of a library with no GC bias are moved (K. pneumoniae
// K. pneumoniae library 1: gc_bias 0.78, spread 1.14 -> 2.53, applied=1).
//
// Fixtures (isolated unitigs, so only the constructor's fit runs):
//   biased    depth = theta x exp(0.11 x (GC - 50)), as on the NextSeq 2x300 STEC isolates;
//   unbiased  depth = theta x lognormal noise, independent of GC, plus a few 2x repeats.
// Checks: the smoothing kernel; flag off = release line, no [gc-fit] line; flag on converges on
// both, recovers the biased curve and applies it, and leaves the unbiased library untouched.
#include <cmath>
#include <map>
#include <random>

#include "steady_draws.h"
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;

namespace {

std::string gcSeq(size_t n, double gc, std::mt19937& rng) {
    draws::uniform_real_distribution<double> u(0.0, 1.0);
    std::string s(n, 'A');
    for (char& b : s) {
        const bool strong = u(rng) < gc;
        const bool second = u(rng) < 0.5;
        b = strong ? (second ? 'G' : 'C') : (second ? 'A' : 'T');
    }
    return s;
}

ts::UnitigGraph graphOf(bool biased, unsigned seed) {
    std::mt19937 rng(seed);
    draws::normal_distribution<double> noise(0.0, biased ? 0.05 : 0.30);
    draws::uniform_real_distribution<double> u(0.0, 1.0);
    ts::UnitigGraph g;
    g.setK(31);
    const double theta = 50.0;
    for (int i = 0; i < 900; ++i) {
        const double gc = 0.36 + 0.28 * u(rng);   // 36 .. 64 % GC
        ts::Unitig n;
        n.seq = gcSeq(2000, gc, rng);
        const double f = biased ? std::exp(0.11 * (100.0 * gc - 50.0)) : 1.0;
        double copies = 1.0;
        if (u(rng) < 0.05) copies = 2.0;          // a minority of true repeats
        n.coverage = theta * f * copies * std::exp(noise(rng));
        g.nodes.push_back(std::move(n));
    }
    return g;
}

struct Fit {
    std::string repeatLine, fitLine;
    long long applied = -1, freed = -1, added = -1, rounds = -1, converged = -1, biased = -1;
    double gcBias = 0, spread = 0;
    std::map<int, double> curve;
};
double realField(const std::string& line, const std::string& key) {
    const std::string pat = " " + key + "=";
    const size_t p = line.find(pat);
    return p == std::string::npos ? -1.0 : std::atof(line.c_str() + p + pat.size());
}
Fit fit(const ts::UnitigGraph& g, const ts::SequenceStore& reads, const char* converge, const char* gcAware) {
    setFlag("TESSERACT_GC_FIT_CONVERGE", converge);
    setFlag("TESSERACT_GC_AWARE_REPEAT", gcAware);
    StderrCapture cap;
    cap.start();
    { ts::PairedResolver r(g, reads, 1, 2, 3.0, 0.10); }
    const std::string log = cap.stop();
    Fit f;
    const auto rl = lines(log, "[gc-repeat]");
    const auto fl = lines(log, "[gc-fit]");
    f.repeatLine = rl.size() == 1 ? rl[0] : "";
    f.fitLine = fl.size() == 1 ? fl[0] : "";
    f.applied = field(f.repeatLine, "applied");
    f.freed = field(f.repeatLine, "freed");
    f.added = field(f.repeatLine, "added");
    f.gcBias = realField(f.repeatLine, "gc_bias");
    f.spread = realField(f.repeatLine, "spread");
    f.rounds = field(f.fitLine, "rounds");
    f.converged = field(f.fitLine, "converged");
    f.biased = field(f.fitLine, "biased");
    const size_t c = f.repeatLine.find(" curve=");
    if (c != std::string::npos) {
        const char* p = f.repeatLine.c_str() + c + 7;
        while (*p) {
            const int bin = std::atoi(p);
            const char* colon = std::strchr(p, ':');
            if (!colon) break;
            f.curve[bin] = std::atof(colon + 1);
            const char* comma = std::strchr(colon, ',');
            if (!comma) break;
            p = comma + 1;
        }
    }
    return f;
}

void kernelChecks() {
    {   // a flat curve stays flat
        std::vector<double> lf(101, 0.4), mass(101, 50000.0);
        ts::detail::smoothGcCurve(lf, mass, 20000.0);
        bool same = true;
        for (double x : lf) same = same && std::fabs(x - 0.4) < 1e-12;
        expect(same, "smoothGcCurve: a flat curve is a fixed point");
    }
    {   // a one-bin spike is spread [1,2,1]/4 over equally trusted bins
        std::vector<double> lf(101, 0.0), mass(101, 50000.0);
        lf[50] = 1.0;
        ts::detail::smoothGcCurve(lf, mass, 20000.0);
        expect(std::fabs(lf[50] - 0.5) < 1e-12 && std::fabs(lf[49] - 0.25) < 1e-12 &&
               std::fabs(lf[51] - 0.25) < 1e-12 && std::fabs(lf[48]) < 1e-12,
               "smoothGcCurve: a spike is spread 1/4, 1/2, 1/4");
    }
    {   // a thin bin is pulled to its heavy neighbours, not the reverse
        std::vector<double> lf(101, 0.0), mass(101, 20000.0);
        lf[40] = 1.0;
        mass[40] = 1000.0;
        ts::detail::smoothGcCurve(lf, mass, 20000.0);
        expect(lf[40] < 0.06 && lf[39] < 0.02 && lf[41] < 0.02,
               "smoothGcCurve: a thin bin (5% of the trusted mass) keeps 1/21 of its own value");
    }
    {   // bins holding no window copy the nearest bin that holds one
        std::vector<double> lf(101, 9.0), mass(101, 0.0);
        for (int b = 40; b <= 60; ++b) { mass[b] = 30000.0; lf[b] = 0.1 * (b - 50); }
        ts::detail::smoothGcCurve(lf, mass, 20000.0);
        expect(std::fabs(lf[0] - lf[40]) < 1e-12 && std::fabs(lf[100] - lf[60]) < 1e-12 &&
               std::fabs(lf[50]) < 1e-12 && std::fabs(lf[45] + 0.5) < 1e-12,
               "smoothGcCurve: empty bins take the nearest estimate; a straight line inside is kept");
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    releaseDefaults();
    kernelChecks();

    const auto reads = store({{dna(100, 1), dna(100, 2)}}, "gcfit");

    {   // ---- biased library ----
        const ts::UnitigGraph g = graphOf(true, 7);
        const Fit off = fit(g, reads, nullptr, "1"), zero = fit(g, reads, "0", "1"), on = fit(g, reads, "1", "1");
        std::printf("biased   off: %s\nbiased   on : %s\n              %s\n", off.repeatLine.c_str(),
                    on.repeatLine.c_str(), on.fitLine.c_str());
        expect(!off.repeatLine.empty() && off.fitLine.empty(), "biased, flag unset: release [gc-repeat] line, no [gc-fit] line");
        expect(off.repeatLine == zero.repeatLine && zero.fitLine.empty(), "biased: flag =0 is the unset path");
        expect(off.applied == 1 && off.gcBias >= 1.8, "biased, release fit: applied, gc_bias over the bar");
        expect(on.converged == 1 && on.rounds > 8 && on.rounds < 200, "biased, R1: the fit converges inside the round cap");
        expect(on.biased == 1 && on.applied == 1 && on.gcBias >= 1.8, "biased, R1: gc_bias >= 1.8 -> thresholds applied");
        bool curveOk = !on.curve.empty();
        for (int b = 44; b <= 60; b += 2) {
            const double truth = std::exp(0.11 * (b - 50.0));
            const double got = on.curve.count(b) ? on.curve.at(b) : 0.0;
            if (!(got > 0.80 * truth && got < 1.25 * truth)) {
                curveOk = false;
                std::printf("    bin %d: fitted %.2f, truth %.2f\n", b, got, truth);
            }
        }
        expect(curveOk, "biased, R1: the fitted curve is within 25% of the true depth curve at 44..60% GC");
        expect(on.freed > 100, "biased, R1: GC-rich single-copy unitigs are freed from the flat repeat call");
        const Fit report = fit(g, reads, "1", nullptr);
        expect(report.applied == 0 && report.biased == 1 && report.gcBias == on.gcBias,
               "biased, R1, GC_AWARE_REPEAT off: same score reported, nothing applied");
    }
    {   // ---- unbiased library ----
        const ts::UnitigGraph g = graphOf(false, 11);
        const Fit off = fit(g, reads, nullptr, "1"), on = fit(g, reads, "1", "1");
        std::printf("unbiased off: %s\nunbiased on : %s\n              %s\n", off.repeatLine.c_str(),
                    on.repeatLine.c_str(), on.fitLine.c_str());
        expect(off.applied == 1 && off.spread >= 1.3 && off.gcBias < 1.8,
               "unbiased, release fit: the spread gate fires although gc_bias is under the bar (the defect)");
        expect(off.freed + off.added > 0, "unbiased, release fit: repeat calls are moved");
        expect(on.converged == 1, "unbiased, R1: the fit converges");
        expect(on.biased == 0 && on.applied == 0 && on.gcBias < 1.8, "unbiased, R1: not biased, thresholds not applied");
        expect(on.freed == 0 && on.added == 0, "unbiased, R1: no repeat call is moved");
        // The log carries the spread after every round.
        const size_t p = on.fitLine.find(" spread_by_round=1:");
        size_t entries = 0;
        if (p != std::string::npos)
            for (size_t i = p; i < on.fitLine.size(); ++i) entries += on.fitLine[i] == ':' ? 1 : 0;
        expect(p != std::string::npos && static_cast<long long>(entries) == on.rounds,
               "R1: [gc-fit] logs the spread of every round");
        expect(on.fitLine.find("gc_bias=") == std::string::npos && on.repeatLine.find(" gc_bias=") != std::string::npos,
               "R1: only the [gc-repeat] line carries gc_bias= (the runner reads the first one)");
    }
    setFlag("TESSERACT_GC_FIT_CONVERGE", nullptr);
    setFlag("TESSERACT_GC_AWARE_REPEAT", nullptr);
    return finish("test_v18_gc_fit_converge (R1)");
}
