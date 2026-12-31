// TESSERACT_OWN_LOOP (src/resolve.cpp, src/read_thread_evidence.cpp): a unitig that is followed by its own next copy.
//
// The genome is A R (B R)^n E. What leads from one copy of B to the next lies on ONE unitig, so the pair table, the read threads and the joint
// solver left it out, and the way out of the array had no rival:
//   1. R long enough for an anchor and read at 1.5 copies: A R E was written, and a period lost, although B has no neighbour but R;
//   2. B an anchor that stands twice and is read at 1.45 copies: A R B R E was written with B once;
//   3. control: B stands once and is joined with and without the switch.
//   4. B stands once, and stray reads seem to lead from it to its own next copy: they are weighed (rival_cert.h, decideOwnCopy), and it is joined.
//      A true second copy is heard, however thin the place.
#include "rule_count.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

struct Seen { bool joined = false, right = true, pieces = true; std::string log; };   // A and E in one contig; that contig is the genome; every contig is a piece of it

// `thin`: the share of the molecules over B that are there; strays: molecules of a second copy that the genome does not have.
Seen run(size_t lenR, size_t lenB, int copies, double depthR, double depthB, size_t fmin, size_t fmax, bool on, double thin = 1, int strays = 0, size_t read = 100) {
    const size_t ov = 30;
    const std::string A = dna(6000, 31), R = dna(lenR, 32), E = dna(6000, 34);
    std::string B = dna(lenB, 33);
    B.front() = E.front() == 'A' ? 'C' : 'A';                        // R branches right at its ends
    B.back() = A.back() == 'G' ? 'T' : 'G';
    std::string genome = A + R;
    for (int i = 0; i < copies; ++i) genome += B + R;
    genome += E;
    ts::UnitigGraph g;
    g.setK(31);
    g.nodes.resize(4);
    g.nodes[0].seq = A + R.substr(0, ov);
    g.nodes[1].seq = R;
    g.nodes[2].seq = R.substr(R.size() - ov) + B + R.substr(0, ov);
    g.nodes[3].seq = R.substr(R.size() - ov) + E;
    g.nodes[0].coverage = g.nodes[3].coverage = 40;
    g.nodes[1].coverage = 40 * depthR;
    g.nodes[2].coverage = 40 * depthB;
    wpr::edge(g, 0, 1); wpr::edge(g, 1, 3); wpr::edge(g, 1, 2); wpr::edge(g, 2, 1);
    std::vector<Pair> pairs;
    std::mt19937 rng(5);
    double kept = 0;
    for (size_t p = 0; p + fmax <= genome.size(); p += 5) {
        const size_t len = fmin + rng() % (fmax - fmin + 1);
        const bool over = p < A.size() + lenR + lenB && p + len > A.size() + lenR;
        if (over && thin < 1) { kept += thin; if (kept < 1) continue; kept -= 1; }
        wpr::fragment(pairs, genome, p, len, read);
    }
    const std::string twice = B + R + B;
    for (int i = 0; i < strays; ++i)                                  // a pair around R, or with long reads a read through it
        wpr::fragment(pairs, twice, lenB - (read > 100 ? 45 + static_cast<size_t>(i) * 3 : 120 + static_cast<size_t>(i) * 7), read > 100 ? fmin : fmin + 40, read);
    setFlag("TESSERACT_OWN_LOOP", on ? "1" : "0");
    const wpr::Run r = wpr::resolve(g, store(pairs, "own-loop"), 3.0, true);
    Seen s;
    s.log = r.log;
    for (const auto& c : r.contigs) {
        s.pieces = s.pieces && (genome.find(c) != std::string::npos || genome.find(rc(c)) != std::string::npos);
        for (const std::string& x : {c, rc(c)}) {
            if (x.find(A.substr(5000, 100)) == std::string::npos || x.find(E.substr(900, 100)) == std::string::npos) continue;
            s.joined = true;
            s.right = genome.find(x) != std::string::npos;
        }
    }
    return s;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_CHAIN_RIVAL", "1", 1);                         // as src/isolate/isolate_rules.cpp sets them
    setenv("TESSERACT_LOOP_RIVAL", "0", 1);
    for (const bool on : {false, true}) {
        const Seen anchor = run(185, 15, 1, 1.5, 1.0, 400, 600, on), body = run(60, 540, 2, 2.4, 1.45, 300, 400, on), once = run(60, 540, 1, 2.0, 1.0, 300, 400, on);
        expect((ts::fired::count(ts::fired::OwnLoop) > 0) == on, "the log counts what the switch did");
        if (!on) expect(anchor.joined && !anchor.right && body.joined && !body.right, "without the switch a period is lost in both arrays");
        else {
            expect(!anchor.joined && anchor.pieces, "a repeat with a loop of its own is not joined as if it stood once");
            expect(!body.joined && body.pieces, "nor is a unitig that pairs and reads lead from to its own next copy");
        }
        expect(once.joined && once.right && once.pieces, "a unitig that stands once is joined, copy number and all");
        setenv("TESSERACT_EXACT_READ_THREADS", "1", 1);              // reads of 150 letters run through R, and few pairs reach around it
        const auto reads = [&](int n, double depthR, double depthB, double thin, int strays) { return run(60, 540, n, depthR, depthB, 155, 190, on, thin, strays, 150); };
        const auto fine = [](const Seen& x) { return x.joined && x.right && x.pieces; };
        expect(fine(reads(1, 2.0, 1.0, 1.0, 2)) && fine(reads(1, 2.0, 0.5, 0.5, 1)), "stray reads from a unitig to its own next copy, two where it is deep and one where it is thin: joined");
        bool found = true, lost = true;
        for (const double thin : {1.0, 0.5, 0.3}) {
            const Seen two = reads(2, 2.4, 1.45 * thin, thin, 0);
            found = found && !two.joined && two.pieces;
            lost = lost && two.joined && !two.right;
        }
        expect(on ? found : lost, on ? "a true second copy is heard at every depth, thin places too" : "without the switch the second copy is lost at every depth");
        setenv("TESSERACT_EXACT_READ_THREADS", "0", 1);
    }
    setFlag("TESSERACT_OWN_LOOP", nullptr);
    return finish("test_own_loop");
}
