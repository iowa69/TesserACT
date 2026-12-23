// Stub-tolerant overlap gap closing (TESSERACT_GAPCLOSE_STUB).
//
// On thin libraries the two dead ends a coverage dropout leaves behind usually overlap by
// 60-97 bases, but one of them ends in a 1-2 base stub of wrong sequence, so the exact
// overlap test never fires: on an Acinetobacter library (17x) the closer tested 135 pair-nominated
// overlaps at k=77 and bridged 3. The stub pass lets each nominated dead end shed up to
// maxStub terminal bases and then asks for an exact overlap of at least stubMinOverlap.
#define main originalGapEvidenceTests
#include "test_gap_evidence.cpp"
#undef main
#include <algorithm>
#include <set>

#include "ledger.h"

namespace {
std::vector<std::string> canonicalSequences(ts::UnitigGraph g) {
    g.compact();
    std::vector<std::string> seqs;
    for (const auto& node : g.nodes)
        if (!node.deleted) seqs.push_back(std::min(node.seq, rc(node.seq)));
    std::sort(seqs.begin(), seqs.end());
    return seqs;
}
char wrongBase(char c) { return c == 'A' ? 'C' : 'A'; }
ts::UnitigGraph k31(const std::vector<std::string>& seqs) {
    auto g = graph(seqs);
    g.setK(31);
    return g;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    if (originalGapEvidenceTests()) return 1;

    // a and b overlap by 28 bases: below k-1 = 30, so the graph never joined them.
    const std::string a = sequence(200);
    const std::string b = a.substr(200 - 28) + sequence(160);
    const std::string joined = a + b.substr(28);
    const std::set<std::pair<uint64_t, uint64_t>> nomAB{{1, 2}};     // a's 3' end, b's 5' end
    const auto expected = canonicalSequences(k31({joined}));

    {   // control: a clean overlap closes with the existing exact test, stub pass or not
        auto g = k31({a, b});
        check(g.closeGapsByOverlap(10, &nomAB) == 1 && g.validate().empty(), "clean overlap closes exactly");
        check(canonicalSequences(g) == expected, "clean overlap spells a+b");
        auto h = k31({a, b});
        check(h.closeGapsByOverlap(10, &nomAB, nullptr, false, 3, 25) == 1 && canonicalSequences(h) == expected,
              "stub pass leaves an exact closure unchanged");
    }

    {   // resolver-11: a gap closer join is a ledger join row (kind gapclose), written only with the ledger on
        auto g = k31({a, b});
        check(g.closeGapsByOverlap(10, &nomAB) == 1 && ts::ledger::joinRecords().empty(), "ledger off: no join row");
        setenv("TESSERACT_LEDGER", "1", 1);
        const std::string dir = std::string(getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp") + "/gapclose_ledger_test";
        if (std::system(("mkdir -p '" + dir + "'").c_str()) != 0) return 1;
        check(ts::ledger::open(dir), "ledger opens");
        auto h = k31({a, b});
        check(h.closeGapsByOverlap(10, &nomAB) == 1, "closes with the ledger on");
        const auto rec = ts::ledger::joinRecords();
        check(rec.size() == 1 && rec[0].kind == "gapclose" && rec[0].decision == "accept" && rec[0].reason == "overlap_28",
              "the closure is one gapclose join row");
        ts::ledger::close();
        if (std::system(("rm -rf '" + dir + "'").c_str()) != 0) return 1;
        unsetenv("TESSERACT_LEDGER");
    }

    const std::string aStub = a + wrongBase(b[28]);                  // 1-base error stub on a
    {
        auto g = k31({aStub, b});
        check(g.closeGapsByOverlap(10, &nomAB) == 0, "default: a 1-base stub blocks the exact overlap");
        auto h = k31({aStub, b});
        size_t stubJoins = 0;
        check(h.closeGapsByOverlap(10, &nomAB, nullptr, false, 3, 25, &stubJoins) == 1 && stubJoins == 1,
              "stub pass closes a nominated overlap behind a 1-base stub");
        check(h.validate().empty(), "stub closure preserves the bidirected invariant");
        check(canonicalSequences(h) == expected, "stub closure drops the stub and spells a+b");
    }
    {   // two stub bases, and a cap that is too small for them
        const std::string a2 = a + wrongBase(b[28]) + 'G';
        auto h = k31({a2, b});
        check(h.closeGapsByOverlap(10, &nomAB, nullptr, false, 3, 25) == 1 && canonicalSequences(h) == expected,
              "2-base stub closes with maxStub 3");
        auto tight = k31({a2, b});
        check(tight.closeGapsByOverlap(10, &nomAB, nullptr, false, 1, 25) == 0, "2-base stub stays open with maxStub 1");
    }
    {   // stubs on both dead ends
        const std::string bStub = std::string(1, wrongBase(a[200 - 29])) + b;
        auto h = k31({aStub, bStub});
        check(h.closeGapsByOverlap(10, &nomAB, nullptr, false, 3, 25) == 1 && h.validate().empty() &&
              canonicalSequences(h) == expected, "stubs on both ends are both shed");
    }
    {   // reverse-complement representation of the stubbed unitig: its dead end is now its 5' end
        auto h = k31({rc(aStub), b});
        const std::set<std::pair<uint64_t, uint64_t>> nom{{0, 2}};
        check(h.closeGapsByOverlap(10, &nom, nullptr, false, 3, 25) == 1 && h.validate().empty() &&
              canonicalSequences(h) == expected, "orientation of the stubbed unitig does not matter");
    }
    {   // evidence requirements
        auto noNom = k31({aStub, b});
        check(noNom.closeGapsByOverlap(10, nullptr, nullptr, false, 3, 25) == 0,
              "stub pass never joins without pair nomination");
        const std::set<std::pair<uint64_t, uint64_t>> none;
        auto empty = k31({aStub, b});
        check(empty.closeGapsByOverlap(10, &none, nullptr, false, 3, 25) == 0, "un-nominated ends stay open");
        const std::string b20 = a.substr(200 - 20) + sequence(160);   // only 20 bases of overlap
        // the stub must be wrong for THIS partner, or the exact pass sees a 21-base overlap
        const std::string aStub20 = a + wrongBase(b20[20]);
        auto exactOnly = k31({aStub20, b20});
        check(exactOnly.closeGapsByOverlap(10, &nomAB) == 0, "20-base overlap behind a stub: exact pass refuses");
        auto shortOv = k31({aStub20, b20});
        check(shortOv.closeGapsByOverlap(10, &nomAB, nullptr, false, 3, 25) == 0,
              "a stub closure needs at least stubMinOverlap bases");
    }
    {   // two nominated partners that both fit: refuse rather than guess
        const std::string b2 = a.substr(200 - 28) + sequence(160);
        auto h = k31({aStub, b, b2});
        const std::set<std::pair<uint64_t, uint64_t>> nom{{1, 2}, {1, 4}};
        const auto before = canonicalSequences(h);
        check(h.closeGapsByOverlap(10, &nom, nullptr, false, 3, 25) == 0 && canonicalSequences(h) == before,
              "an end with two compatible partners is left alone");
    }
    std::printf("gapclose stub: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
