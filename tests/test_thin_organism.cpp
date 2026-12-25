// thin_organism.h: when the thin DNA of a second organism leaves contigs.fasta, and what must never leave it.
#include "thin_organism.h"

#include <cstdio>
#include <deque>
#include <random>

using namespace ts::thinorganism;

static int checks = 0, failed = 0;
static void check(bool ok, const char* what) { ++checks; if (!ok) { ++failed; std::printf("  FAIL %s\n", what); } }

struct Sample {
    std::mt19937 g{11};
    std::deque<std::string> text;
    std::vector<Record> records;
    std::vector<Piece> pieces;
    const std::string* dna(size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[g() % 4]; text.push_back(s); return &text.back(); }
    // one record on one unitig of its own
    size_t add(size_t n, double depth, bool loose = true, bool named = false, bool walk = true) {
        Piece p; p.seq = dna(n); p.depth = depth; p.looseEnd = loose;
        Record r; r.seq = p.seq; r.depth = depth; r.named = named;
        if (walk) r.walk = {static_cast<uint32_t>(pieces.size())};
        if (!loose) p.next = {static_cast<uint32_t>(pieces.size())};
        pieces.push_back(p); records.push_back(r);
        return records.size() - 1;
    }
    void link(size_t a, size_t b) { pieces[a].next.push_back(static_cast<uint32_t>(b)); pieces[b].next.push_back(static_cast<uint32_t>(a)); }
    void genome() { for (int i = 0; i < 20; ++i) add(100000, 55 + i % 7); }
    void foreign(int n, double depth = 6) { for (int i = 0; i < n; ++i) add(1000 + g() % 500, depth + (i % 5) * 0.3); }
    size_t moved(const Result& r) const { size_t n = 0; for (const char c : r.move) n += c != 0; return n; }
};

int main() {
    { Sample s; s.genome(); const Result r = judge(s.records, s.pieces); check(!r.certain && !s.moved(r), "a clean genome"); }
    { Sample s; s.genome(); s.foreign(400); const Result r = judge(s.records, s.pieces);
      check(r.certain && s.moved(r) == 400 && r.parts == 400, "a second organism at a tenth of the depth moves, all of it");
      bool main = false; for (int i = 0; i < 20; ++i) main = main || r.move[i];
      check(!main, "the genome stays"); }
    { Sample s; s.genome(); for (int i = 0; i < 90; ++i) s.add(1100, 6); const Result r = judge(s.records, s.pieces);
      check(!r.certain && !s.moved(r), "a thin plasmid of 99 kb in ninety pieces is no proof of a second organism"); }
    { Sample s; s.genome(); for (int i = 0; i < 5; ++i) s.add(60000, 6); const Result r = judge(s.records, s.pieces);
      check(!r.certain && !s.moved(r), "300 kb in five parts may be plasmids"); }
    { Sample s; s.genome(); for (int i = 0; i < 150; ++i) s.add(600, 6); const Result r = judge(s.records, s.pieces);
      check(!r.certain && !s.moved(r), "many scraps, but little of it: everything stays"); }
    { Sample s; s.genome(); s.foreign(400); const size_t a = s.add(40000, 0.3 * 58), b = s.add(5000, 8, false), c = s.add(30000, 7, true, true);
      const Result r = judge(s.records, s.pieces);
      check(r.certain && s.moved(r) == 400, "beside a second organism only its own pieces move");
      check(!r.move[a], "a plasmid at 0.3 of the depth stays");
      check(!r.move[b] && !r.foreign[b], "a closed circle stays, however thin");
      check(!r.move[c] && !r.foreign[c], "a record called plasmid stays"); }
    { Sample s; s.genome(); s.foreign(400); const size_t a = s.add(3000, 7); s.link(a, 3); const Result r = judge(s.records, s.pieces);
      check(r.certain && !r.move[a], "a thin stretch that hangs on the genome stays"); }
    { Sample s; s.genome(); s.foreign(400); const size_t a = s.add(1500, 7, true, false, false), b = s.add(1500, 7, true, false, false);
      s.pieces[b].depth = 60; const Result r = judge(s.records, s.pieces);
      check(r.move[a] == 1, "a record without a walk goes with the part that holds its words");
      check(!r.move[b], "but not when they stand in the genome"); }
    { Sample s; s.genome(); s.foreign(400); const size_t a = s.add(1500, 7, true, false, false); s.pieces[a].gone = true;
      const Result r = judge(s.records, s.pieces); check(!r.move[a], "a record nobody can place stays"); }
    { Sample s; for (int i = 0; i < 20; ++i) s.add(100000, 55); for (int i = 0; i < 3000; ++i) s.add(1500, 6);
      const Result r = judge(s.records, s.pieces); check(!r.certain && !s.moved(r), "the thin organism is the larger half: nothing moves"); }
    { Sample s; s.genome(); s.foreign(400, 0.5 * 58); const Result r = judge(s.records, s.pieces);
      check(!r.certain && !s.moved(r), "two organisms at similar depth: not for this rule"); }
    { Sample s; s.genome(); s.add(8000, 5800); s.foreign(400); const Result r = judge(s.records, s.pieces);
      check(r.certain && s.moved(r) == 400 && r.mainDepth < 70, "a plasmid at 100 times the depth does not shift the main depth"); }
    { const Result r = judge({}, {}); check(!r.certain && r.move.empty(), "nothing at all"); }
    std::printf("test_thin_organism: %d/%d checks failed\n", failed, checks);
    return failed ? 1 : 0;
}
