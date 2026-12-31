// Is a loose piece of the graph a read error, or sequence of the sample?
//
// Two or three reads with the same wrong letter are enough for a piece of their own: the letter with its arms on both sides. Where the record that
// it was misread from is deep, such pieces come in dozens, and they look like sequence that no contig shows. Their depth alone does not tell them:
// a rare plasmid, a thin place and a genome at a fiftieth of a mixture are as thin. What tells them is that they are near copies.
//
//   twins()   A piece is asked about only when it lies in its whole length on a record, letter for letter, and differs in single letters: both arms
//             are those of the record. A piece that resembles nothing else, or that hangs over the end of a record, is never asked about, and
//             never lost; one with a letter more or less differs everywhere behind it, and is never called misread.
//   judge()   The reads of the library, as sequenced and with their qualities, are laid on the records again. Every molecule that covers a differing
//             letter votes once, mates and copies of one molecule together, and three explanations are weighed:
//               the record's   all molecules are of the record; those that show the piece's letter were misread there, each on its own, or in the
//                              copying (both mates), or because one strand is hard to read at this place (share unknown);
//               the piece's    the same the other way round: the record holds the misread letter. Before the reads are heard this is as likely;
//                              with one molecule on either side, as in every thin place, it stays so, and four such pieces in ten are right;
//               two versions   the piece is in the sample too, at a share that is not known beforehand (every share alike): then every molecule is
//                              of one of the two, and shows all of its letters.
//             Only a piece that is certain to be the misread one goes: 1 in kWrongCost at most that it is not, as for every letter of a contig.
//             How often a letter of quality q is wrong, both mates are, a strand is hard to read, and a place holds two versions is learned from
//             this library (base_certainty.h). No depth and no count is fixed here. Two molecules of Q37 beside four hundred are errors, beside
//             three they are a second version.
#pragma once

#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "base_certainty.h"

namespace ts {
class UnitigGraph;
namespace errorpieces {

struct Stand {
    size_t record = 0;
    bool turned = false;          // the other strand of the piece lies there
    size_t at = 0;                // where its first letter stands on the record
};
struct Twin {
    std::vector<Stand> stands;    // where the piece lies with the fewest other letters, every copy of that stretch; empty: it is like nothing else
    std::vector<size_t> sites;    // the letters of the piece that differ there
    bool open = false;            // a record has an N there: it makes no claim, and the piece is not judged
    bool ask() const { return !stands.empty() && !sites.empty() && !open; }
};
std::vector<Twin> twins(const std::vector<std::string>& hosts, const std::vector<std::string>& pieces, int threads = 1);

struct Verdict {
    bool asked = false;           // it has a twin, and the molecules that show its letters were found
    size_t with = 0, against = 0; // molecules that show the piece's letters, and those that show the record's
    size_t strands[2] = {0, 0};   // the first ones by strand of the record
    double real = 0;              // log10 of the odds that a letter of the piece is right, against the record's alone
    bool error() const { return asked && !certainty::contested(std::pow(10.0, real)); }
};
// `libraries`: the read files; `c`: what certainty::run() learned from them on these records; `readLength`: of the longest read.
std::vector<Verdict> judge(const std::vector<std::string>& hosts, const std::vector<std::string>& pieces, const std::vector<Twin>& twins,
                           const std::vector<certainty::Library>& libraries, const certainty::Calibration& c, size_t readLength, int threads);

// The pure part: the calls at the differing letters, `site` counting along Twin::sites.
struct Call { size_t molecule = 0; int site = 0; bool piece = false, host = false; int quality = 0, strand = 0; };
Verdict weigh(std::vector<Call> calls, size_t sites, size_t length, const certainty::Calibration& c);

// ---- the two places that ask ----
struct Asked {
    size_t pieces = 0, like = 0, asked = 0, errors = 0, letters = 0;   // like: near copies of a record; letters: of the errors
    double seconds = 0;
    std::string idle;                                                  // why nothing was judged
    std::map<std::string, bool> known;                                 // every answer so far, so that the library is read once for a piece
};
// Which of `pieces` are read errors; `skip` (may be empty) marks some that are not asked about. A record is asked about nothing shorter than two
// reads: the reads that hold one misread letter span less, so no such piece is taken for a record. `ring` (may be empty): the record closes on
// itself, and a piece may lie over its ends. Without a learned calibration (c.usable) nothing is judged, and `st` says so.
std::vector<char> misread(const std::vector<std::string>& records, const std::vector<char>& ring, const std::vector<std::string>& pieces, const std::vector<char>& skip,
                          const std::vector<certainty::Library>& libraries, const certainty::Calibration& c, size_t readLength, int threads, Asked& st);
// TESSERACT_ERROR_ISLANDS: takes such pieces out of the graph when nothing is linked to them and they are shorter than two reads. `keep` (may be
// empty): called before the library is read, to hold what there is room for.
Asked clearIslands(UnitigGraph& graph, std::vector<certainty::Library> libraries, size_t readLength, int threads,
                   const std::function<void(std::vector<certainty::Library>&)>& keep = nullptr);
void log(const char* where, const Asked& st);

}  // namespace errorpieces
}  // namespace ts
