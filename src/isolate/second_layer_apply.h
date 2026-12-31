// The second layer's books: what the vote (second_layer.h) decided goes into the records from which every output file is written.
//
// WHERE. The assembler calls it behind its last joining step (end_stage.h, one_place.h). Before that step the contigs are not final: the
// circles are not proven, the ends not trimmed, and the solvers would ask about places that 1.9.1 closes itself. After it come the names,
// the scaffolds, the tables, the graph paths and the reports; all of them are made from the records left here, so none needs a repair.
//
// WHAT. - A join becomes letters of one contig. A letter that is not proven is N in contigs.fasta and scaffolds.fasta; the records hold a
//         placeholder there, as with every base that base_certainty masks, because an N in a record would be a gap.
//       - A link becomes N between two contigs of one scaffold, and nothing else. It goes before the scaffold gaps of the steps before:
//         one between the same two ends gets its length, one at a taken end is given up. All other gaps stay.
//       - The letters of the contigs stay what they were. Only the letters a join gives up (trims) are replaced by its text.
//       - The new letters are read against the library once more (base_certainty.h). One that the reads contradict or leave in doubt
//         becomes N; one that no read of that look covers stays, and base_certainty.tsv lists it as unseen, as everywhere in the contigs:
//         the vote asked for molecules of its own. The join itself is not judged again: that was the vote.
// SHORT PIECES. The solvers also see the pieces of the graph that will stand behind the contigs (short_pieces.h): in a thin genome half of all
// proven ways lead through one. They are no records that could be joined. A way from contig to contig through them is one join, with their
// letters in its text; a way that stops in one is not written, and the piece stays behind the contigs.
// Nothing decided is trusted blindly: a record that does not fit the contigs is left out with a reason, never written in part.
// TWO TEXTS. With TESSERACT_MOSAIC=1 the contigs come here from the repair (mosaic_open.h): none of them runs from one place of the genome into
// another as far as the molecules can tell. The joined contigs have to stand up to the same question, and so has a link, in its scaffold.
// What does not is left out altogether, for the question speaks against the neighbour and not against the letters or the distance. So a
// place that the repair opened stays open: the text would be the one that was asked before, and the molecules are the same.
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "one_place.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {

// One decided record as it came out, for the tables that need the final names.
struct Entry {
    Join join;
    std::string open;                    // why it was not written; empty = written
    size_t piece = 0, at = 0, length = 0;    // a written join: its letters in the records, turned as the contig is. A written link: the contig before its N
};

struct Letter { size_t piece, at; bool count = false; };   // of a piece of the records; count: it is sure, but not how many of its kind stand in a row

struct Books {
    int mode = 0;                        // 0: the layer is off
    std::string idle;                    // why nothing was asked
    std::string quiet;                   // asked, and nothing written: why
    std::vector<Entry> entries;          // joins, then links, by their ends
    size_t contigs = 0;                  // before
    size_t pieces = 0;                   // short pieces of the graph that the solvers saw beside them
    size_t through = 0, stopped = 0;     // records that lead from contig to contig through some; contig ends whose way stops in one
    size_t joins = 0, links = 0, leftOut = 0;
    size_t records = 0;                  // contigs that hold the joins
    size_t letters = 0, open = 0;        // that the joins brought; of these N
    size_t agreed = 0;                   // that the solvers left open and the reads on the joined text show (TESSERACT_LAYER_AGREED)
    size_t lone = 0;                     // that a single molecule bears out: listed in base_certainty.tsv
    size_t doubted = 0;                  // N because the reads contradict the letter the vote gave, or leave it in doubt
    size_t unseen = 0;                   // letters that stay and that base_certainty laid no read on
    size_t gapsClosed = 0, gapsRenewed = 0, gapsGivenUp = 0;     // of the scaffolds before
    size_t twoTexts = 0;                 // decided records that are left out because molecules show two texts there (TESSERACT_MOSAIC)
    std::vector<Letter> blanks;          // the N of the joins: placeholders in the records
    std::vector<oneplace::Applied::Moved> moved;     // where every piece from before stands now; empty: nothing was written
    double seconds = 0;
    size_t grown = 0, grownLetters = 0;  // open ends that grew (TESSERACT_LAYER_GROW), and by how many letters
    bool wrote() const { return joins + links + grown > 0; }
    size_t lessSure() const {            // written joins that a price of a hundred would have left open
        size_t n = 0;
        for (const Entry& e : entries) n += e.open.empty() && e.join.exact && !e.join.grows && price(e.join) < 100;
        return n;
    }
};

// Why the record cannot be written; empty = it can. `lengths`, `closed`: of the contigs.
std::string misfit(const Join& j, const std::vector<size_t>& lengths, const std::vector<char>& closed);

// Writes `d` into the records. `now`: the contigs as the solvers saw them. `before`: what the steps before wrote; its rows of the edit table
// follow their letters, and the counts and rows of the new joins are added. Reads the library only to judge new letters.
Books apply(const Decided& d, const oneplace::Written& now, oneplace::Records& r, oneplace::Applied& before,
            const std::vector<certainty::Library>& libraries, int threads);

// The records between contigs, when `d` speaks of the first `contigs` of `texts` and of short pieces behind them.
Decided throughPieces(const Decided& d, const std::vector<std::string>& texts, size_t contigs, Books& b);

// Who is asked, about the contigs and the short pieces behind them: secondlayer::solve. The tests put their own in its place; nothing else does.
using Voter = std::function<Decided(const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int)>;
Voter& voter();

// A step that decides about ends and leaves the writing to this one: its name in the log, and who is asked (none: voter()).
struct Step { const char* name = "second-layer"; Voter voter; };

// The whole stage: asks, writes, logs. mode 2: does the same on a copy, which is thrown away; the log tells what 1 would do.
// `pieces`: the short pieces that would stand behind the contigs now.
Books run(oneplace::Records& r, const std::vector<std::string>& pieces, const std::vector<certainty::Library>& libraries, int threads, int mode, oneplace::Applied& before, const Step& step = Step());

// What step `later` wrote behind the step of `b`: the places in `b` as they are now. A join or a grown end none of whose letters are left is not counted any more.
void follow(Books& b, const Books& later);

// For report.json, and one sentence for report.html; empty unless the layer acts.
std::string json(const Books& b);
std::string html(const Books& b);
// The rows of the ledger, once the pieces have the names of contigs.fasta.
void toLedger(const Books& b, const std::vector<EmitPiece>& pieces, int k, const std::function<std::string(const std::string&, size_t, size_t)>& place, const char* kind = "second_layer");

}  // namespace secondlayer
}  // namespace ts
