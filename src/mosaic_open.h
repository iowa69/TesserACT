// The repair of mosaic.h on the records of the finished assembly: everything from which contigs.fasta, scaffolds.* and the tables are written.
//
// - A contig is opened between two letters. Its scaffold ends there too: the two sides stand in different places of the genome, so what
//   the scaffold said about their order was said about a text that does not exist. No letter is lost, but for two kinds that stand right
//   at the new end: an unknown one (no contig ends with N), and those of a join that no read shows there. The letters of a join were known
//   by the molecules that lie over it, from one contig into the other. When the two part, each of these molecules is laid on one of them,
//   and what is left of the join at the other has neither a read nor a segment of the graph to stand on.
// - A part is linear, whatever the contig was called, and carries no plasmid group: the pairs that tied the contig to others may have been
//   those of the other part. The class of the molecule stays: it rests on the depth, which both parts have.
// - Where a contig gets the letters of its own molecules, and as far as a molecule reaches from there and from an opened place, every base
//   is judged once more (base_certainty.h): the molecules that did not fit there now do.
// - The rows of the edit table follow their letters. New ones: "MO open:..." at the last letter of the left and the first of the right part,
//   "MO rewrite:..." over the stretch whose letters changed. "MO open:...:left_out=N": so many letters beside this end belong to neither part.
#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "mosaic.h"
#include "one_place.h"

namespace ts {
namespace mosaic {

struct Opened {
    int mode = 0;                        // 0: the step is off
    std::string idle;                    // why nothing was asked
    size_t contigs = 0;                  // before
    size_t opened = 0, rewritten = 0, letters = 0, left = 0;     // places; `letters` that changed; places too near an end to be opened
    size_t scaffolds = 0;                // that had to be parted
    size_t circles = 0;                  // that are no circle any more
    size_t judged = 0, masked = 0;       // bases that got a new judgement, of these N
    int reach = 0;                       // length of a molecule, as the pairs show it; 0: not asked
    size_t leftOut = 0;                  // letters beside the opened places that belong to neither part: unknown ones, and of joins those that no read shows
    double seconds = 0;
    bool wrote() const { return opened + rewritten > 0; }
};

// Asks about the contigs as they would be written now, and in modes 1 and 3 writes the answer into the records. Nothing shorter than
// `least` is made. `before`: what the joining steps wrote; its rows of the edit table follow. When something goes wrong the records stay
// as they were. held: what another step has proven, by the number of the contig.
Opened open(oneplace::Records& r, oneplace::Applied& before, const std::vector<certainty::Library>& libraries, int threads, int mode, size_t least, const std::vector<Held>& held = {});

// The writing alone. cuts: piece of the records and the first letter of the right part, and how many letters before it and from there on belong
// to neither part; letters: piece, place in it, the new letter.
struct Opening { size_t piece, at, before = 0, behind = 0; };
struct Change { size_t piece, at; char letter; };
// Of this contig only the letters [first, second) stay, every such part as a contig of its own; without a part the contig goes. Not together with a cut.
struct Kept { size_t piece = 0; std::vector<std::pair<size_t, size_t>> parts; };
struct Parted { std::vector<std::vector<oneplace::Applied::Moved>> moved; size_t scaffolds = 0, circles = 0; };      // moved: by old piece
Parted part(std::vector<Opening> cuts, const std::vector<Change>& letters, oneplace::Records& r, const std::vector<Kept>& kept = {});

// The question to joins that a later step has written: which stand no farther than a molecule is long from a place where the joined contigs
// show two texts? The contigs were asked before and opened where they showed any, so what is seen now is seen because of the join.
struct Spot { size_t piece, at, length, join; };
struct Refused { std::vector<std::pair<size_t, Place>> joins; std::string idle; };       // by `join`, each with the best place against it
Refused twoTexts(const std::vector<Spot>& joins, const oneplace::Records& r, const std::vector<certainty::Library>& libraries, int threads);
// The same to links: N between two contigs of a scaffold. `piece` is the scaffold here. Only places with one side before and one behind the N count.
Refused twoTextsInScaffolds(const std::vector<Spot>& links, const oneplace::Records& r, const std::vector<certainty::Library>& libraries, int threads);

std::string json(const Opened& o);       // for report.json, and one sentence for report.html; empty unless the step acts
std::string html(const Opened& o);

}  // namespace mosaic
}  // namespace ts
