// The late steps: what is asked of the finished assembly before its files are written, in this order.
//
//   1. TESSERACT_MOSAIC        mosaic_open.h          a contig that runs from one place of the genome into another is opened there, or gets the
//                                                     letters of its own molecules
//   2. TESSERACT_SECOND_LAYER  second_layer_apply.h   contig ends that are still open are joined where independent solvers agree
//   3. TESSERACT_LAST_LINKS    last_links.h           two contigs that a gap of a scaffold ties are asked once more
//   4. TESSERACT_RING_PROOF    p2_emit.h              a circle whose length is not proven loses the word
//   5. TESSERACT_SECOND_COPY   second_copy.h          a thin contig that repeats the text of deeper ones leaves the assembly, all but what only it has
//
// WHY IN THIS ORDER. The layer must see the opened contigs: a contig that runs into a strange place shows the layer a strange end. What the
// layer joins has to stand up to the question of step 1, so nothing that was opened is closed again by the same molecules. The known neighbours are
// asked again behind the layer, whose ends have grown by then, and before the letters of the finished text are judged for the last time
// (certainty::lookAgain and the gene witness stand behind the late steps): so the letters of these joins go through the same judges as all others. The circles come
// last: the pairs have shown that the end of such a contig is followed by its start, only the length between is open. So its ends are no open
// ends, and the layer must not be offered them. A second copy is looked for when every contig has its last text.
//
// WHY HERE, behind every other step: then they need nothing but the finished files and the reads, and a program can do them on a run of long ago
// (tools/late_steps_main.cpp) with the result that the whole assembly would have had. For that the records are taken as the files show them:
// depths with four decimals and as printed, no notes that the files do not hold.
//
// Everything is done on a copy. When no step writes anything, the records, and so every file, are what they were.
#pragma once

#include <string>
#include <vector>

#include "floor_stage.h"
#include "mosaic_open.h"
#include "one_place.h"
#include "second_copy.h"
#include "second_layer_apply.h"

namespace ts {
namespace late {

struct Modes {
    int mosaic = 0, layer = 0, ring = 0, links = 0, copy = 0;
    int floor = 0;                       // --meta alone: the caller takes it back elsewhere
    bool any() const { return mosaic || layer || ring || links || copy || floor; }
};
Modes modes();                           // by the switches

// A depth as a file shows it.
double shown(double depth);
// The graph as assembly_graph.gfa shows it. `label` (may be null): what is printed beside a sequence of that depth.
UnitigGraph shown(const UnitigGraph& g, const LabelDepth* label);

struct Piece { std::string text; double depth = 0; };      // a short piece of the graph that stands behind the contigs (short_pieces.h)

struct Done {
    depthfloor::Floored floor;
    mosaic::Opened opened;
    secondlayer::Books layer, links;
    size_t circles = 0;                  // that lost the word in step 4
    secondcopy::Result copy;
    // The open letters of the joins of both, by the records as they are at the end.
    std::vector<secondlayer::Letter> blanks() const { auto v = layer.blanks; v.insert(v.end(), links.blanks.begin(), links.blanks.end()); return v; }
    bool wrote() const { return floor.wrote() || opened.wrote() || layer.wrote() || links.wrote() || circles > 0 || copy.wrote(); }
};

struct Task {
    oneplace::Records* records = nullptr;
    oneplace::Applied* placed = nullptr;               // what the joining steps before wrote
    std::vector<Piece>* behind = nullptr;              // the short pieces that would be written now; afterwards those that are needed then
    bool pieces = true;                                // false: the user has said how short a record may be, no piece is added
    std::vector<char> out;                             // by segment of the graph: known not to belong behind the contigs (misread letters, a thin foreign organism); none is added
    const LabelDepth* label = nullptr;
    std::vector<certainty::Library> libraries;
    int threads = 1;
    size_t least = 0;                                  // the shortest contig that is written
    double price = 100, readLetters = 0;               // for the depth floor: right joins that a wrong one costs; letters of a usual read
    int reach = 0;                                     // ... and the length of a long fragment
    bool pairs = true;                                 // false: the library guard says that the pairs cannot be used; 1 to 3 do nothing
};
Done run(Task& t, const Modes& m);

}  // namespace late
}  // namespace ts
