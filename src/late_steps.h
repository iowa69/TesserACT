// The late steps: what is asked of the finished assembly before its files are written, in this order.
//
//   1. TESSERACT_MOSAIC        mosaic_open.h          a contig that runs from one place of the genome into another is opened there, or gets the
//                                                     letters of its own molecules
//   2. TESSERACT_SECOND_LAYER  second_layer_apply.h   contig ends that are still open are joined where independent solvers agree
//   3. TESSERACT_RING_PROOF    p2_emit.h              a circle whose length is not proven loses the word
//
// WHY IN THIS ORDER. The layer must see the opened contigs: a contig that runs into a strange place shows the layer a strange end. What the
// layer joins has to stand up to the question of step 1, so nothing that was opened is closed again by the same molecules. The circles come
// last: the pairs have shown that the end of such a contig is followed by its start, only the length between is open. So its ends are no open
// ends, and the layer must not be offered them.
//
// WHY HERE, behind every other step: then they need nothing but the finished files and the reads, and a program can do them on a run of long ago
// (tools/late_steps_main.cpp) with the result that the whole assembly would have had. For that the records are taken as the files show them:
// depths with four decimals and as printed, no notes that the files do not hold.
//
// Everything is done on a copy. When no step writes anything, the records, and so every file, are what they were.
#pragma once

#include <string>
#include <vector>

#include "mosaic_open.h"
#include "one_place.h"
#include "second_layer_apply.h"

namespace ts {
namespace late {

struct Modes {
    int mosaic = 0, layer = 0, ring = 0;
    bool any() const { return mosaic || layer || ring; }
};
Modes modes();                           // by the switches

// A depth as a file shows it.
double shown(double depth);
// The graph as assembly_graph.gfa shows it. `label` (may be null): what is printed beside a sequence of that depth.
UnitigGraph shown(const UnitigGraph& g, const LabelDepth* label);

struct Piece { std::string text; double depth = 0; };      // a short piece of the graph that stands behind the contigs (short_pieces.h)

struct Done {
    mosaic::Opened opened;
    secondlayer::Books layer;
    size_t circles = 0;                  // that lost the word in step 3
    bool wrote() const { return opened.wrote() || layer.wrote() || circles > 0; }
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
    bool pairs = true;                                 // false: the library guard says that the pairs cannot be used; 1 and 2 do nothing
};
Done run(Task& t, const Modes& m);

}  // namespace late
}  // namespace ts
