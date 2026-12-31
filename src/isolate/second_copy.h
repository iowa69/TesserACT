// What a second, closely related strain adds to the contigs of an isolate a second time.
//
// Two strains in one tube share most of their text. The steps before tell the two apart by their depth and follow each of them through what
// they share: so a stretch can stand in a contig of the main strain and once more in a thin contig of the other one. In a metagenome that is
// what is wanted. In an isolate every gene of the stretch is counted twice.
//
// TESSERACT_SECOND_COPY=1 leaves the second copy out of contigs.fasta. The whole thin contig, with every letter in which it differs, goes to
// second_copies.fasta, and what only the thin contig has stays in contigs.fasta: every word of k letters that stood there still does.
//
// Which contig is a second copy, and which stretch of it:
//   1. Thin. What belongs to the cells of the isolate stands in every one of them at least once: it has the depth of one copy, or more. So a
//      true repeat is never thin, and a plasmid is not. Thin is a contig that most cells do not have, below half of the main depth, and
//      whose depth is no chance either: 100 to 1 by how much the depths of these contigs differ among themselves. It has to be as much
//      thinner than the contig in which its text stands.
//   2. Repeated, more than own. A word is own when no such deeper contig has it. A stretch between own words is taken out when it is longer
//      than what is own on its two sides together. A contig of which more would stay than go is no second copy: it stays whole, as a plasmid
//      that few cells carry, with genes of the chromosome or of another plasmid on it.
//   3. Long. A contig that would lose less than a molecule is long stays as it is.
//   4. Not in the reads twice. Around a place that is hard to sequence a true repeat can stand in a thin contig, too. Then the reads show its text
//      as often as two copies, twice as often as the letters beside it in the deeper contig. The text that a thin strain shares is shown as often
//      as one copy and the thin one. The nearer of the two holds; where the reads cannot tell, the contig stays.
// A contig that is called a plasmid or a circle is not asked. When the other strain is the larger half, or as deep, nothing is thin: the rule
// fails towards keeping.
#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "one_place.h"

namespace ts {
namespace secondcopy {

struct Contig {
    const std::string* text = nullptr;   // any letter but ACGT is an open one
    double depth = 0;
    bool stays = false;                  // a plasmid, a circle: not asked, but others may repeat it
};

struct Copy {
    size_t contig = 0;
    size_t repeated = 0;                 // letters that are taken out
    double beside = 0;                   // depth of the deeper contigs, the middle of the repeated words
    struct Place { size_t contig, from, to; };
    std::vector<Place> there;            // between which letters of the deeper contigs it stands, by the words that stand there once
    std::vector<std::pair<size_t, size_t>> here;     // and these words in the contig itself: letters [from, to)
    std::vector<std::pair<size_t, size_t>> own;      // [from, to): what stays, with k - 1 letters or more on either side that tell where it belongs
};

struct Answer {
    double main = 0, spread = 0, thin = 0;           // depth of one copy; of the logarithms of the depths; thin is a contig below `thin`
    size_t asked = 0;                                // thin contigs
    std::vector<Copy> copies;                        // in the order of the contigs
};
// `reach`: length of a molecule. What stays is at least `least` letters long, so that it can be a contig.
Answer find(const std::vector<Contig>& contigs, int k, size_t reach, size_t least);

// The fourth question, by copy: how often the reads show the repeated text, and the letters beside it in the deeper contigs.
struct Seen {
    double here = 0, beside = 0;
    bool once(const Copy& c, double depth) const { return beside > 0 && here > 0 && here < beside * (1 + (1 + depth / c.beside) / 2); }
};
std::vector<Seen> look(const std::vector<Contig>& contigs, const Answer& a, const std::vector<certainty::Library>& libraries, int threads);

// The step on the records of the finished assembly. `least`: the shortest contig that is written. mode 2 only writes the log.
struct Left { std::string text; double depth = 0; };
struct Result {
    int mode = 0;
    size_t contigs = 0, letters = 0, repeated = 0, parts = 0;      // left out; their letters; of these repeated; own stretches, now contigs
    double depth = 0, main = 0;                                    // of the contigs left out, the middle; of the genome
    std::vector<Left> whole;                                       // the contigs as they were, longest first
    std::vector<std::vector<oneplace::Applied::Moved>> moved;      // by the old piece of the records: where its letters stand now
    bool wrote() const { return !whole.empty(); }
};
Result run(oneplace::Records& r, oneplace::Applied& rows, const std::vector<certainty::Library>& libraries, int threads, int mode, size_t reach, size_t least);

std::vector<std::string> names(const Result& r);     // of the records of second_copies.fasta
std::string json(const Result& r);       // for report.json, and one sentence for report.html; empty when nothing was left out
std::string html(const Result& r);

}  // namespace secondcopy
}  // namespace ts
