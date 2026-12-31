// The depth that is printed beside a sequence: contig names, dp:f: of the graph file, report.
//
// The depth of a graph piece is the k-mer count the graph was built from. Two things keep that number
// away from the depth the molecule was sequenced to:
//
//   1. Reads left out. DEEP_NORM (deep_norm.h) keeps about 2x the peak of every replicon at 30x the
//      peak or more, so that its sequencing errors stay below the abundance cutoff. The graph is right to
//      be built from those reads, but a plasmid at 40 copies and one at 150 were both printed as about 2.
//      factor() is the share that was left out: (all reads) / (reads kept) over the words of the sequence,
//      both counted on the uncorrected reads, so errors cancel. The words are long (kLongWord, or two thirds
//      of the read length), because a stretch of the chromosome that resembles a deep plasmid shares most
//      21-base words with it and was printed at several times its own depth. It is 1, and the printed
//      number does not change by a digit, unless thinning reached at least three quarters of the words.
//   2. Carried contigs. Every step after the first counts the contigs of the step before with the
//      reads, at a fixed weight (TESSERACT_CARRY_WEIGHT, 4). The constant sits on every piece alike, so
//      it draws all depth ratios towards 1: 5 copies at 15x read 3.3. With TESSERACT_LABEL_READS_ONLY=1
//      carried() is taken off again. Off by default: it changes the number in every name.
//
// The nodes keep the graph's own depth, and no step that chooses bases, joins or copies reads this one.
// The one exception has its own switch, TESSERACT_REPLICON_TRUE_DEPTH (default 0): the plasmid call.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "counter.h"

namespace ts {
namespace save { struct Fields; }          // save_fields.h: writes the parts of a class to a save point and reads them back

class SequenceStore;

class LabelDepth {
    friend struct save::Fields;
public:
    // `ids` are the reads about to be left out, ascending and still readable; `all` counts every read at `k`
    // (the correction table). A long word is an error, and not kept, when a word of length k in it is below
    // a quarter of `floor` (the single-copy peak).
    static constexpr int kLongWord = 99;
    void addLeftOut(const SequenceStore& reads, const std::vector<uint32_t>& ids, const KmerTable& all,
                    int k, double floor, int threads);

    // The contigs counted along with the reads at the graph's k, and their weight. Each call replaces the
    // one before, so the last step's stay. Holds 8 bytes per word.
    void setCarried(const std::vector<std::string>& contigs, int k, uint32_t weight);

    bool any() const { return left_.size() > 0 || !carried_.empty(); }
    size_t words() const { return left_.size(); }

    double factor(const std::string& seq) const;     // >= 1
    double carried(const std::string& seq) const;    // >= 0, mean over the words of the sequence
    // The depth to print for a sequence of graph depth `depth`.
    double operator()(const std::string& seq, double depth) const;

private:
    int k_ = 0, graphK_ = 0;
    uint32_t weight_ = 0;
    KmerTable all_, left_;               // the long words of the reads left out: count in all reads, in those left out
    std::vector<uint64_t> carried_;      // hashes of the carried words, ascending, one per occurrence
};

}  // namespace ts
