// --cut-at-n (TESSERACT_CUT_AT_N, off): contigs.fasta without a single N. Every contig is cut at each run of N, and the N are left out.
//
//   names      a contig that holds no N keeps its name. The pieces of one that does keep its number, its depth and its marks, get their own length, and
//              are counted from its front: NODE_12_length_40310_cov_31.0000_plas_2 -> NODE_12_length_8120_cov_31.0000_cut1_plas_2, ..._cut2_plas_2.
//   circles    a circle that is cut is linear: its pieces lose the mark.
//   length     pieces shorter than `least` are left out, as other steps leave out what they cut off; their numbers stay free, scaffolds.fasta still
//              shows them, and cut_at_n.tsv has their letters. With `keepLongest` no contig goes altogether: its longest piece stays.
//   letters    stay as they are, small ones too. Only N cuts.
//
// The assembly is written as without the option up to the last moment; then the texts and every table that names a contig or a place in one
// are told in pieces. scaffolds.fasta keeps the N, and scaffolds.agp builds it from the pieces.
#pragma once

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>

#include "p2_emit.h"

namespace ts {
namespace cutn {

struct Piece {
    size_t contig = 0, from = 0, to = 0;     // letters [from, to) of that contig
    size_t number = 0;                       // from 1; 0: the contig is not cut
    bool written = true;                     // else shorter than the minimum
    std::string name;
};

class Cuts {
public:
    Cuts() = default;                        // nothing is cut
    Cuts(const std::vector<std::string>& texts, const std::vector<std::string>& names, size_t least, bool keepLongest);

    bool any() const { return counts_.cut > 0; }
    bool cut(const std::string& contig) const;
    const CutAtN& counts() const { return counts_; }
    const std::vector<Piece>& pieces() const { return pieces_; }              // contig by contig, all of them
    std::vector<std::string> names() const;                                   // of the written pieces, in the order of the file
    bool fits(const std::vector<std::string>& contigs) const;                 // their N are those that the cuts were made at, and no others
    std::vector<std::string> parts(const std::vector<std::string>& contigs) const;                // the texts of the written pieces
    // The contigs with the texts of the written pieces put back.
    std::vector<std::string> joined(const std::vector<std::string>& parts, std::vector<std::string> contigs) const;

    // Rows of p2_edits.tsv (record, feature, operation, start, end, bases). What a cut goes through becomes one row for each piece. Rows of other records stay.
    std::vector<std::string> edits(const std::vector<std::string>& rows) const;
    // Rows of base_certainty.tsv (contig, position, ...). Those of letters that no written piece holds go to `out`.
    std::vector<std::string> bases(const std::vector<std::string>& rows, std::vector<std::string>& out) const;
    // The text of own_copies.tsv.
    std::string copies(const std::string& table) const;
    // "name:from-to", where the stretch begins.
    std::string place(const std::string& contig, size_t from, size_t to) const;
    // cut_at_n.tsv: every piece and every N of the contigs that were cut. `contigs`: as they would have been written; `out`, `header`: from bases().
    std::string table(const std::vector<std::string>& contigs, const std::vector<std::string>& out, const std::string& header) const;
    // Rewrites scaffolds.agp: its W rows name pieces, the N between them are rows of a known length, and what no piece shows is `unlisted`.
    // `scaffolds`: the records of scaffolds.fasta.
    bool agp(const std::string& path, const std::vector<std::string>& names, const std::vector<std::string>& scaffolds, std::string& error) const;

private:
    std::vector<Piece> pieces_;
    std::vector<size_t> first_;              // contig -> its first piece; one more at the end
    std::unordered_map<std::string, size_t> contig_;
    CutAtN counts_;
    size_t find(const std::string& contig) const;                             // its number; npos
    const Piece* at(size_t contig, size_t letter) const;                      // the piece that holds a letter; null: N
};

// The molecules (replicons.tsv, report.json) in pieces: row by row the contigs `live`, the first ones of the cuts. A cut circle is counted as linear.
p2::RecordStageResult molecules(const Cuts& cuts, const p2::RecordStageResult& whole, const std::vector<EmitPiece>& pieces, const std::vector<size_t>& live,
                                const std::vector<std::string>& texts, std::vector<EmitPiece>& cutPieces);

void log(const CutAtN& c, size_t least);

}  // namespace cutn
}  // namespace ts
