// Which letters the last step will write small, asked before it writes (TESSERACT_SECOND_LOOK, base_certainty.h).
//
// contigs.fasta has small letters that the judge knows nothing of: those that a bridge of one read put in or contradicts, and tips that no read vouches
// for. They are marked when the contigs are written, too late to be asked. The bridges are known before: here their letters are found in the
// records. The tips are not, since the reads as sequenced are counted for them last; where they may come is known, at the ends of the contigs, beside the
// bridges, and with --cut-at-n beside every N, also one that the genes ask for later.
//
// With --uncertain-letters N (certainty::allN()) no small letter is written, and all of these have to be known before the first file is: hidden().
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "base_certainty.h"
#include "dropout_single.h"
#include "emit_post.h"

namespace ts {
namespace weakletters {

struct Found {
    std::vector<certainty::WeakLetter> letters;      // of the records
    std::vector<certainty::Stretch> tips;            // where a tip may come
};
// records: those that the sites refer to, which hold the pieces at objBegin.
Found find(const std::vector<EmitPiece>& pieces, const std::vector<std::string>& records, const std::vector<certainty::Site>& sites, const std::vector<dsingle::Junction>& junctions, int threads);

// `marked`: the contigs `live` with the letters of their weak ends small, as the last step shows them; `junctions` know their tips. Every small letter there
// and in a bridge, by its place in the records, or as a place of the contig (number in `live`, letter) where no record holds it.
struct Hidden {
    std::vector<certainty::WeakLetter> letters;
    std::vector<std::pair<size_t, size_t>> beside;
};
Hidden hidden(const std::vector<EmitPiece>& pieces, const std::vector<size_t>& live, const std::vector<std::string>& records, const std::vector<dsingle::Junction>& junctions,
              std::vector<std::string> marked, int threads);

}  // namespace weakletters
}  // namespace ts
