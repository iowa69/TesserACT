// LADDER (TESSERACT_LADDER_LEARN, default 0): joins of a smaller k that no read holds as a whole word at the next k.
//
// The carry gate (carry_gate.h) withholds a carried junction when the reads show another continuation twice. It sees
// CORRECTED words only: a read that crosses the junction with a few wrong bases gives no word at all, and two reads
// with the same poor base give a "competitor". This judge goes back to the reads as sequenced. Let W be the word the
// two flanks share. A fragment that crosses W and goes on beyond both of its ends votes: it agrees with the carried
// sequence on both sides, or it agrees on one side and is something else on the other.
//
//   per side      log P(bases, qualities | carried sequence) - log P(... | unrelated sequence); the error rate of each
//                 quality value is measured on known sequence of the same library
//                 W is the longest word the flanks share, so a read of the other place differs right beside it. A read
//                 that does so is no witness for the junction, however well the rest fits
//   per fragment  one vote, both mates together. A known join shows a contradicting vote at rate eta, a splice of two
//                 unrelated places an agreeing one at rate c; both are measured in this library (hidden known joins,
//                 decoys), and a vote never counts for more than eta allows
//   odds          prior 1:1, times the votes, against two ways to be wrong. The flanks lie far apart: then pairs with a
//                 mate on either side of W are accidents, as at the splices. Or (0.3 of the false junctions) they are
//                 neighbours: then such pairs are normal, but two places instead of one send fragments across W, and
//                 how many cross per pair that straddles is known from the known joins. More of them than that speaks
//                 against; fewer never speaks for the junction (a stretch between two equal words that is hard to read
//                 loses them too), so no number of pairs replaces the votes
//   per molecule  copies of one molecule (same first and last base) agree once
//
// Kept from 100:1. It only ever RELEASES a junction the gate would withhold. It does not know, and leaves today's
// decision, when: reads of another copy lie on the place (a repeat: the votes of the copies cannot be told apart),
// the reads prefer another base than the carried one, there are no qualities, or the library has too few controls.
// Nothing uses a genome-wide depth.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "carry_gate.h"
#include "seqio.h"

namespace ts { namespace ladder {

// A window of carried sequence; [wBegin, wEnd) is the word both flanks share.
struct Junction {
    std::string seq;
    size_t wBegin = 0, wEnd = 0;
};

// P(wrong base | the letter read, its quality, mean quality of the bases around it), measured on known sequence; Phred
// with the weight of ten bases where the library is silent. The surroundings matter because errors come in runs in a
// failing read, the letter because two-colour machines read a lost signal as G, in many reads at the same place: a model
// of single qualities takes both for another copy of the sequence.
constexpr size_t kQualities = 94, kSurroundings = 10, kLetters = 4;
using Tally = std::array<uint64_t, kQualities * kSurroundings * kLetters>;
struct ErrorModel {
    std::array<double, kQualities * kSurroundings * kLetters> wrong{};
    ErrorModel();
    void learn(const Tally& bases, const Tally& errors);
};
// Index of a base into the model. A base without a quality counts as quality 1; a library without any is not judged.
int errorKey(int quality, double around, int letter);
// The keys of all letters of a read as sequenced.
void errorKeys(const SequenceStore& reads, size_t read, std::vector<int>& keys);

struct Evidence {
    uint32_t agree = 0;       // molecules that cross W and match both sides
    uint32_t duplicates = 0;  // further copies of them, not counted
    uint32_t contra = 0;      // fragments that cross W, match one side and are something else on the other
    uint32_t straddle = 0;    // fragments with one mate on either side, neither crossing
    uint32_t unsure = 0;      // fragments that may come from here or from another place: they decide nothing (log only)
    uint32_t otherCopy = 0;   // fragments of a similar but different sequence, which another fragment shows too
    uint32_t fragments = 0;   // fragments on W or on the bases beside it
    bool baseDoubt = false;   // the reads prefer another base than the carried one near W
};

struct Model {
    bool ready = false;
    ErrorModel err;
    double eta = 0.5;         // a known join shows a contradiction, per vote
    double stray = 0.5;       // a place without another copy shows a read that looks like one, per fragment
    double chance = 0.5;      // a splice of two places shows an agreement, per vote
    double repeatShare = 0.5; // share of places that carry reads of another copy
    double repeatRate = 0.5;  // and how often a fragment there is of another copy
    double accident = 0.5;    // pairs that straddle a splice, per splice
    double crossing = 0;      // fragments that cross W per pair that straddles it, at known joins; 0 = no pairs
    size_t controls = 0, decoys = 0, controlVotes = 0, decoyVotes = 0;
    size_t controlsKept = 0, decoysKept = 0;   // what the finished rule does to them
};

// log P(observed | carried) - log P(observed | unrelated). One pair per aligned base: does it match, and its errorKey.
double sideLogOdds(const std::vector<std::pair<bool, int>>& bases, const ErrorModel& err);
// log P(observed | another copy that differs at 1 to 30 % of its bases) - log P(observed | carried).
double copyLogOdds(const std::vector<std::pair<bool, int>>& bases, const ErrorModel& err);

// Posterior log odds that the junction is real; -infinity when the rule does not know.
double junctionLogOdds(const Evidence& e, const Model& m);
bool keeps(const Evidence& e, const Model& m);

// Evidence for every junction from one pass over the reads as sequenced. With `bases` and `errors` the qualities of the
// aligned bases are tallied instead of the votes for each base (baseDoubt stays false).
std::vector<Evidence> collect(const SequenceStore& reads, const std::vector<Junction>& js, const ErrorModel& err, int threads,
                              Tally* bases = nullptr, Tally* errors = nullptr);

// Learns the model from known joins and splices of `carry`, with a shared word of `w` bases.
Model learn(const SequenceStore& reads, const std::vector<std::string>& carry, size_t w, int threads);

// The judge of one rung (carry_gate.h): which of the runs stay. Learns the model on first use and keeps it in `m`.
// `widestK`: the last k of the ladder. `act` false: decides and logs, and keeps nothing.
std::vector<char> judge(const SequenceStore& reads, const std::vector<std::string>& carry, const std::vector<CarryRun>& runs, int k,
                        int widestK, int threads, bool act, bool verbose, Model& m);

}}  // namespace ts::ladder
