// fix 1: carry-only junctions (1.4-dev graph, 2026-09-25).
//
// A rung counts the previous rung's contigs into the same table as the reads, at weight
// w = 4 per k-mer occurrence, and cuts at an abundance cutoff of about 2. So every carried
// k-mer is solid whether or not any read contains it. That is the point of the carry --
// it keeps sequence a smaller k resolved -- but it also keeps sequence a smaller k got
// WRONG. Two loci sharing an h-bp word W (h >= k0-1) are joined at k0 through W; if
// simplification at k0 then deletes the true continuations, the carried unitig spells
// A-left + W + B-right, and at every later rung k the k-h-1 k-mers that span the junction
// have zero read support and survive on the carry weight alone. Being interior to one
// unitig, no per-unitig rule ever sees them. (First seen in a public A. baumannii genome.)
//
// The same zero-read signature -- an interior run of at most k-1 read-absent k-mers
// between read-supported k-mers -- is also what a genuine thin read overlap looks like,
// and keeping that bridge is what the carry is for. The two differ at the flanks: at a
// false junction the reads show a DIFFERENT continuation out of the flank (the true A-right
// or B-left), at a thin overlap they show none. So a run is gated only when a flank has a
// competing read-supported continuation.
//
// Links that nothing shows (TESSERACT_LINK_SHOWN, 1 with --meta). "At a thin overlap they show none" is also what a thin
// genome shows beside a FALSE junction: at 1,929 of 2,222 wrong joins of the first word length (full practice sample) one
// single read goes on differently, too few for a competitor. The number of shared letters tells more. The graph of the first
// word length k0 ties two words as soon as they share k0 - 1 letters, and asks no read whether one follows the other. If the
// flanks of a run share h > k0 letters, every word of k0 + 2 letters along the contig stands in one flank or the other, so
// reads show each of them. If they share h <= k0, the words that hold the shared letters and one more on either side stand in
// neither: the way across rests on the graph alone. So for these runs the question is asked, literally: does a read hold one
// of these words, or the molecule of two mates that overlap (mate_words.h)? If not, the run is withheld, with a competitor or
// without. No letter is lost by it, both ends keep the shared ones, and the steps behind the ladder, which weigh pairs,
// rivals and lengths by learned odds, decide about the two ends.
// The bound is the first word length and not the one before k. A run of 25 letters is as unread at k = 55 as it was at 33,
// but its words of 23 letters were all read; with the bound at 33 every such thin place would be opened one step later, and
// at the end each one whose reads share less than 87 letters.
//
// Held back that way are nearly always right links (1 GB practice sample: 791 of 844), as a thin place shows no link at all. With `weigh`
// (TESSERACT_LINK_SHOWN=3, link_odds.h) what the reads show past the shared letters is asked once more, and what is surely right is given
// back. It is asked once: the steps that follow see the same reads, so an answer holds for them, too (`settled`).
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "counter.h"

namespace ts {

// A run the gate would withhold: k-mers [first, last] of carry[contig] (positions of their first bases).
struct CarryRun {
    size_t contig = 0, first = 0, last = 0;
    uint64_t readsLeft = 0, readsRight = 0;   // read counts of the k-mers beside the run
};
// Second opinion on those runs (ladder_learn.h): true = the run stays in. Without one, all are withheld.
using CarryJudge = std::function<std::vector<char>(const std::vector<CarryRun>&)>;

// A link with what stands on either side of it, at most a word of the step beyond the shared letters [begin, end).
struct LinkText {
    std::string seq;
    size_t begin = 0, end = 0;
};
struct LinkExamples {
    std::vector<LinkText> asked;      // held back, as nothing shows them
    std::vector<LinkText> right;      // read as little, without a competitor either, but on more shared letters
    std::vector<LinkText> wrong;      // two ends at a fork that the reads lead elsewhere, and no way out is shown twice
    std::vector<uint8_t> otherEnd;    // for each of `wrong`: 2 = both ends are led so, 1 = the other one is led to where no contig starts, 0 = no read goes on from it
};

struct LinkQuestion {
    int first = 0;        // the first word length of the ladder; 0 = nothing is asked
    bool act = false;     // false: count only
    // Of words of `length` letters (canonical, sorted, each once): 1 = a read holds it, 2 = only the molecule of two mates, 0 = nothing does.
    std::function<std::vector<uint8_t>(const std::vector<Kmer>& words, int length)> shown;
    // Which of `asked` are given back; none without it.
    std::function<std::vector<uint8_t>(const LinkExamples&)> weigh;
    int fork = 0;         // letters that two contigs share which meet at a fork of the graph they come from; 0 = no examples are wanted
    std::vector<Kmer>* settled = nullptr;   // the words of the links given back at this step and before it, sorted
};

// Runs by the number of letters that their flanks share. Counted only when a LinkQuestion comes along.
struct SharedLetters {
    size_t runs = 0;
    size_t rival = 0;         // a competitor by the rule of the mode
    size_t oneRead = 0;       // none, but a single read goes on differently (known only where the table holds words seen once: cutoff 1, as with --meta)
    size_t backByRead = 0, backByMates = 0;   // no competitor and few letters, but a read, or a molecule, shows the link: stays
    size_t backByOdds = 0;    // nothing shows it, but what the reads show past the shared letters says that it is right; now or at a step before
    size_t backByJudge = 0;   // a competitor, but the judge keeps the run
    size_t heldRival = 0, heldUnshown = 0;    // withheld for a competitor; because nothing shows the link
};

struct CarryGateStats {
    size_t carriedKmers = 0;       // k-mer positions scanned in the carried contigs
    size_t readAbsent = 0;         // of those, solid only through the carry weight (read count 0)
    size_t runs = 0;               // maximal interior zero-read runs between read-supported k-mers
    size_t runsTooLong = 0;        // of those, longer than k-1 (not a junction signature)
    size_t runsNoCompetitor = 0;   // spared: no competing read-supported continuation at the flank(s)
    size_t candidates = 0;         // runs that meet the rule (withheld only when mode > 0)
    size_t runsReleased = 0;       // candidates the judge kept
    size_t runsGated = 0;          // runs actually withheld
    size_t runsUnshown = 0;        // runs without a competitor, of a link that nothing shows (LinkQuestion): withheld too, unless it only counts
    size_t kmersWithheld = 0;      // k-mers that dropped out of the solid table
    std::vector<SharedLetters> shared;   // by the letters shared; empty without a LinkQuestion
};

// `carry`: the contigs that were counted into `solid` at `carryWeight` per k-mer occurrence
// (KmerCounter::count(reads, carry, carryWeight) followed by extractSolid). The read count of
// a solid k-mer x is then solid(x) - carryWeight * occurrences(x in carry), exactly.
//
// mode 0: dry run -- count everything, change nothing.
// mode 1: withhold a candidate run when EITHER flank has a competing continuation whose read
//         count is at least max(cutoff, 2).
// mode 2: require a competing continuation at BOTH flanks.
//
// Withholding removes the carry weight of each occurrence in the run; a k-mer whose count
// then falls below `cutoff` leaves the table (its read count is 0, so it always does unless
// another carried occurrence still holds it). Decisions are taken on the unmodified table
// and applied afterwards, so contig order does not matter. `judge`, when given, sees every
// candidate before that and may keep it (mode > 0 only). `threads` changes the time, never the result. `link`: see above; it
// withholds only when mode > 0 as well.
CarryGateStats gateCarryOnlyJunctions(const std::vector<std::string>& carry, KmerTable& solid,
                                      int k, uint32_t carryWeight, uint32_t cutoff, int mode,
                                      const CarryJudge& judge = nullptr, int threads = 1, const LinkQuestion& link = {});

}  // namespace ts
