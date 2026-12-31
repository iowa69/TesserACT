// TESSERACT_OWN_COPY: every molecule gets its own copy of a piece that several share.
//
// The graph writes a stretch that several molecules hold once, with their depths added up, and the contigs hold it
// once: every other molecule loses it. Which arm goes on to which behind such a piece is often open. That
// the molecule of an arm holds the piece is not: where an arm has one way on, whoever goes on goes through all of the piece, be it
// a ring, a piece twice in a row, two molecules or five. So the arms of one side each get the piece, and no pairing is claimed.
// Of a small ring that shares a piece with a passing molecule this gives one full turn, written linear.
//
// One side only: two arms of a side stand before two different places of the piece, so its molecules hold it at least as often as
// that side has arms. The side with more arms still without the piece, then the one with the longer contigs.
//
// What can be wrong is that the graph has lost a word of the arm's own molecule: a letter in which it differs from the others, or the
// place where it leaves them. Both show in the reads that hold the k - 1 letters before a place and go on with another letter than the
// copy. At every place of every copy the reads are asked whose letter that is (holdsOther): the arm's molecule has a depth, and that many
// reads must go on with its letter. An unsure letter becomes N (small letters 2: the likelier one, in lower case); where the other reads do not come back, the copy ends.
// All numbers are learned from the places asked. One wrong costs as much as a hundred missed, so the bar is 100 to 1.
//
// What nobody read can be wrong, too: a molecule at 3x leaves no read at one place in twenty, and in a long piece, or in one where it
// differs often, that adds up. So every owner has a rate at which it differs from the piece (class Rates). How such rates are spread is learned from
// all copies, how high this one is from the places of the copy itself; the copy ends where it is no longer true at 100 to 1. An arm whose
// owner cannot be told from one that left the piece at once gets no copy.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

#include "emit_post.h"
#include "gfa.h"
#include "graph.h"
#include "own_fragments.h"

namespace ts {
namespace owncopy {

// ---- one place of one copy ----------------------------------------------------------------------
struct Learned {
    double error = 0, shape = 1;    // reads that go on with one given wrong letter, per read: mean and gamma shape
    double differ = 0;              // share of the places where a second molecule goes on with one given other letter
    double spread = 0;              // squared variation of a molecule's depth from place to place
    double scale = 1;               // reads that go on at a place, per read that goes on behind k - 1 letters
    double widest = 1;              // the most reads at one place
};
struct Seen { uint32_t all = 0, other = 0; double times = 1; };   // reads that go on, those with one given other letter, places like this
// error, shape, differ and widest from all places asked (expectation-maximisation, the shape by its likelihood).
Learned learn(const std::vector<Seen>& seen);
// Chance that the molecule of an arm of this depth (known from `behind` reads' worth of sequence) goes on with the other letter:
// `same` reads go on with the copy's letter, `other` with that one. Other molecules may stand behind either, at any depth.
double holdsOther(double depth, double behind, double same, double other, const Learned& l);
// TESSERACT_OWN_SHARE: whose letter is it where the reads show two? The depths of the two letters do not tell (holdsOther() is at one half or on
// the wrong side as often as on the right one: behind an arm stand the close relatives that were merged into it, and arms that ended before the
// piece). What tells is how the piece was made: the graph kept the letter of the deepest, place by place. So the deepest of the arms that lead
// into a piece goes on with the letters of the piece, and of any other arm it is open, one half each. The depths are counted from so many reads: the
// chance that an arm has the other letter is one half of the chance that another arm is deeper. It never says that the other letter is the
// better one: the letter of the graph stands (small, TESSERACT_SMALL_LETTERS=2).
struct Arm { double depth = 0, behind = 1; };              // mean depth, and the reads per unit of it that it is known from
double notDeepest(const Arm& arm, const std::vector<Arm>& others, double spread);
// How well the reads of a place speak for a difference of the owner that the graph has lost, seen or not: P(reads | the owner has another
// letter) / P(reads | it has the written one), the mean over the three other letters.
struct Place { uint32_t same = 0, other[3] = {0, 0, 0}, shortSame = 0, shortOther[3] = {0, 0, 0}; };   // reads behind k - 1 letters, behind a short word
constexpr uint32_t kNotAsked = UINT32_MAX;                 // for shortOther: the graph holds this letter behind the short word elsewhere
class Owner {
public:
    Owner(double depth, double behind, const Learned& longer, const Learned& shorter);
    double differs(const Place& p);
private:
    using Memo = std::unordered_map<uint32_t, double>;
    double kept(Memo& memo, uint32_t n, double depth, const Learned& l, bool alone);
    double depth_, behind_, extra_;
    Learned long_, short_;
    Memo same_, other_, more_;
};
// Differences per letter between an owner and the piece: how the owners of this sample are spread over the rates (expectation-maximisation, no
// form assumed), from the odds of all places of every copy. The end of a piece counts as a difference: there its owners part.
class Rates {
public:
    // `parts`: at the end of what was asked its owners part, which counts as a difference. So it is behind a shared piece, and not at the end of a stretch with one way only.
    explicit Rates(const std::vector<std::vector<float>>& owners, bool parts = true);
    // Letters of a copy that are true at 1 - bar. `noted`: places already written as N or with the owner's letter.
    size_t sure(const std::vector<float>& odds, const std::vector<char>& noted, size_t until, double bar) const;
    // For every letter the chance that it, or one before it, is not the owner's. `other[i]` != 0: another letter than the asked one is written there; it is asked for
    // only where the chance of a difference is above 1 - bar, and set to 0 elsewhere.
    std::vector<float> doubts(const std::vector<float>& odds, std::vector<char>& other, size_t until, double bar) const;
    std::vector<double> rate, share;
private:
    bool parts_;
    std::vector<double> like(const std::vector<float>& odds) const;
    std::vector<double> of(const std::vector<double>& like) const;
};
// Chance that `tail`, the letters of the reads behind the other letter, is the text of the copy from there on, with letters changed at
// an unknown rate and at most one gap, against any other text. `differ` gets the letters of the text that are in doubt, by their place, with
// the letter of the reads; N where the reads have none there, or more of them. Where the reads leave the text for good, `differ` ends.
struct Doubt { size_t at; char other; };
double comesBack(const std::string& tail, const std::string& text, std::vector<Doubt>& differ);

// ---- on the finished contigs --------------------------------------------------------------------
struct Grown {
    std::string front, back;        // letters to write before and behind the contig
};
struct Made { std::string text; double depth = 0; uint32_t unitig = 0; };   // an arm too short for a record of its own, with its copies
struct Stats {
    size_t pieces = 0, copies = 0, whole = 0, cut = 0, open = 0, letters = 0, changed = 0, made = 0, unwritten = 0, ended = 0, none = 0, partial = 0;   // ended: before the last letter, for what nobody read; none: at the first; partial: not made, `forks` 3
    Learned learned, learnedShort;    // behind k - 1 letters, behind a short word
    double otherwise = 0;             // TESSERACT_OWN_SHARE: open letters that are the other one, as many as the chances add up to
    double rate = 0;                  // the middle rate of the owners, differences per letter
    double seconds = 0;
};
struct Open {                        // a place written as N
    uint32_t at = 0;
    char written = 'N', other = 'N'; // the letter of the piece, the one the arm's molecule may have
    double chance = 0;               // that it has the other one, or that the reads which show it are its own
    uint32_t forWritten = 0, forOther = 0;   // reads that go on with either
};
struct Row {                         // one copy, read outward
    size_t contig = 0;               // the contig it was written to; for `made` the number in Result::made
    bool front = false, made = false;
    size_t length = 0, full = 0;     // letters written, letters of the pieces it leads through
    std::vector<uint64_t> walk;      // these pieces, (unitig << 1) | orientation
    std::vector<Open> open;          // in order
    size_t changed = 0;              // letters that are not the pieces' own
    // The last of these letters stand there because the graph has one way only (certain_ends.h): 1 where one is small, 0 where two molecules that are surely of the record
    // show it and none another. chance: that the record's strain has something else at the last of them, or before it. They are not in `open`.
    std::vector<char> concluded;
    double chance = 0;
    std::vector<float> goes;         // `forks`: the chance, from the depths, that the molecule goes into each piece
    std::string text;
};
struct Result {
    std::vector<Grown> contigs;
    std::vector<Made> made;
    std::vector<Row> rows;
    std::vector<char> spare;         // `forks`: contigs (of toRecords: pieces) that are nothing but what a copy holds letter by letter, where every molecule that the depths
                                     // show has it: 1 where the molecules come in at its first letter, 2 at its last, 0 all others. The k - 1 letters there are the end of an arm.
    Stats stats;
};

// `forks` (TESSERACT_OWN_COPY_FORKS): a piece is shared where molecules meet at one of its ends, too. Two genomes that run through a stretch
// and at its other end into one that three hold, or to where the reads end, both hold all of it; without this, one of them loses it.
// Every step into such a piece is asked of the depths, too: as deep as its arms together, at 100 to 1 against without this one; 2: rather than without.
// And a walk goes on into a further piece only where not all molecules of that piece have it from its other end already.
// 3: as 1, but whole or not at all. Whole: the reads hold up every letter of the pieces that the depths let the molecule into (some may be open); the
// last k - 1 may be missing where another piece follows, which begins with them. The depth speaks for a molecule in all of the piece;
// where its reads do not, it is often a stranger's: the 56 parts in the 1 GB run gave their owners 30 kb and wrote 154 kb twice. In two close strains alone
// 13 parts gave 58 kb for 14. Pieces where molecules meet at both ends keep their copies, whole or not.
// Calls take(read, worker) for every read, on up to `threads` workers; called twice, with `forks` three times, with the same reads.
using Reads = std::function<void(const std::function<void(const std::string&, int)>&)>;
// Told before the step takes more: how many bytes, beside what the reading takes, and for what.
using Room = std::function<void(double bytes, const char* step)>;
// TESSERACT_ARM_DENIED (arm_denied.h): a copy ends before the letter that the arm's own fragments deny. The question above is of single reads and of all that stand behind k - 1 letters; this one
// is of the fragments with the arm's last own letter alone, with both reads, and it is of no weight how deep the others are.
struct Own {
    int mode = 0;                    // 1: only the log, 2: act
    size_t reach = 0;                // letters behind the arm that a fragment can show
    ownfrag::Fragments fragments;    // called twice
};
// `contigs` without N at their ends. Unitigs shorter than `least` that no contig holds are arms too, but for the `foreign`.
Result run(const UnitigGraph& g, const std::vector<std::string>& contigs, size_t least, const Reads& reads, int threads, const std::vector<char>& foreign = {}, int forks = 0, const Room& room = {}, const Own& own = {});
void logStats(const Stats& s);

// ---- as the last step of a run ------------------------------------------------------------------
// The records of contigs.fasta get their copies (EmitPiece::ownFront and so on). Scaffolds stay as they are, and so does the record that is the
// shared piece alone; with `forks` the caller can leave those of Result::spare out. Row::contig is the number of the piece. Result::made has no scaffold, and no row in scaffolds.agp and replicons.tsv. `foreign`: unitigs of another organism, written to a file of their own.
// `ring[i]`: piece i was taken for a circle and is written linear, because nobody proved it. Where its first k - 1 letters stand at its end once
// more it is one whole turn: neither end is one, as with a circle, or the turn would be written twice. Without them its ends are ends.
bool meets(const std::string& record, size_t k);
std::string turn(const std::string& record, size_t k);      // such a record, or a circle, as run() has to see it: a little on past where it began
Result toRecords(const UnitigGraph& g, std::vector<EmitPiece>& pieces, const std::vector<char>& foreign, size_t least, const Reads& reads, int threads, const std::vector<char>& ring = {}, int forks = 0,
                 const Room& room = {}, const Own& own = {});
// The walks of Result::made, where they spell the text but for N.
std::vector<GfaPath> madePaths(const Result& r, const std::vector<std::string>& names);
// Rows of base_certainty.tsv for the N of every copy: number of the piece or of Result::made (true), before the record's own letters or behind.
// `small`: the likelier of the two letters stands there in lower case (certainty::smallLetters() 2), and the row tells of that one.
struct OpenRow { size_t of = 0; bool made = false, front = false; std::string row; size_t at = 0; char letter = 'N'; };      // at: in the record as written; letter: the one that stands there
std::vector<OpenRow> openRows(const Result& r, const std::vector<EmitPiece>& pieces, const std::vector<std::string>& madeNames, bool small = false);
// The letters of a row that certain_ends.h wrote: made small in the record's text, and their rows of base_certainty.tsv in the order of the record. Made when they are
// written, for a large metagenome has millions.
size_t concludedSmall(const Row& w, std::string& record);      // how many of them
// A row of p2_edits.tsv (record, feature, operation, start, end, letters) in the record with its copies: `before` letters stand at its front.
std::string moved(const std::string& row, const std::unordered_map<std::string, size_t>& before);
// own_copies.tsv: every copy, by its place in the record.
std::string table(const Result& r, const std::vector<EmitPiece>& pieces, const std::vector<std::string>& madeNames);

}  // namespace owncopy
}  // namespace ts
