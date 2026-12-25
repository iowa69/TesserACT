// Base certainty (TESSERACT_BASE_CERTAINTY): how likely is each written base to be wrong?
//
// Joins across thin places write bases that one bad read, or no read at all, stands for. The finished
// records are therefore read against the library once more, as sequenced and with its qualities, and each
// base gets a posterior. The loss decides: a wrong base costs kWrongCost times an N.
//   keep      the written base is certain enough
//   mask      it is not: the base becomes N when the files are written, never earlier. An N in the records
//             would be a gap, and a gap cuts the contig.
//   doubtful  it is not by the stated probability, but that says too little: below kMaskFrom, on fewer than
//             kMaskFragments molecules, or at the very end of a sequence. The text stays, the table lists it.
//   mixed     two bases are both real at this column (copies of a repeat, a mixed library), or more calls speak
//             against the text than its own record is deep (a copy the records do not hold). Which one belongs
//             here is not a question of reading errors: the text stays.
//   unseen    no read covers the base: nothing is known, the text stays, the table lists it.
// Another base is never written, however well it looks: the table names it. Against finished genomes
// rewriting was right twice and wrong once (two copies of one molecule carried its error), and in simulations
// it rewrote a thin copy of a repeat whose deep copy the records did not hold.
// A read that contradicts the text a second time, or belongs here only in part, may come from another copy of
// the sequence: it is not heard against the text. So where the text differs from its reads in several near places, it stays.
// Such a read, and one with several equal places, may still confirm the text, in each of its places. The evidence
// is one-sided by intent, so the table's error probability is a score that ranks bases, not a calibrated rate.
// What a call is worth is learned from this library:
//   error[q]    how often calls of quality q contradict a column on which all other fragments agree
//   molecule    how often both mates of a fragment show the same wrong base (an error no quality shows)
//   weakSite    how often the weak calls of one read strand at a column fail together, showing one wrong base.
//               Weak = a call that could not carry a base alone (kWrongCost * error > 1). Such calls come in
//               packs at difficult sequence and outvote the few good ones of the other strand.
//   strandSite  the same for all calls of a strand, good ones included
//   second      how often a column holds two real bases
//   contested   how many of the contested columns are wrong. The odds of a column (Evidence) rest on the
//               assumed forms of error, and how often such columns arise at all is not known beforehand. So
//               the share is learned where it matters: among the columns that even odds would not let stand.
// Each estimate is drawn towards its prior (the claimed quality, or a constant) with a stated weight, so
// thin libraries fall back to the prior. A library without enough agreeing columns is left alone.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace ts {
namespace certainty {

// A wrong base costs as much as this many N (the project's rule for joins and for changes).
constexpr double kWrongCost = 100.0;
constexpr int kMaxQuality = 93;
// Where a stated probability is worth an N. Measured on the masked bases of ten assemblies against finished genomes:
// from here on 42 of 45 were wrong, below on either count 13 of 58 (decided ones).
constexpr double kMaskFrom = 0.05;
constexpr size_t kMaskFragments = 3;

struct Observation {          // one call at one column, on the strand of the record
    uint32_t fragment = 0;    // calls of one molecule share it
    uint8_t base = 0;
    uint8_t quality = 0;
    uint8_t strand = 0;       // read strand on the record
    bool aside = false;       // from a read that is not heard against the text: agrees, teaches nothing
};

struct Calibration {
    std::array<double, kMaxQuality + 1> error{};
    double molecule = 1e-5, strandSite = 1e-5, second = 1e-4;
    double weakSite = 1e-2;                  // per read strand of a column that has weak calls
    std::array<double, 3> level{{1.0 / 3, 1.0 / 3, 1.0 / 3}};   // how much of the strand fails: 25, 50, 80 %
    bool usable = false;
    Calibration();            // the priors: claimed qualities and constants
    bool weak(size_t quality) const { return kWrongCost * error[quality < error.size() ? quality : error.size() - 1] > 1.0; }
};

// The calls of a column under each true base (all bases equally likely before), split by whether one or
// two real bases are at work. Scaled so that the largest entry is about 1.
struct Evidence {
    std::array<double, 4> one{{1, 1, 1, 1}}, two{{0, 0, 0, 0}};
    size_t fragments = 0;
    double of(size_t b) const { return one[b] + two[b]; }
};

// Exact sum over: the true base; no hidden event, or the weak calls or all calls of one strand misread with
// any of three strengths, or a second real base in any of four shares; per molecule, a copying error. Mates and duplicates are one
// molecule. The order of the observations does not matter.
Evidence judge(std::vector<Observation> calls, const Calibration& c);

// Learns weakSite, level and strandSite from columns of known base: one entry per read strand of a column,
// `calls` its calls and `truth` the base that three good calls or more of the other strand agree on.
struct KnownStrand { uint8_t truth = 0; uint32_t good = 0; std::vector<Observation> calls; };   // good: calls behind `truth`
void learnStrands(const std::vector<KnownStrand>& known, Calibration& c);

// P(calls | written base wrong) / P(calls | written base right).
double oddsAgainst(const Evidence& e, int written);
bool bothReal(const Evidence& e);            // two real bases explain the column better than one
inline bool contested(double odds) { return kWrongCost * odds > 1.0; }

// Share of wrong bases among contested columns with these odds, by expectation-maximisation; the prior is one
// column at the break-even share 1 / (kWrongCost + 1).
double learnShare(const std::vector<double>& odds);

enum class Action : uint8_t { Keep, Mask, Doubt, Mixed, Unseen };
struct Decision {
    Action action = Action::Keep;
    int best = -1;            // most probable base
    double wrong = 0;         // probability that the written base is wrong
};
// priorWrong: share of wrong bases among columns like this one.
Decision decide(const Evidence& e, int written, double priorWrong);

// Events of a learning count drawn towards a prior rate that weighs `weight` trials.
double shrink(double events, double trials, double prior, double weight);

struct Site {                 // one row of base_certainty.tsv
    size_t record = 0, position = 0;
    char written = 'N', best = 'N';
    Action action = Action::Keep;
    double wrong = 0;
    uint32_t fragments = 0, forWritten = 0, forBest = 0;
};

struct Stats {
    int mode = 0;
    size_t pairs = 0, placed = 0, rescued = 0, ambiguous = 0, columns = 0, judged = 0, unseen = 0;
    size_t masked = 0, doubtful = 0, mixed = 0, foreign = 0;   // foreign: the mixed ones that exceed the depth of their record
    double learned = 0;       // calls behind error[]
    int insertLow = 0, insertHigh = 0;
    Calibration calibration;
    size_t contestedColumns = 0;
    double contestedWrong = 0;
    double expectedWrong = 0; // wrong bases expected among the contested ones that stay
    double seconds = 0;
    std::string idle;         // why nothing was judged
};

struct Library { std::string r1, r2; bool interleaved = false; };   // r2 empty: single reads, unless interleaved

int mode();                   // 0 = off, 1 = act, 2 = audit (log only)
// Judges every base of `records` (N and lower case are left alone). Sites are ordered by record and position.
Stats run(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode,
          std::vector<Site>& sites);
void logStats(const Stats& s);

// The same base in a text cut out of `record` (or trimmed, rotated or turned since): at `from` when the text
// starts there, else where its 63 bases of context, which the record must hold once only, occur exactly once on
// either strand. npos = not found.
size_t locate(const std::string& text, const std::string& record, size_t position, size_t from);

// Writes N at the masked sites of `text`, a piece of records[record] that began at `from`. `rows` (may be
// null) receives one table row per masked, doubtful or unseen site found in the text. Returns the number of N.
size_t applyMask(std::string& text, const std::string& name, const std::vector<std::string>& records,
                 const std::vector<Site>& sites, size_t record, size_t from, std::vector<std::string>* rows);
const char* tableHeader();

}  // namespace certainty
}  // namespace ts
