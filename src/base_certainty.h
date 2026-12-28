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
//   unseen    no read covers the base: nothing is known, the text stays, the table lists it. Where reads do lie across it
//             and all of them hold N there, no letter is known and the text shows N.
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
#include <memory>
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
    uint8_t strand : 1;       // read strand on the record
    uint8_t foreign : 7;      // how likely its read comes from another copy or strain, by the read's other columns: foreignCode(), 0 = not asked
    bool aside : 1;           // from a read that is not heard against the text: agrees, teaches nothing
    uint8_t place : 2;        // TESSERACT_LONE_JUDGED, of such a read that does contradict: does it belong here? 1 its mate and its other letters say so, 2 one of the two,
                              // 3 neither; 0 = heard, or not asked
    Observation() : strand(0), foreign(0), aside(false), place(0) {}
};

// Does a read belong to the sequence it lies on? (TESSERACT_BEST_LETTER) It may differ from the text for two reasons: one of the two was
// misread, or it comes from another copy or a close strain. The places tell them apart. Misread letters are weak ones, on the read or
// behind the text; letters of another copy are as good as all others. So the reads of the sample are a mixture of those that belong here
// and those of copies at four distances, and how many there are of each is learned from all of them together.
constexpr std::array<double, 4> kDistance{{0.003, 0.01, 0.03, 0.1}};   // letters per letter in which a copy differs
struct Origin {
    std::array<double, 5> share{{1, 0, 0, 0, 0}};     // of the placed reads: those that belong, and those of each distance
    double foreign() const { return share[1] + share[2] + share[3] + share[4]; }
    double divergence() const;                        // mean distance of the foreign ones
};
struct Differences {          // of one read
    uint64_t read = 0;
    uint32_t columns = 0;     // letters compared
    std::vector<float> chance;    // of each that differs: how likely one of the two, call or text, is misread there
};
// clean[n]: reads that show the text's letter on all of their n columns.
Origin learnOrigin(const std::vector<Differences>& reads, const std::vector<double>& clean);
// The chance that the read is foreign, judged by its columns without the difference `without` (-1: all of them).
double foreignChance(const Origin& o, const Differences& read, long without);
// How far a letter that differs counts as misread, when its read is foreign with this chance; in steps of 1/1024, so that sums do not depend on their order.
double misreadShare(const Origin& o, double foreign, double chance);
uint8_t foreignCode(double chance);       // twelve steps per power of ten of the odds, 1 .. 127
double foreignOf(uint8_t code);           // 0 for 0

struct Calibration {
    std::array<double, kMaxQuality + 1> error{};
    double molecule = 1e-5, strandSite = 1e-5, second = 1e-4;
    double weakSite = 1e-2;                  // per read strand of a column that has weak calls
    std::array<double, 3> level{{1.0 / 3, 1.0 / 3, 1.0 / 3}};   // how much of the strand fails: 25, 50, 80 %
    int window = 0;           // TESSERACT_THIN_LETTERS: error[] goes by what a call is worth with as many beside it; 0 = by its own quality
    double divergence = 0;                   // how often the letter of a foreign read (Observation::foreign) is not the one of this copy
    bool usable = false;
    Calibration();            // the priors: claimed qualities and constants
    bool weak(size_t quality) const { return kWrongCost * error[quality < error.size() ? quality : error.size() - 1] > 1.0; }
};

// The calls of a column under each true base (all bases equally likely before), split by whether one or
// two real bases are at work. Scaled so that the largest entry is about 1.
struct Evidence {
    std::array<double, 4> one{{1, 1, 1, 1}}, two{{0, 0, 0, 0}};
    std::array<double, 4> real{{1, 1, 1, 1}};    // ... with this letter as a real one, of this copy or of another
    std::array<double, 4> other{{0, 0, 0, 0}};   // the part of `real` in which two bases are real and this letter is the one of the other copy
    size_t fragments = 0;
    double of(size_t b) const { return one[b] + two[b]; }
};

// Exact sum over: the true base; no hidden event, or the weak calls or all calls of one strand misread with
// any of three strengths, or a second real base in any of four shares; per molecule, a copying error. Mates and duplicates are one
// molecule. The order of the observations does not matter. Reads that may be foreign share one letter: that of this copy, or, as often as
// `divergence` says, another one.
Evidence judge(std::vector<Observation> calls, const Calibration& c);
// The same for many columns of one calibration. The calls are put in the order of their fragments.
class Judge {
public:
    explicit Judge(const Calibration& c);
    ~Judge();
    Evidence operator()(Observation* from, Observation* to) const;
private:
    struct Said;
    Evidence weigh(const Observation* from, const Observation* to) const;
    const uint64_t number_;                      // of this judge among all of the run
    const Calibration c_;
    const std::unique_ptr<const Said> said_;
};

// Learns weakSite, level and strandSite from columns of known base: one entry per read strand of a column,
// [from, to) its calls and `truth` the base that three good calls or more of the other strand agree on.
struct KnownStrand { uint8_t truth = 0; uint32_t good = 0; const Observation *from = nullptr, *to = nullptr; };   // good: calls behind `truth`; the calls stand elsewhere
void learnStrands(const std::vector<KnownStrand>& known, Calibration& c, int threads = 1);

// P(calls | written base wrong) / P(calls | written base right).
double oddsAgainst(const Evidence& e, int written);
bool bothReal(const Evidence& e);            // two real bases explain the column better than one
double misreadChance(const Evidence& e, int letter);     // the chance that no copy has this letter, all four bases equally likely before
inline bool contested(double odds) { return kWrongCost * odds > 1.0; }

// Share of wrong bases among contested columns with these odds, by expectation-maximisation; the prior is one
// column at the break-even share 1 / (kWrongCost + 1).
double learnShare(const std::vector<double>& odds);

enum class Action : uint8_t { Keep, Mask, Doubt, Mixed, Unseen };
struct Decision {
    Action action = Action::Keep;
    int best = -1;            // most probable base
    double wrong = 0;         // probability that the written base is wrong
    double bestWrong = 1;     // ... and that the most probable one is
    std::array<double, 4> chance{{0, 0, 0, 0}};      // of A, C, G and T, to be the letter of this place
};
// priorWrong: share of wrong bases among columns like this one.
Decision decide(const Evidence& e, int written, double priorWrong);

// TESSERACT_LETTER_TRUST (with TESSERACT_THIN_LETTERS): how much is it worth that a letter is written?
//
// The text was made of the same reads that are asked about it. A written letter that most calls show may simply be theirs; then it says
// nothing that they do not say themselves. But the text may also know more than the calls of one column: it is one walk, and where many
// reads lie it follows the right ones. Which of the two holds changes with the depth, and no fixed number of molecules divides them. So a
// written letter has one of three sources: it was known; it was taken from the calls that lie here, the more often the more of them show
// it; or it comes from elsewhere, any of the four. The shares of the three are learned from all columns with as many molecules, those of
// one real base and those of two each for themselves, and with them how strongly the text prefers the letter of more calls. That can be told
// from the calls alone, since the graph knows nothing of the qualities: a text that knows is right as often against the number of the
// calls as their qualities say, a text that counts is not. It cannot be told from letters that this judge has written itself: they follow
// the qualities. So it is learned on the text as the graph made it, and kept (holdTrust) for what is asked of the same text later.
constexpr size_t depthClass(size_t n) {       // two for each doubling: 1, -, 2, 3, 4-5, 6-7, 8-11, 12-15, ...
    size_t b = 0;
    while (n >> (b + 1)) ++b;
    return 2 * b + (n * n >> (2 * b + 1) ? 1 : 0);
}
struct Told {                 // of one column
    double own = 0;           // P(calls | the written letter is right), its share of the sum over the four letters
    std::array<uint32_t, 4> calls{{0, 0, 0, 0}};      // by letter
    uint32_t fragments = 0;
    uint8_t written = 0;
    bool two = false;         // two real bases explain it better: bothReal()
};
struct Trust {
    struct Share { double known = 0, here = 1, elsewhere = 0, columns = 0; };
    std::array<std::vector<Share>, 2> by;     // one real base, two; by depthClass()
    std::array<double, 2> favour{{1, 1}};     // a letter taken from the calls is the one of c calls in proportion to c^favour
    std::vector<uint64_t> chosen;             // around() the letters that writeBetter() has written, sorted: they were taken from the calls, and being written says nothing for them
    bool learned() const { return !by[0].empty(); }
    static uint64_t around(const std::string& text, size_t position);      // a number for the letter and the 15 on both sides, the same on either strand
    // For decide(): the chance that the written letter is wrong before the calls are heard. 3/4 where being written says nothing.
    double priorWrong(const Told& column) const;
};
// agreeing: by depthClass(), how many more columns there are in which all calls say what is written.
Trust learnTrust(const std::vector<Told>& columns, const std::vector<double>& agreeing = {});
void holdTrust(const Trust& t);               // for all that is asked from now on; one that has learned nothing: everyone learns his own

// With it: how often two genomes differ at a place. Calibration::second is the share among the deep columns. Where two or three molecules lie
// it can be many times larger, for there the text itself may be joined of the reads of both, and it is larger still on a contig that has a
// close relative in the sample. So it is learned by the number of molecules and by record: how often it is in columns of this depth, times
// how much more often on this record than on others. A record starts with one such place at the usual rate: it needs several to stand out.
struct Differing {
    struct Column { uint32_t record = 0, fragments = 0; double two = 0.5; };      // contradicted ones; P(calls | two bases) and P(calls | one) add up to 1
    std::vector<double> rate;                 // by depthClass()
    std::vector<double> factor;               // by record
    double share(size_t record, size_t fragments) const;
};
double unanimousRatio(size_t fragments);      // P(calls | two bases) / P(calls | one) where all molecules agree
// agreeing[r * classes + depthClass]: columns of record r in which all molecules agree, or which nobody had to ask; those of one molecule do not count.
Differing learnDiffering(const std::vector<Differing::Column>& contradicted, const std::vector<uint32_t>& agreeing, size_t classes, double usual);
Evidence withShare(Evidence e, double from, double to);      // what the calls say if two real bases are as frequent as `to`; they were judged with `from`

// Events of a learning count drawn towards a prior rate that weighs `weight` trials.
double shrink(double events, double trials, double prior, double weight);
// How often a letter of a single read is wrong in this sample: the mean of what is stated for each of them, and never more than the middle one, so
// that an odd letter does not lift it where they are few. One letter at 1 in kWrongCost counts with them: with none it is that.
double singleReadError(std::vector<double> wrong);

struct Site {                 // one row of base_certainty.tsv
    size_t record = 0, position = 0;   // counted from 0, in the table too
    char written = 'N', best = 'N';
    Action action = Action::Keep;
    double wrong = 0;
    uint32_t fragments = 0, forWritten = 0, forBest = 0;
    uint32_t agree = 0;       // molecules that show `best`
    bool firm = false;        // ... one of them with a call that is no weak one (Calibration::weak): bad calls of one strand agree with each other. False too where
                              // reads that were set aside speak against the letter
    bool replaced = false;    // TESSERACT_LONE_JUDGED: the letter stood on one molecule at most, and `best` is as sure as other letters: it is written instead, small
                              // while one molecule alone shows it
    bool contradicted = false;                          // ... asked by that rule, and the calls that contradict the letter by what their reads are (Observation::place)
    std::array<uint8_t, 4> others{{0, 0, 0, 0}};
    bool kept = false;        // with `closed`: not two molecules agreed, but what the solver had guessed is as sure as other letters by the reads that lie there
    bool closed = false;      // TESSERACT_LAYER_AGREED: nobody knew the letter of a join until two molecules agreed on it. It stands (Action::Keep), the table names it
    double bestWrong = 1;     // TESSERACT_BEST_LETTER, of an uncertain letter: the probability that `best` is wrong
    double misread = 1, bestMisread = 1;     // ... that `written`, or `best`, is no real letter of any copy (few molecules only)
    bool settled = false;     // ... and it is contradicted, but as sure as the letters that one read shows and none contradicts
    bool bothReal = false;    // ... settled because two copies differ here, not because it is known which one this is
    bool placeholder = false; // no letter is known here: `written` only holds the place, and is shown as a letter only where the reads show that one
    bool oneMolecule = false; // written by the second layer because one molecule shows it and none contradicts: a letter in capitals where letters are not made
                              // small, a small one where they are, and never N for this. The table names it as doubtful
    std::array<float, 4> chance{{0, 0, 0, 0}};       // Decision::chance; all 0: nobody judged the four
    bool single = false;      // no doubt of the judge: marked only because one molecule alone shows it and such letters are made small
    bool again = false;       // TESSERACT_SECOND_LOOK: another letter than the first judgement gave, by lookAgain()
    char weak = 0;            // ... and a letter that a step writes small whatever the judge says ("bridge" in the table): 'b', one read alone holds the join it
                              // stands in, or that read contradicts it
    char otherGenome = 0;     // TESSERACT_STRAIN_PHASE: two close genomes differ here and this is the letter of the other one (N: none can be named);
                              // `wrong` is the chance that the two are the other way round, 1 if it is not known
    char gene = 0;            // TESSERACT_GENE_WITNESS (gene_witness.h): a gene decided between the letters of two reads, against the slightly better one. 's': that
                              // read's letter ends a gene in its middle; 'c': by the codons that genes use. `chance` holds both together
                              // 'n': TESSERACT_GENE_VETO (gene_veto.h): the letter would end a gene in its middle and is likelier wrong than right: N where it would be small
    char byReads = 'N';       // ... the letter that the reads alone would have given
    float readOdds = 1, geneOdds = 1;        // ... its odds against the other one by the reads, and those of the other one by the gene; with 'n' for the letter and against it
};

struct Stats {
    int mode = 0;
    size_t pairs = 0, placed = 0, rescued = 0, ambiguous = 0, columns = 0, judged = 0, unseen = 0, noLetter = 0;      // noLetter: of the unseen ones, where every read holds N
    size_t masked = 0, doubtful = 0, mixed = 0, foreign = 0;   // foreign: the mixed ones that exceed the depth of their record
    double lone = 0;          // TESSERACT_BEST_LETTER: how often a letter is wrong that one read shows and none contradicts, the mean of this sample
    size_t settled = 0, bothReal = 0;       // letters that are contradicted and still no worse than that; those of them where two are real
    Origin origin;
    double learned = 0;       // calls behind error[]
    int insertLow = 0, insertHigh = 0;
    Calibration calibration;
    Trust trust;              // TESSERACT_LETTER_TRUST: what this judgement went by; learned here unless one was held
    std::vector<double> differing;            // ... and Differing::rate
    size_t contestedColumns = 0;
    double contestedWrong = 0;
    size_t loneColumns = 0;   // TESSERACT_LONE_JUDGED: letters that one molecule at most shows and another one contradicts, and the share of them that is wrong
    double loneWrong = 0;
    size_t replaced = 0;      // Site::replaced
    double expectedWrong = 0; // wrong bases expected among the contested ones that stay
    double seconds = 0;
    std::string idle;         // why nothing was judged
};

// The reads of a block of one file, packed without loss: two bits for a letter and a list of those that are not A, C, G or T; for a quality
// as many bits as the block has different ones ask for, two where the machine gave four values, six for forty.
class PackedReads {
public:
    PackedReads() = default;
    // text: the letters and a line end, the qualities and a line end, of each read. Lower case comes back as upper case.
    PackedReads(const std::string& text, const std::vector<uint32_t>& lengths);
    size_t bytes() const { return sizeof(*this) + words_.capacity() * sizeof(uint64_t) + lengths_.capacity() * sizeof(uint32_t) + other_.capacity() * sizeof(other_[0]); }
    // Writes out the reads from the first one on: next(text) gives n and puts n letters, a line end and n qualities into `text`.
    class Reader {
    public:
        explicit Reader(const PackedReads& of) : of_(&of), quality_(of.letterWords_ * 64) {}
        size_t next(std::string& text);
    private:
        const PackedReads* of_;
        size_t read_ = 0, letter_ = 0, other_ = 0, quality_;       // what comes next; quality_ in bits
    };
private:
    std::vector<uint64_t> words_;                 // all letters, then all qualities
    std::vector<uint32_t> lengths_;               // one if all reads are of the same length
    std::vector<std::pair<uint32_t, char>> other_;
    std::string values_;                          // the qualities that occur
    size_t letterWords_ = 0;
    int bits_ = 0;
};

// The letters (capitals, whatever the file has) and qualities of a pair of read files, unpacked once and kept: a gz file is unpacked by one thread, and the steps on the
// finished records go through all reads some ten times.
class HeldPairs {
public:
    static constexpr size_t kBlock = 2048;        // pairs that are taken together
    // Null when the files need more than `most` bytes or are not plain: four lines to a record, as many qualities as letters, as many
    // reads in one file as in the other. A step then reads the files itself.
    static std::shared_ptr<const HeldPairs> read(const std::string& r1, const std::string& r2, size_t most);
    size_t pairs() const { return pairs_; }
    size_t bytes() const { size_t n = 0; for (const auto& v : blocks_) for (const PackedReads& b : v) n += b.bytes(); return n; }
    // Calls take(mate, text, n) for the first `count` pairs of a block, in their order: n letters, a line end, n qualities.
    template <class Take> void each(size_t block, size_t count, const Take& take) const {
        PackedReads::Reader from[2] = {PackedReads::Reader(blocks_[0][block]), PackedReads::Reader(blocks_[1][block])};
        std::string text;
        for (size_t i = 0; i < count; ++i) for (size_t m = 0; m < 2; ++m) { const size_t n = from[m].next(text); take(m, text.data(), n); }
    }
private:
    std::vector<PackedReads> blocks_[2];          // of the first and of the second reads
    size_t pairs_ = 0;
};

struct Library { std::string r1, r2; bool interleaved = false; std::shared_ptr<const HeldPairs> held = nullptr; };   // r2 empty: single reads, unless interleaved
// Holds what can be held of these libraries in `room` bytes.
void hold(std::vector<Library>& libraries, size_t room = SIZE_MAX);

// ---- the read files and the places of a read on the records; thin_places.cpp reads the library the same way ----
struct Read { std::string seq, qual; };   // qual empty: no qualities
// What every call of a read is worth to `c`: the index of c.error[] and the quality of an Observation. Not always the quality in the file,
// so whoever asks a calibration about a read asks here.
void worths(const Read& read, const Calibration& c, std::vector<uint8_t>& out);
struct Place {
    uint32_t record = UINT32_MAX;
    int32_t start = 0;            // record position of the read's first base along the record
    uint16_t lo = 0, hi = 0;      // the part of the read that belongs here, along the record
    int32_t score = 0;
    uint8_t reverse = 0;
    bool placed() const { return record != UINT32_MAX; }
};
class Placer {
public:
    static constexpr int kWord = 21;     // letters in a row that a read has to share with a record to be laid there
    static constexpr int kSure = 4;      // what a letter that differs costs, in letters that agree: with fewer behind it, up to the end of the read, the read is cut before it
    // The words by which places() looks for a read, each as the smaller one of its two strands. A read of which no word stands on a record is not laid there.
    static void words(const Read& read, std::vector<uint64_t>& out);
    explicit Placer(const std::vector<std::string>& records, int threads = 1);   // refers to `records`, which must outlive it
    ~Placer();
    // All places of a read within one full disagreement of its best one, best first.
    void places(const Read& read, std::vector<Place>& out) const;
    const void* index() const;    // for run()
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
// Calls fn(pair, first, second, worker) for every pair, on several threads; the second read is empty for single
// reads. `most` pairs at most (0 = all). False when a file cannot be read.
bool eachPair(const std::vector<Library>& libraries, int threads, size_t most,
              const std::function<void(size_t, const Read&, const Read&, int)>& fn);

int mode();                   // 0 = off, 1 = act, 2 = audit (log only)
// Of a site that was asked as a guessed one: two molecules or more bear out `best`, and it is no more doubtful than the letters that stand
// everywhere else in the contigs.
bool agreed(const Site& s);
void closeSite(Site& s, const Site& now);     // ... and so `s` is known: the letter, its reads and its chance are those of `now`
// Judges every base of `records` (N and lower case are left alone). Sites are ordered by record and position.
// `wrong` (TESSERACT_THIN_LETTERS only, may be null): the probability that the written base is wrong, for every column
// that is not confirmed by four calls from both strands; 0 for those; -1 where no read is placed.
// `better` (may be null; TESSERACT_BEST_LETTER only) takes the sites where the reads show another letter that may stand: bestWrong is
// no more than `lone`. Without it they are masked like all others that the reads contradict.
// `placer`, if the caller has one of the same records, spares the making of another.
// `guessed` (may be null): of these sites the placeholders and those whose best is 'N' are letters that somebody chose without knowing them. Being written is
// no evidence for such a letter, however many reads lie over it: before the reads speak all four are equally likely, and what they leave
// in doubt is masked. All other columns are judged as without it. `tellAll`: every guessed place is asked and has its site, also where the reads bear
// out the guess (Action::Keep), and a guess counts for no read and against none: without it a read over two unknown letters contradicts the one and is
// not heard at the other.
// heldPlaces(): the placeholders among these sites, as such a list.
std::vector<Site> heldPlaces(const std::vector<Site>& sites);
Stats run(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode,
          std::vector<Site>& sites, std::vector<std::vector<float>>* wrong = nullptr, const Placer* placer = nullptr, std::vector<Site>* better = nullptr,
          const std::vector<Site>* guessed = nullptr, bool tellAll = false);
// Only what the letters of this library are worth: the calibration that run() would learn from these records.
Calibration learn(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads);
void logStats(const Stats& s);
// Bytes that run() may use for the calls it holds at a time (0: as it sees fit). Where they are more, the reads are gone through several times;
// nothing else depends on it.
void holdCalls(size_t bytes);

// TESSERACT_LONE_JUDGED (without TESSERACT_THIN_LETTERS): a letter that one molecule shows, and that another one contradicts.
//
// A read that contradicts the text at two places or more is not heard against it: it may be of another copy. But where one molecule made
// the text, its second wrong letter silences every read that knows better, and both stand as capitals. So at a letter that one molecule at
// most shows all reads are heard that belong there: their mates lie as far off as mates do, or they contradict no letter that several
// molecules show; those that fail both are left out. That the letter is written is worth what all such letters of the sample teach (Stats::loneWrong).
// The best letter is written if it is as sure as any other one (wrong once in kWrongCost at most), small while one molecule alone shows
// it and a capital from two on ("corrected" in the table); if none is that sure the place is N. Doubles, and the two reads of a pair, are one molecule.

// TESSERACT_BEST_LETTER (with TESSERACT_THIN_LETTERS): where reads contradict each other, the better one is heard.
//
// Where two reads meet and one of them is misread, the graph holds two arms of one read each and knows nothing of their qualities: which
// one is written is chance. The reads as sequenced do tell: one call is wrong once in 30, the other once in 5,000. The letter of the
// better call is then as sure as one that a single read shows and none contradicts. How sure that is, the sample says (Stats::lone), and
// letters like that are written (small ones, with TESSERACT_SMALL_LETTERS=1). So the bar for a contradicted letter is that of an
// uncontradicted one: a letter that meets it is written, in place of the other one if need be, and all that miss it stay N.
// The same bar holds where two strains meet, one read each, and both letters are real: N says that a letter may be misread, not that
// two genomes differ. The written letter then stands as a small one, and the table says "mixed".
// Nothing is made up: a read shows every letter that is written. Lengths stay.
// A letter once written is not changed again; the reads are asked until no letter changes, since a read that differs from misread letters
// around it is believed only when they are gone. Returns the number of letters written.
bool bestLetter();
// `last` (may be null) receives the judgement of the records as they are left, what run() would say of them: it was made to see that nothing
// is left to write. `wrongToo`: with Judgement::wrong.
struct Judgement { bool made = false; Stats stats; std::vector<Site> sites; std::vector<std::vector<float>> wrong; };
size_t writeBetter(std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, Judgement* last = nullptr, bool wrongToo = false);

// TESSERACT_SECOND_LOOK (on for isolates; with TESSERACT_SMALL_LETTERS=2): the small letters are asked once more, on the text as it is shown.
//
// Where the text is thin its first letter is that of the read which made it, and a good read that differs from it at two misread letters is set
// aside at both: it seems to be of another place. The small letters are chosen one by one after that, and nobody asked again when they stood. So
// all reads are laid once more, on the finished text with its small letters. Every read is heard then, and what a call is worth goes by its quality,
// by the calls beside it and by what else the read contradicts, as TESSERACT_BEST_LETTER weighs it. That a letter is written says nothing for it: it
// was taken from the same reads. Of two letters that are both in doubt the likelier one is shown, whatever the odds, for either error is one
// small letter; there is no limit to set. A place that was N gets the letter that a read shows there now. Letters in capitals stay, and so
// does a letter where two copies or two genomes differ. The table names what was changed ("second_look").
// Not with TESSERACT_BEST_LETTER: writeBetter() asks the same question until nothing changes. On a simulated mixture a further look at the disputed
// letters, and at a quarter of those that one read shows, set 585 right and spoiled 554, 237 of these with the letter of another genome.
// `weak`: letters that a step will write small for another reason; they get sites, are asked like all others, and stay small. `stretches`: where such
// letters may still come (contig ends, whose tips are known when the contigs are written): at() says what the reads show there, for their rows.
struct WeakLetter { size_t record = 0, position = 0; char why = 'b'; };      // Site::weak
struct Stretch { size_t record = 0, from = 0, to = 0; };
struct Witness { float wrong = 0.75f; uint16_t fragments = 0, forWritten = 0, forBest = 0; uint8_t best = 0; };      // as in Site, of the letter in the records
struct SecondLook {
    size_t small = 0, open = 0, changed = 0, filled = 0, two = 0;      // asked: small letters, and N; two: left, for both letters are real
    size_t weak = 0, weakChanged = 0;                                  // of `small` and of `changed`: those of `weak`
    Stats stats;
    std::vector<Stretch> stretches;            // sorted, none touches the next
    std::vector<size_t> first;
    std::vector<Witness> seen;
    const Witness* at(size_t record, size_t position) const;           // null: not asked
};
SecondLook lookAgain(std::vector<Site>& sites, const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads,
                     const std::vector<WeakLetter>& weak = {}, std::vector<Stretch> stretches = {});
// Rows for the small letters of `text` that have none in rows[own..], "weak_end": no read vouches for the end of the contig, or for a tip in a join. `from`:
// where the text begins in the record; `ahead`: letters that the contig has before the text.
size_t weakEndRows(const std::string& text, const std::string& name, const std::vector<std::string>& records, const SecondLook& look, size_t record, size_t from, std::vector<std::string>& rows, size_t own, size_t ahead = 0);
void logSecondLook(const SecondLook& n);

// For a step that comes behind the last look at the letters (TESSERACT_SMALL_LETTERS=2): what the contigs will show, by the sites alone.
// shownText(): the records with these letters, in capitals, N where a place is open. uncertainLetters(): those that will be small, in the order of the
// records, with the chance that the shown letter is wrong. leaveOpen(): the place is written as N, and its row says so ("masked").
struct Uncertain { size_t site = 0, record = 0, position = 0; char letter = 'N'; double wrong = 1; uint32_t fragments = 0; };      // sites[site]
char shownLetter(const Site& s, bool* small = nullptr);
std::vector<Uncertain> uncertainLetters(const std::vector<Site>& sites);
std::vector<std::string> shownText(const std::vector<Site>& sites, const std::vector<std::string>& records);
void leaveOpen(Site& s);

// The same base in a text cut out of `record` (or trimmed, rotated or turned since): at `from` when the text
// starts there, else where its 63 bases of context, which the record must hold once only, occur exactly once on
// either strand. npos = not found.
size_t locate(const std::string& text, const std::string& record, size_t position, size_t from);

// A letter that one molecule shows and none contradicts. Too little for a certain base, but not a doubt between two.
inline bool lone(const Site& s) { return !s.otherGenome && s.action == Action::Mask && s.fragments == 1 && s.forWritten > 0 && s.best == s.written; }
// The mark of a letter says how it is shown, and with --meta a letter that one molecule alone shows is small however good its read is. A step that
// rests on the text asks for the chance instead: sure() is a letter marked for that alone, which the judge finds wrong at most once in kWrongCost,
// as often as any other one may be; inDoubt() are the other marked ones. Where letters are not made small no marked letter is sure.
inline bool sure(const Site& s) {
    return s.single && !s.placeholder && !s.otherGenome && !s.bothReal && s.forWritten > 0 && s.best == s.written && kWrongCost * s.wrong <= 1.0;
}
// One molecule shows it and none contradicts, however poor its read is.
inline bool borne(const Site& s) {
    return (s.action == Action::Mask || s.action == Action::Doubt) && !s.placeholder && !s.otherGenome && !s.bothReal && s.fragments == 1 && s.forWritten > 0 && s.best == s.written;
}
inline bool inDoubt(const Site& s) { return (s.action == Action::Mask || s.action == Action::Doubt || s.action == Action::Unseen) && !sure(s); }
// How an uncertain letter is written (TESSERACT_SMALL_LETTERS, option --uncertain-letters). Whatever the choice, no letter is made up
// here: the small one is the letter the assembly held at this place, and base_certainty.tsv lists it with its reads and its doubt.
//   0  N, always (isolates with --mode conservative)
//   1  a lone letter in lower case, N where reads contradict each other or two versions are equally good
//   2  every uncertain place gets its most probable letter in lower case (likeliest()), N only where nothing speaks for one (isolates and --meta), or where a gene speaks against it (gene_veto.h, isolates)
// Where no letter is known at all every setting writes N.
int smallLetters();
// applyMask() for the steps that rest on the text, which know N and capitals only. Both are N where a letter is inDoubt(), but for the solver of
// ends all letters stand that are borne(): it weighs how often such a letter is wrong itself, and a tip that a single read holds would have an N
// in every sixth place. Where letters are not made small both are the same as 0.
constexpr int kForSteps = -1, kForEnds = -2;
// The letter with the best chance at an uncertain place; N if there is none. Where two letters are real, those of two copies or of two genomes, the
// written one stands: the text follows one of the two along the contig, and that is more than the calls of one place say. A letter that no read shows is
// the one the graph held.
char likeliest(const Site& s);
void turn(Site& s);           // to the other strand: letters and chances

// Two close genomes differ at a place of a contig, both letters are real, and it is not proven which of the two this contig is (Site::otherGenome).
struct GenomeLetter { size_t record = 0, position = 0; char written = 'N', best = 'N', other = 'N'; double wrong = 1; uint32_t reads = 0, otherReads = 0; };
// Puts them into `sites` (sorted by record and position, as they stay), so that all files show them alike. The letter stands where it is wrong at
// most as often as `sure`, is small up to `small`, and N beyond. Where the judge has a row too, the more cautious of the two decides how the letter is shown.
struct GenomeLetters { size_t capital = 0, low = 0, open = 0; };
GenomeLetters addGenomeLetters(std::vector<Site>& sites, const std::vector<GenomeLetter>& letters, double sure, double small);

// Writes N at the masked sites of `text`, a piece of records[record] that began at `from`. `rows` (may be
// null) receives one table row per masked, doubtful or unseen site found in the text. Returns the number of N.
// `small`: see smallLetters(), or kForSteps and kForEnds. Rows of small letters say "lone", "weighed" where the reads contradict each other and one is clearly better (Site::settled), or "guess" where the letter is contested (with `small` 2 "written" is then the letter that stands, likeliest(), and may differ from that of the records); with TESSERACT_BEST_LETTER "mixed" names a letter that stands while the reads show two real ones; `lowered` (may be null) is
// raised by their number (a site with Site::otherGenome gives a row "strain" however it is shown, with that letter as one more field at its end). The chance in a
// row is always that of the written letter being wrong: "gene_stop", "gene_codon" and "breaks_gene" (Site::gene) have both odds as one more field. Beyond one half the most probable letter is another one. `before`: letters the file shows before the text; the rows count them.
size_t applyMask(std::string& text, const std::string& name, const std::vector<std::string>& records,
                 const std::vector<Site>& sites, size_t record, size_t from, std::vector<std::string>* rows,
                 int small = 0, size_t* lowered = nullptr, size_t before = 0);
const char* tableHeader();

}  // namespace certainty
}  // namespace ts
