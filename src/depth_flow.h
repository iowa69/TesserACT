// Depth flow (TESSERACT_DEPTH_FLOW): is this library so thin that a word must not be asked to stand in two reads?
//
// A word seen once is mostly an error where a genome is covered deeply, and mostly the genome where it is not. Nothing here is a depth
// limit. Everything is weighed in open ends, from the counts and the reads of this library, before they are corrected:
//   healed   A floor of c reads breaks the sequence where a count falls from c to c - 1, that is where one of the c reads over a word
//            ends; this happens to a read once in its L - k + 1 words. So a floor of c breaks it c * N(c) / (L - k + 1) times, N(c) the
//            genome's words seen c times. They are told from the errors by the shape of the counts: a negative binomial fitted
//            from behind the valley to 1.6 modes. A floor of one heals the difference between two and one, but no more than the
//            places that the reads show: a read goes from a word that several reads hold, over words that none but it holds, to such
//            a word again, and neither of the two has another neighbour of that kind (beside an error or a glued point the sequence
//            goes on). On both sides the depth comes back to that of the genome, over the valley of the counts, within the length of
//            a read: a trace of other DNA is thin all along.
//   letters  bases at these places that no word of several reads holds, times the rate at which this library's reads are wrong. Calls
//            of a class that is wrong more than once in kWrongCost + 1 become N (base_certainty.h) and cost nothing here.
//   glued    molecules made of two pieces (reads whose words break off on both sides of one point although several reads go on),
//            times the chance that no other molecule stands where such a piece is glued on. Each of them is a wrong join.
// A wrong letter and a wrong join cost kWrongCost open ends. The flow starts when it saves at least one open end more than it costs.
#pragma once

#include <cstdint>
#include <vector>

#include "counter.h"
#include "seqio.h"
#include "weak_kmer.h"

namespace ts {
namespace depthflow {

struct Fit {                      // the genome's words among the counts
    bool usable = false;
    double mean = 0, spread = 0;  // reads per word: negative binomial
    double places = 0;            // words of the genome, those not seen at all included
    double once = 0, twice = 0;   // N(1), N(2)
    uint32_t valley = 0;          // words of more reads than this are the genome's
};
Fit fit(const std::vector<uint64_t>& histogram);
double negativeBinomial(double count, double mean, double spread);

// Reads whose words of k bases stand in several reads, then in none but this one over fewer words than one wrong base makes, then in
// several again: two pieces glued together, or bases left out. `solid` holds the words of two reads and more.
double gluedReads(const SequenceStore& reads, const KmerTable& solid, int k, int threads);

// Places that a single read, and no other, carries from one solid word to the next: the breaks of a floor of two that a floor of one heals.
// `bases`: what these reads would write there that stands in no solid word.
struct Bridges { double places = -1, bases = 0; };      // places -1 = not asked
Bridges bridgedPlaces(const SequenceStore& reads, const KmerTable& solid, int k, uint32_t valley, int threads);

struct Forecast {
    Fit words;
    Bridges bridged;
    double breaksTwo = 0, breaksOne = 0;   // of a floor of two reads, of one
    double single = 0;                     // bases that one molecule shows; with `bridged`, those at the places that are healed
    double letters = 0, open = 0;          // of them wrong as written; written as N
    double glued = 0, gluedReads = 0;      // glued molecules that nothing contradicts; all of them
    double worth = 0;                      // open ends saved, all costs taken off
    bool start = false;
};
Forecast forecast(const std::vector<uint64_t>& histogram, const SequenceStore& reads, const KmerTable& solid, int k, const weakk::ErrorRates& rates, int threads);
// The arithmetic alone: `glued` = gluedReads(), `bridged` = bridgedPlaces().
Forecast weigh(const Fit& words, double readLength, int k, const weakk::ErrorRates& rates, double glued, const Bridges& bridged = {});
void log(const Forecast& f, long long mode, int onceWords);

}  // namespace depthflow
}  // namespace ts
