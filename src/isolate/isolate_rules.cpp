// The rules of tesseract, the program for one genome (rules.h). A metagenome has a table of its own, src/meta/meta_rules.cpp: a rule that is new or
// changed here does not reach it. tests/test_rules.cpp asks that it says something there, too: on, or off.
#include "rules.h"

#include <cstring>

namespace ts { namespace rules {

namespace {
const Rule kIsolate[] = {
    {"TESSERACT_BASE_CERTAINTY", "1"},
    {"TESSERACT_BRIDGE_ALL_READS", "1"},     // how many reads have many errors is a number of all reads, not of those near an end
    {"TESSERACT_CHAIN_RIVAL", "1"},
    {"TESSERACT_CIRCLE_LR", "1"},
    {"TESSERACT_COPY_BASES", "1"},
    {"TESSERACT_CORE_WIRING", "1"},
    {"TESSERACT_CROSSED_JOINS", "1"},       // five genomes thinned to depth 8, 3846 joins: of 14 with a wrong length 1 set right and 4 opened, 2 right ones opened (one molecule against one)
    {"TESSERACT_DEEP_PASS", "1"},
    {"TESSERACT_DEEP_THIN_PATH", "1"},       // the guard against a thin third path through a split core must not stop at 18,000 templates a pair
    {"TESSERACT_DEEP_VISIBLE", "1"},
    {"TESSERACT_DROPOUT_SINGLE", "1"},
    {"TESSERACT_END_SOLVER", "1"},
    {"TESSERACT_ERROR_ISLANDS", "1"},        // loose pieces of the graph that are misreadings of a contig leave it before anything is joined; met in the small mixture, never in an isolate so far
    {"TESSERACT_EVIDENCE", "1"},             // the ends that the graph leaves open are asked with pairs, overlaps and depths at once: a simulated metagenome 1,609 joins right and 5 wrong, five isolates thinned and at full depth 105 right, none wrong
    {"TESSERACT_EVIDENCE_PRICE", "5"},       // what a wrong one costs, the same as LAYER_BAR: from 50 to 5 five isolates thinned to depth 8 get 73 right joins and links more and 2 that are not; --meta has a row of its own
    {"TESSERACT_GAPFILL_COPY", "1"},
    {"TESSERACT_GAPFILL_THREAD_WORD", "1"},
    {"TESSERACT_GAP_POSTERIOR", "1"},
    {"TESSERACT_GENE_VETO", "1"},            // a small letter that would end a gene in its middle, and is likelier wrong than right, is N. Finished runs at depth 8: 60 N in five isolates, 54 of the letters wrong. Acts only beside SMALL_LETTERS 2
    {"TESSERACT_JOIN_LETTERS", "1"},         // letters that a join leaves open are asked of the reads over the joined text: five isolates 59 N -> 18
    {"TESSERACT_LABEL_READS_ONLY", "0"},
    {"TESSERACT_LADDER_LEARN", "1"},
    {"TESSERACT_LAST_JOINS", "1"},
    {"TESSERACT_LAST_LINKS", "1"},           // two contigs that a gap of a scaffold ties are asked once more, on their grown ends. Five isolates: 5 of 41 closed, thinned to depth 8 121 of 3,112; all at the right place and distance, at 3 to 1 as well
    {"TESSERACT_LAYER_AGREED", "0"},         // an N that a join leaves, asked of all reads on the joined text and written where two molecules agree: 31 wrong letters over five isolates thinned to depth 8. 0 until a run is clean letter by letter
    {"TESSERACT_LAYER_ALL_READS", "1"},      // how often a run of one letter is miscounted is a number of all reads; thin places close: with LAYER_FOREIGN and STRAIN_PHASE three isolates 58 -> 55 contigs, 105 -> 98, 68 -> 64
    {"TESSERACT_LAYER_BAR", "5"},            // what a wrong join costs in open ends (chosen for 1.9.3). Five isolates thinned to depth 8: 1,725 right joins more than before, 10 wrong ones; from 20 to 5 it is 216 and 5, all in the distance. Full depth: 9 more, none wrong
    {"TESSERACT_LAYER_CONFIRM", "1"},        // what the trial names needs of the others only that one holds it for more likely right than wrong, at a sure distance
    {"TESSERACT_LAYER_DOUBT_ONCE", "1"},     // that the evidence is false altogether is one doubt of a pair, not one of each end
    {"TESSERACT_LAYER_END_PIECES", "1"},     // a contig end takes a short piece of the graph with it when a proven join leads into the piece and none out of it: 176 joins in five isolates thinned to depth 8, none wrong; nothing at full depth
    {"TESSERACT_LAYER_FOREIGN", "1"},        // adapter behind a molecule is no contradiction: 1, 2 and 5 such reads stood against right joins in three isolates
    {"TESSERACT_LAYER_GAP_MATES", "1"},      // reads that stand nowhere are laid behind the end that their mate looks out of: 346 joins more in three thinned genomes, 343 of them exact
    {"TESSERACT_LAYER_GROW", "1"},           // an end grows by the letters that a molecule shows behind it: 60 ends by 1,590 letters, 59 of them right to the last one
    {"TESSERACT_LAYER_LAW_GAP", "1"},        // a distance is judged by the law it was learned by, also where letters are given up at the ends
    {"TESSERACT_LAYER_OUTVOTED", "1"},       // a pair that only the trial leaves open, while both other solvers name it: five isolates thinned to depth 8, 159 joins more, all right; full depth unchanged. Marked rule=outvoted in p2_edits.tsv
    {"TESSERACT_LAYER_TRIM_BOTH", "1"},      // an overlap is the same evidence whichever contig gives up its letters
    {"TESSERACT_LEAN", "0"},                 // one genome goes the way that was measured on many isolates (memory_plan.h)
    {"TESSERACT_LONE_JUDGED", "1"},          // a letter of one molecule that others contradict is judged with them: five isolates thinned to depth 8, on finished contigs, 1,214 wrong capitals -> 58
    {"TESSERACT_LOOP_RIVAL", "0"},
    {"TESSERACT_MOSAIC", "1"},
    {"TESSERACT_MOSAIC_MIRROR", "1"},        // a contig and its other strand get the same answer
    {"TESSERACT_MOSAIC_RIM", "1"},           // how often a pair ties strangers is learned from contigs of middle length, too, not set to one half
    {"TESSERACT_ODDS_RIVAL_SUM", "1"},       // the rivals of a join are added up: a difference of two numbers was 0 above 1e16
    {"TESSERACT_ONE_PLACE", "1"},
    {"TESSERACT_OWN_LOOP", "1"},             // a repeat with a loop of its own is not joined as if it stood once
    {"TESSERACT_POLISH_LOCUS", "1"},
    {"TESSERACT_REPEAT_JOINT", "1"},
    {"TESSERACT_REPLICON_TRUE_DEPTH", "0"},
    {"TESSERACT_RING_PROOF", "1"},
    {"TESSERACT_RING_PROOF_ROUTES", "1"},    // a circle closed through several segments has to prove itself like every other
    {"TESSERACT_RING_TIED", "1"},            // a circle with a place that no pair ties, while pairs of another text leave there, is written linear
    {"TESSERACT_ROUTE_SOLVER", "1"},
    {"TESSERACT_SCAFFOLD_ODDS", "1"},
    {"TESSERACT_SECOND_COPY", "1"},          // the genes of an isolate are counted once: a second strain's thin copy of what other contigs hold goes to second_copies.fasta, what only it has stays
    {"TESSERACT_SECOND_LAYER", "1"},
    {"TESSERACT_SECOND_LOOK", "1"},          // the small letters are asked once more on the finished text. Finished runs at depth 8: 914 letters set right and 207 spoiled in the three isolates it was made with, 111 and 44 in two others. Acts only beside SMALL_LETTERS 2
    {"TESSERACT_SHORT_ERRORS", "1"},         // short pieces that are misreadings of a contig are left out: 2, 33 and 38 in three isolates, no true word lost
    {"TESSERACT_SHORT_PIECES", "1"},
    {"TESSERACT_SINGLE_GUARD", "1"},
    {"TESSERACT_SMALL_LETTERS", "2"},        // every uncertain place gets its most probable letter, in lower case, and N is left where nothing speaks for one (for isolates since 1.9.3; with --meta before). The evidence stage then reads the letters of one read behind an end, too: one isolate at depth 8: 211 joins and 201 links, with N 178 and 220, wrong joins 7 and 7; another at full depth: no difference
    {"TESSERACT_STRAIN_PHASE", "1"},         // two close genomes are followed through all their shared pieces together, by pairs and depth, not decided at each piece alone
    {"TESSERACT_STRAIN_THROUGH", "0"},       // ... and only where the reads of every arm go on into the shared piece. Off: two strains drawn from one isolate 194 -> 73 wrong stretches of 400 letters, but another isolate lost two true repeats of a plasmid (0 of 13 templates where both copies hold the piece): how far these numbers scatter has to be learned first. Not measured on a metagenome
    {"TESSERACT_TANDEM_CERT", "1"},
    {"TESSERACT_TANDEM_CONTRARY", "1"},
    {"TESSERACT_TANDEM_COUNT", "1"},
    {"TESSERACT_THIN_ORGANISM", "1"},
    {"TESSERACT_TIPS", "1"},
    {"TESSERACT_TIP_OVERLAP", "1"},
    {"TESSERACT_WEAK_KMER", "1"},
    {"TESSERACT_WIRING_ODD_WINDOWS", "1"},   // one window in a thousand must not decide how sure the templates of a library are: by squares the spread jumps from round to round (one isolate: 20, 4.8, 2.4, 20, 3.5; another: 6 to 12) and with it the verdict on a core. Whole runs: one isolate 73 -> 67 contigs, four right joins back; another 81 -> 82, one right join lost; four others the same; no wrong join. Three more: the same graph
};

// Thin places: where few reads or a single one show the sequence. They occur in every genome, whatever its depth, and in
// every kind of sample. A word read once can be true, so every word stays (ONCE_WORDS, up to the longest k) and the letters
// are judged instead, each at its place, by what this library shows of its own errors. On trial here (TESSERACT_RULES=thin),
// in force for every metagenome.
const Rule kThin[] = {
    {"TESSERACT_JUDGED_MASK", "1"},
    {"TESSERACT_LAST_WITNESS", "1"},
    {"TESSERACT_ONCE_WORDS", "127"},
    {"TESSERACT_PEAK_VALLEY", "1"},
    {"TESSERACT_SHARED_ERRORS", "1"},
    {"TESSERACT_THIN_LETTERS", "1"},
    {"TESSERACT_THIN_PLACES", "1"},
};

// --mode conservative and --mode bold: how far a contig may go. A row is {"TESSERACT_FLAG", "value"} and stands above the empty one, which ends the table.
// What a table sets here goes before what the tables above set. A flag that the runner `tesseract` sets by itself would count as set by hand:
// tests/check_runner.sh looks for those.
const Rule kConservative[] = {
    {"TESSERACT_EVIDENCE", "0"},         // no join on one or two pairs and a short overlap
    {"TESSERACT_JOIN_LETTERS", "0"},     // a letter in a join that a few reads show stays N: five isolates 18 N -> 59
    {"TESSERACT_LAYER_AGREED", "0"},     // as JOIN_LETTERS
    {"TESSERACT_LAYER_BAR", "100"},      // second layer: five isolates thinned to depth 8, 614 right joins fewer than at 5 to 1, and 6 wrong ones
    {"TESSERACT_LAYER_END_PIECES", "0"}, // no short piece goes with an end
    {"TESSERACT_LAYER_GAP_MATES", "0"},  // no join by reads that stand nowhere themselves
    {"TESSERACT_LAYER_GROW", "0"},       // no end grows by the letters of one molecule
    {"TESSERACT_LAYER_OUTVOTED", "0"},   // no join that one of the three solvers leaves open for a second neighbour
    {"TESSERACT_SMALL_LETTERS", "0"},    // a letter that the reads do not prove is N; with --uncertain-letters lower it is small here too
    {nullptr, nullptr},
};
const Rule kBold[] = {
    {"TESSERACT_STRAIN_BAR", "20"},      // where the sample holds two close genomes. Places beside those at 100, in the graph of the 1 GB metagenome: 299 right and 10 wrong; at 5: 583 and 41
    {"TESSERACT_LAYER_BAR", "3"},        // second layer: a join is made when it is wrong less than once in 4. Five isolates thinned to depth 8: 48 joins more than at 5 to 1, 47 right, 1 of a wrong length
    {"TESSERACT_EVIDENCE_PRICE", "3"},   // the same for the joins of TESSERACT_EVIDENCE
    {nullptr, nullptr},
};
}  // namespace

const Rule* table(std::size_t& count) {
    count = sizeof(kIsolate) / sizeof(kIsolate[0]);
    return kIsolate;
}

const Rule* thinTable(std::size_t& count) {
    count = sizeof(kThin) / sizeof(kThin[0]);
    return kThin;
}

const Rule* isolateMode(const char* mode) {
    return std::strcmp(mode, "bold") == 0 ? kBold : std::strcmp(mode, "conservative") == 0 ? kConservative : nullptr;
}

}}  // namespace ts::rules
