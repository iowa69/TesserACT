// See rules.h.
#include "rules.h"
#include "envflags.h"

#include <cstdlib>
#include <cstring>

namespace ts { namespace rules {

namespace {
const Rule kAlpha[] = {
    {"TESSERACT_BASE_CERTAINTY", "1"},
    {"TESSERACT_BRIDGE_ALL_READS", "1"},     // how many reads have many errors is a number of all reads, not of those near an end
    {"TESSERACT_CHAIN_RIVAL", "1"},
    {"TESSERACT_CIRCLE_LR", "1"},
    {"TESSERACT_COPY_BASES", "1"},
    {"TESSERACT_CORE_WIRING", "1"},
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
    {"TESSERACT_SECOND_LAYER", "1"},
    {"TESSERACT_SECOND_LOOK", "1"},          // the small letters are asked once more on the finished text. Finished runs at depth 8: 914 letters set right and 207 spoiled in the three isolates it was made with, 111 and 44 in two others. Acts only beside SMALL_LETTERS 2
    {"TESSERACT_SHORT_ERRORS", "1"},         // short pieces that are misreadings of a contig are left out: 2, 33 and 38 in three isolates, no true word lost
    {"TESSERACT_SHORT_PIECES", "1"},
    {"TESSERACT_SINGLE_GUARD", "1"},
    {"TESSERACT_SMALL_LETTERS", "2"},        // every uncertain place gets its most probable letter, in lower case, and N is left where nothing speaks for one (for isolates since 1.9.3; with --meta before). The evidence stage then reads the letters of one read behind an end, too: one isolate at depth 8: 211 joins and 201 links, with N 178 and 220, wrong joins 7 and 7; another at full depth: no difference
    {"TESSERACT_STRAIN_PHASE", "1"},         // two close genomes are followed through all their shared pieces together, by pairs and depth, not decided at each piece alone
    {"TESSERACT_TANDEM_CERT", "1"},
    {"TESSERACT_TANDEM_CONTRARY", "1"},
    {"TESSERACT_TANDEM_COUNT", "1"},
    {"TESSERACT_THIN_ORGANISM", "1"},
    {"TESSERACT_TIPS", "1"},
    {"TESSERACT_TIP_OVERLAP", "1"},
    {"TESSERACT_WEAK_KMER", "1"},
};

// Thin places: where few reads or a single one show the sequence. They occur in every genome, whatever its depth, and in
// every kind of sample, so these rules know nothing of metagenomes. A word read once can be true, so every word stays
// (ONCE_WORDS, up to the longest k) and the letters are judged instead, each at its place, by what this library shows of
// its own errors.
const Rule kThin[] = {
    {"TESSERACT_JUDGED_MASK", "1"},
    {"TESSERACT_LAST_WITNESS", "1"},
    {"TESSERACT_ONCE_WORDS", "127"},
    {"TESSERACT_PEAK_VALLEY", "1"},
    {"TESSERACT_SHARED_ERRORS", "1"},
    {"TESSERACT_THIN_LETTERS", "1"},
    {"TESSERACT_THIN_PLACES", "1"},
};

// Many organisms in one sample: what is right for one genome and wrong for a mixture.
const Rule kMeta[] = {
    {"TESSERACT_BARE_OVERLAP_OPEN", "1"},   // two ends that only share letters are often the same stretch of two strains, and a pair of the one fits the other: 94 such joins were right, 11 wrong
    {"TESSERACT_BEST_LETTER", "1"},      // thin genomes: where a few reads contradict each other, the clearly better letter is written, not the one the graph took by chance
    {"TESSERACT_DEEP_NORM", "0"},        // no thinning of deep pairs: a deep organism is no plasmid of the others
    {"TESSERACT_ENDS_LETTERS", "2"},     // EVIDENCE knows what the letters of a single read are worth and needs them all: with them it finds 555 of 565 true overlaps, without the doubtful ones 80. The end solver would follow them into other strains (372 joins right, 32 not)
    {"TESSERACT_END_RELATIVES", "1"},    // a way that few molecules show may be that of a relative which shares its first letters: in a simulated metagenome 5 of 9 wrong joins of this class fewer and 7 of 401 right ones
    {"TESSERACT_EVIDENCE_PRICE", "50"},  // from 100 to 50 a simulated metagenome gets 185 right joins more and no wrong one; at 20 a mixture of two strains gets 77 right and 8 that are not
    {"TESSERACT_GENE_WITNESS", "0"},     // 2 = one read against one, and a letter is written in any case: genes help to choose it. In a simulated metagenome: of 3,184 places 2,305 right by the reads alone, 2,440 with the genes. 0 until whole runs have shown it
    {"TESSERACT_LETTER_TRUST", "1"},     // learns by depth what a written letter is worth; the letter of a single read stays small whatever it says
    {"TESSERACT_LONE_PIECES", "1"},      // a genome or plasmid read once has nothing but records of one molecule: they stand behind the contigs, in small letters
    {"TESSERACT_LOST_ARMS", "1"},        // with STRAIN_PHASE: letters that only the thinner of two close genomes has go back into the graph; in an isolate that builds a contaminant
    {"TESSERACT_OWN_COPY", "1"},         // a piece that several molecules share belongs to each of them: every record that leads into it gets its own copy, not one of them all
    {"TESSERACT_OWN_COPY_FORKS", "0"},   // not where molecules meet at one end of the piece only: in a simulated metagenome such copies give the genomes 224 kb they did not have, and write 210 kb once too often. Bold has it
    {"TESSERACT_ROUNDS_TO_FULL", "1"},   // the cleaning of a graph never ends before its last bounds: with many depths a quiet round comes by chance
    {"TESSERACT_SECOND_LAYER", "0"},     // learns one depth and one trial for the whole sample: in a mixture no place is ever sure enough (a simulated mixture: nothing joined)
    {"TESSERACT_GENE_VETO", "0"},        // --meta always shows a letter
    {"TESSERACT_SECOND_LOOK", "0"},      // BEST_LETTER asks the letters until nothing changes: a further look changes by chance, or to the letter of the other strain
    {"TESSERACT_OWN_SHARE", "1"},        // ... and where the reads show two letters in it, the graph's stands, small: the deepest of its owners wrote it
    {"TESSERACT_STRAIN_CHAIN", "1"},     // two genomes that share k - 1 letters meet there too: without these places a chain of shared pieces falls apart into short ones
    {"TESSERACT_STRAIN_UNEQUAL", "1"},   // how often a shared piece holds more than two genomes is learned with how unequal its arms are: 11,245 pairings right and 10 wrong, without 11,187 and 13
    {"TESSERACT_THIN_ORGANISM", "0"},    // a thin organism is part of the sample, not contamination
};

// --mode conservative and --mode bold: how far a contig may go. A row is {"TESSERACT_FLAG", "value"} and stands above the empty one, which ends the table.
// What a table sets here goes before what the tables above set. A flag that the runner `tesseract` sets by itself would count as set by hand:
// tests/check_runner.sh looks for those.
const Rule kConservative[] = {           // one genome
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
const Rule kConservativeMeta[] = {       // --meta: the mode decides about joins and copies; the letters are those of every --meta run (TESSERACT_SMALL_LETTERS is a switch of its own)
    {"TESSERACT_EVIDENCE", "0"},         // as above
    {"TESSERACT_LONE_PIECES", "0"},      // no record that is one molecule alone
    {"TESSERACT_OWN_COPY_FORKS", "0"},   // a copy of its own only where molecules meet at both ends of the piece
    {nullptr, nullptr},
};
const Rule kBold[] = {
    {"TESSERACT_OWN_COPY_FORKS", "1"},   // only --meta asks for it. Copies of a piece where molecules meet at one end only, too, if the depths show at 100 to 1 that this one goes in: 510 of 523 right letter by letter
    {"TESSERACT_STRAIN_BAR", "20"},     // only --meta asks for it. Places beside those at 100, in the graph of a simulated metagenome: 299 right and 10 wrong; at 5: 583 and 41
    {"TESSERACT_LAYER_BAR", "3"},        // second layer: a join is made when it is wrong less than once in 4. Five isolates thinned to depth 8: 48 joins more than at 5 to 1, 47 right, 1 of a wrong length
    {"TESSERACT_EVIDENCE_PRICE", "3"},   // the same for the joins of TESSERACT_EVIDENCE
    {nullptr, nullptr},
};

std::size_t applyTable(const Rule* t, std::size_t n) {
    std::size_t done = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (env::isSet(t[i].flag)) continue;
        if (::setenv(t[i].flag, t[i].value, 0) == 0) ++done;
    }
    return done;
}
}  // namespace

const Rule* table(std::size_t& count) {
    count = sizeof(kAlpha) / sizeof(kAlpha[0]);
    return kAlpha;
}

const Rule* metaTable(std::size_t& count) {
    count = sizeof(kMeta) / sizeof(kMeta[0]);
    return kMeta;
}

const Rule* thinTable(std::size_t& count) {
    count = sizeof(kThin) / sizeof(kThin[0]);
    return kThin;
}

const Rule* modeTable(const char* mode, std::size_t& count, bool metagenome) {
    const Rule* t = std::strcmp(mode, "bold") == 0 ? kBold : std::strcmp(mode, "conservative") != 0 ? nullptr : metagenome ? kConservativeMeta : kConservative;
    for (count = 0; t && t[count].flag; ++count) {}
    return t;
}

std::size_t modeInForce(const char* mode, bool metagenome) {
    std::size_t n = 0, done = 0;
    const Rule* t = modeTable(mode, n, metagenome);
    if (n == 0) return 0;
    for (const env::SetVariable& v : env::setVariables())        // a rule may be of any kind, and the readers of env ask for one kind each
        for (std::size_t i = 0; i < n; ++i) done += v.name == t[i].flag && v.value == t[i].value;
    return done;
}

std::size_t apply(bool metagenome, const char* mode) {
    const char* set = env::text("TESSERACT_RULES");
    const bool thin = set && std::strcmp(set, "thin") == 0;
    if (set && !thin && std::strcmp(set, "alpha") != 0) return 0;
    std::size_t n = 0, done = 0;
    const Rule* o = modeTable(mode, n, metagenome);   // first: what is set here is not set again below
    done += applyTable(o, n);
    if (metagenome) {
        const Rule* m = metaTable(n);
        done += applyTable(m, n);
    }
    if (metagenome || thin) {
        const Rule* p = thinTable(n);
        done += applyTable(p, n);
    }
    const Rule* t = table(n);
    return done + applyTable(t, n);
}

}}  // namespace ts::rules
