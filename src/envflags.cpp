#include "envflags.h"
#include "steady_sort.h"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <utility>
#include <vector>
#include <unistd.h>

extern char** environ;   // macOS does not declare it

namespace ts { namespace env {
namespace {

constexpr double kAny = 1.7976931348623157e308;   // DBL_MAX: any finite value
constexpr long long kIntMin = INT_MIN;
constexpr long long kIntMax = INT_MAX;

constexpr Spec I(const char* n, long long lo, long long hi) { return {n, Kind::Integer, lo, hi, 0.0, 0.0, nullptr}; }
constexpr Spec R(const char* n, double lo, double hi) { return {n, Kind::Real, 0, 0, lo, hi, nullptr}; }
constexpr Spec K(const char* n, Kind k) { return {n, k, 0, 0, 0.0, 0.0, nullptr}; }
constexpr Spec C(const char* n, const char* words) { return {n, Kind::Choice, 0, 0, 0.0, 0.0, words}; }
// 1.4-dev: a Choice whose word list holds the token "#" also accepts a base-10 integer in
// [lo, hi] (TESSERACT_PREFIX_MIN_BODY=<bp>|reach, TESSERACT_PAIR_ANCHORED_PREFIX=<m>|bar).
constexpr Spec CI(const char* n, const char* words, long long lo, long long hi) {
    return {n, Kind::Choice, lo, hi, 0.0, 0.0, words};
}
// p2/plasmid: a Choice whose word list holds the token "~" also accepts a finite number in
// [lo, hi], parsed as a Real flag is (TESSERACT_DEEP_NORM_MATE=both|<fraction>). The integer
// token is disabled (ilo > ihi).
constexpr Spec CR(const char* n, const char* words, double lo, double hi) {
    return {n, Kind::Choice, 0, -1, lo, hi, words};
}

// Ranges. An integer flag the release read with atoi accepts exactly the values atoi was
// defined on (int), narrowed to >= 0 where the result was cast to an unsigned type, which
// is where -1 used to wrap to SIZE_MAX or 4294967295. A real flag accepts any finite
// number, narrowed where the result is later converted to an integer type and a larger
// value would make that conversion undefined. Defaults live at the call sites.
const Spec kTable[] = {
    C("TESSERACT_RULES", "alpha|thin|release"),              // which rules act without being asked (rules.h); default alpha
    // k-mer ladder, counting and carry-over (assembler.cpp)
    R("TESSERACT_QC_MIN_KCOV", -kAny, kAny),                 // <= 0 disables
    I("TESSERACT_QC_MIN_RUNGS", 0, kIntMax),                 // size_t
    K("TESSERACT_RC_DOVETAIL", Kind::Switch),                // default on
    I("TESSERACT_DENSE_LADDER", kIntMin, kIntMax),           // int; <= 0 is the shortest ladder
    K("TESSERACT_LEGACY_LADDER", Kind::Switch),
    R("TESSERACT_MIN_KMER_MASS", -kAny, kAny),
    I("TESSERACT_CARRY_WEIGHT", 0, kIntMax),                 // uint32_t
    R("TESSERACT_CARRY_BOOST_BELOW", -kAny, kAny),
    I("TESSERACT_CARRY_WEIGHT_LOW", 0, kIntMax),             // uint32_t
    K("TESSERACT_QC_CARRY", Kind::Switch),
    K("TESSERACT_TRUSTED_CARRY", Kind::Switch),
    K("TESSERACT_QC_INSERT", Kind::Switch),
    I("TESSERACT_THIN_CORES", 0, 2),                         // a contig that runs through a stretch two places share, each with a lost arm, is cut when molecules tie the arms the other way: 0 off, 1 act, 2 log only
    I("TESSERACT_MOSAIC", 0, 3),                             // a finished contig that runs from one place into another is opened, or gets the letters of its own molecules; what the second layer joins or links is asked the same and left out when it runs into another place: 0 off, 1 act (one of the alpha rules), 2 log only, 3 act and open guesses too (mosaic.h)
    K("TESSERACT_MOSAIC_RIM", Kind::Binary),                 // mosaic: how often a pair ties strangers is learned where contigs are long enough to count them; without it the share stays at one half when the longest contig has 7.5 to 10 kb
    K("TESSERACT_MOSAIC_MIRROR", Kind::Binary),              // mosaic: molecules that come are heard as far behind a cut as those that leave before it, so that a contig and its other strand get the same answer
    I("TESSERACT_WEAK_KMER", 0, 2),                          // k-mers below the cutoff witnessed between two vacant ends: 0 off, 1 admit, 2 log only
    // gap closing (assembler.cpp, gap_evidence.cpp)
    I("TESSERACT_GAPCLOSE", 0, kIntMax),                     // size_t
    I("TESSERACT_GAPCLOSE_VOTES", 0, kIntMax),               // uint32_t
    I("TESSERACT_SCAFFOLD_ODDS", 0, 2),                      // scaffold joins below the pair count, on odds calibrated on impossible pairs (src/join_odds.h): 0 off, 1 act, 2 audit
    K("TESSERACT_ODDS_RIVAL_SUM", Kind::Binary),             // those odds add up the rivals of a join; without it: all places of an end less the join itself, which is 0 for a ratio above 1e16 times theirs
    I("TESSERACT_GAPCLOSE_STUB", 0, kIntMax),                // size_t, max bases shed per end
    I("TESSERACT_GAPCLOSE_STUB_MIN", 0, kIntMax),            // size_t, min overlap after shedding
    K("TESSERACT_GAPFILL_BACKOFF_UNSPANNED", Kind::Switch),  // gapfill.cpp: fix 11 for unspanned gaps
    K("TESSERACT_GAPFILL_FLOOR1", Kind::Switch),             // gapfill.cpp: unique-path floor-1 fallback
    K("TESSERACT_GAPFILL_MULTIK", Kind::Switch),             // gapfill.cpp: retry open gaps at k=25,21
    K("TESSERACT_GAPFILL_OVERLAP", Kind::Switch),            // gapfill.cpp: join linked gaps whose sides overlap inexactly
    K("TESSERACT_GAPFILL_ORIGINAL", Kind::Switch),           // gapfill.cpp/seqio.cpp: floor-1 checks read uncorrected bases
    K("TESSERACT_GAP_ORIENTED", Kind::Binary),
    K("TESSERACT_GAP_SEQUENCE_COMPETITION", Kind::Binary),
    I("TESSERACT_GAP_POSTERIOR", 0, 2),                      // gap_posterior.cpp: join dead ends that meet, on a posterior; 2 = audit only
    // read correction, coverage and polishing
    K("TESSERACT_EC_REQUIRE_UNIQUE_BEST", Kind::Binary),
    K("TESSERACT_MATE_RESCUE", Kind::Binary),
    I("TESSERACT_MATE_JOIN", 0, 2),                          // mates that overlap are one molecule: the words that stand in neither read count too (mate_join.h, mate_words.h); 0 = off, 1 = act, 2 = log only
    K("TESSERACT_OBSERVED_GRAPH_COVERAGE", Kind::Binary),
    R("TESSERACT_POLISH_FRACTION", -kAny, kAny),
    K("TESSERACT_POLISH_ORIGINAL_QUALITY", Kind::Binary),
    I("TESSERACT_POLISH_LOCUS", 0, 2),                       // polish_locus.cpp: bases as sequenced, locus fragments, depth-aware posterior; 1 = act, 2 = audit
    I("TESSERACT_BASE_CERTAINTY", 0, 2),                     // base_certainty.cpp: error probability of every written base from the raw reads; 1 = correct or write N, 2 = audit
    I("TESSERACT_SMALL_LETTERS", 0, 2),                      // base_certainty.cpp, option --uncertain-letters: an uncertain letter is written 0 = as N, 1 = in lower case when one read shows it and none contradicts, 2 = always in lower case, the most probable one, and N where nothing speaks for any
    K("TESSERACT_SECOND_LOOK", Kind::Switch),                // base_certainty.cpp, lookAgain(): with SMALL_LETTERS=2 and without BEST_LETTER the reads are laid on the finished text again, and its small letters are asked once more
    I("TESSERACT_GENE_WITNESS", 0, 2),                       // gene_witness.cpp: where one read shows one letter and one another, a gene may choose: 0 = never, 1 = the letter that ends no gene in its middle, 2 = also by codon use; needs SMALL_LETTERS=2
    K("TESSERACT_GENE_VETO", Kind::Binary),                  // gene_veto.cpp: a small letter that would end a gene in its middle, and is likelier wrong than right, becomes N; needs SMALL_LETTERS=2, not with BEST_LETTER
    K("TESSERACT_CUT_AT_N", Kind::Binary),                   // cut_at_n.cpp, option --cut-at-n: contigs.fasta is cut at every N and holds none
    I("TESSERACT_LONE_PIECES", 0, 1),                        // records that one molecule made from end to end stand behind the contigs too, in small letters; needs SHORT_PIECES and SMALL_LETTERS (short_pieces.h)
    I("TESSERACT_COPY_BASES", 0, 2),                         // copy_bases.cpp: letters of another repeat copy, refuted by fragments tied to the unique flank; 1 = act, 2 = audit
    R("TESSERACT_MAPPOLISH_FRACTION", -kAny, kAny),
    I("TESSERACT_MAPPOLISH_DEPTH", kIntMin, kIntMax),        // int
    // graph simplification (graph.cpp)
    R("TESSERACT_TIP_LEN_MULT", -1e15, 1e15),                // times k, then cast to size_t
    R("TESSERACT_TIP_RATIO", -kAny, kAny),
    R("TESSERACT_TIP_ABS_MULT", -1e15, 1e15),                // times k, then cast to size_t
    K("TESSERACT_FITTED_EC", Kind::Switch),
    R("TESSERACT_CHIMERA_FACTOR", -kAny, kAny),
    R("TESSERACT_CHIMERA_FLOOR", -kAny, kAny),
    R("TESSERACT_EC_LEN_MULT", -1e15, 1e15),                 // times k, then cast to size_t
    R("TESSERACT_LOCAL_WEAK", -kAny, kAny),
    R("TESSERACT_EC_RELATIVE", 0.0, 1.0),                    // gc-aware-repeat: relative erroneous-connection cut; 0 = off
    R("TESSERACT_BUBBLE_RELATIVE", 0.0, 1.0),                // gc-aware-repeat: relative bubble-loser cap; 0 = off
    // phase 2, workstream plasmid (deep_norm.cpp): DEEP_NORM read thinning, off unless set
    R("TESSERACT_DEEP_NORM", 0.0, 1e9),                      // thin pairs whose median k-mer count >= F x peak; 0 = off
    R("TESSERACT_DEEP_NORM_TARGET", 0.0, 1e9),               // ... keeping about F x peak (2)
    CR("TESSERACT_DEEP_NORM_MATE", "both|~", 0.0, 1.0),      // both = dn7 rule; F = b3b6d41 rule, other mate >= F x bar (1/6)
    I("TESSERACT_DEEP_VISIBLE", 0, 2),                       // pairs thinning masked: not held against the library by its guard, shown to the final pair links; 2 = report only
    I("TESSERACT_JOIN_DEADENDS", 0, kIntMax),                // size_t
    K("TESSERACT_GRAPH_PHASES", Kind::Presence),             // timing log only
    K("TESSERACT_GF_DEBUG", Kind::Presence),                 // gap-fill log only
    // paired resolver (resolve.cpp)
    K("TESSERACT_WEIGHTED_RESOLVER_COVERAGE", Kind::Binary), // default on
    K("TESSERACT_WEIGHTED_ELIGIBLE_COVERAGE", Kind::Binary),
    K("TESSERACT_GC_AWARE_REPEAT", Kind::Binary),            // gc-aware-repeat: repeat test against GC-expected single-copy depth
    K("TESSERACT_CROSS_SOURCE_EXCLUSION", Kind::Binary),     // gc-aware-repeat: both-ends-branching sources count as shared repeat evidence
    K("TESSERACT_ROUTE_DISTANCE", Kind::Binary),
    K("TESSERACT_EXACT_READ_THREADS", Kind::Binary),         // default on
    R("TESSERACT_MATCH_DOMINANCE", -kAny, kAny),
    K("TESSERACT_PREFIX_SNP_BUBBLES", Kind::Switch),
    K("TESSERACT_REQUIRE_SUPPORT_SINGLE", Kind::Switch),
    K("TESSERACT_JOIN_TRACE", Kind::Switch),
    K("TESSERACT_NO_UNSPANNED_FALLBACK", Kind::Switch),
    I("TESSERACT_MIN_FALLBACK_DEST", 0, kIntMax),            // size_t; 0 disables
    K("TESSERACT_EXCLUDE_SHARED_REPEAT_SUPPORT", Kind::Switch),
    K("TESSERACT_SHARED_SUPPORT_AUDIT", Kind::Switch),
    R("TESSERACT_SCAF_SUPPORT", -kAny, kAny),                // <= 0 keeps the depth-scaled bar
    R("TESSERACT_COMMON_PREFIX", -1e18, 1e18),               // cast to size_t; <= 0 disables
    K("TESSERACT_OWNED_ANCHOR_PREFIX", Kind::Binary),
    K("TESSERACT_NO_PLASMID_VOUCH", Kind::One),
    K("TESSERACT_DEBUG_RESOLVE", Kind::Presence),            // log only
    // Option packages of the 1.3 development, all default off.
    // joinrule L4/XO1/L7 + FB-M (resolve.cpp)
    K("TESSERACT_ONE_SIDED_TIE", Kind::Switch),
    I("TESSERACT_ONE_SIDED_TIE_LONG", 0, kIntMax),           // size_t; default 2000
    K("TESSERACT_TIE_SINGLE_EXIT", Kind::Switch),
    I("TESSERACT_TIE_SINGLE_EXIT_LONG", 0, kIntMax),         // size_t; unset = no gate
    K("TESSERACT_FALLBACK_MATCHING_ONLY", Kind::Switch),
    // ENDS terminal extension (resolve.cpp)
    CI("TESSERACT_PREFIX_MIN_BODY", "reach|#", 0, kIntMax),   // bp, or the insert reach; 0 = off
    K("TESSERACT_CERTIFIED_PREFIX", Kind::Switch),
    R("TESSERACT_CERTIFIED_PREFIX_FLOW", -kAny, kAny),       // default 0.8
    K("TESSERACT_PREFIX_NO_REVISIT", Kind::Switch),
    CI("TESSERACT_PAIR_ANCHORED_PREFIX", "bar|#", 0, kIntMax),// mates, or the resolver's linkBar; 0 = off
    C("TESSERACT_PAIR_ANCHORED_MODE", "node|pos"),           // node is the default
    // GAP: aliases of the single implementations kept in 1.4-dev (see BUILD_NOTES.md)
    K("TESSERACT_GAP_KEEP_FLANK", Kind::Binary),             // = TESSERACT_FIX_GAP_FLANK (fix 3)
    I("TESSERACT_GAPFILL_BACKOFF", 0, 200),                  // bases; fix 11's back-off, 0 = off
    // BRIDGE (assembler.cpp, dropout_bridge.cpp)
    K("TESSERACT_DROPOUT_BRIDGE", Kind::Binary),
    I("TESSERACT_DROPOUT_BRIDGE_MIN_READS", 2, 10),
    I("TESSERACT_DROPOUT_SINGLE", 0, 2),                     // OF: a bridge on ONE fragment, by posterior; 0 = off (default), 1 = decide, 2 = audit only
    I("TESSERACT_SINGLE_GUARD", 0, 2),                      // SINGLE: OF plus read pairs (partner, number, length), tandems in the gap, and the gap a chimera shows; 0 = off (default), 1 = decide, 2 = audit only
    // Q40 boundary-safe trim: alias of TESSERACT_FIX_BOUNDARY_SAFE_TRIM (fix 10)
    K("TESSERACT_BOUNDARY_SAFE_TRIM", Kind::Binary),
    // 1.4-dev defect fixes (the 1.4 defect list), all default off; TESSERACT_FIXES=1 turns on every fix
    // whose own variable is unset, and TESSERACT_FIX_<NAME>=0 keeps one fix off under it.
    K("TESSERACT_FIXES", Kind::Binary),
    I("TESSERACT_CARRY_GATE_MAX_K", 0, 127),                 // 0 no limit (default)
    I("TESSERACT_LADDER_LEARN", 0, 2),                       // LADDER: joins of a smaller k that a larger k lost, judged by the library's own fragments; 0 = off (default), 1 = decide, 2 = audit only
    I("TESSERACT_FIX_CARRY_READ_GATE", 0, 2),                // fix 1: 0 dry run, 1 either flank, 2 both
    K("TESSERACT_FIX_GAP_NOMINATOR", Kind::Binary),          // fix 8
    K("TESSERACT_FIX_HAIRPIN_KEEP", Kind::Binary),           // fix 28
    K("TESSERACT_FIX_SIMPLIFY_COUNT_ALL", Kind::Binary),     // fix 29
    K("TESSERACT_FIX_EC_CAP_MASK", Kind::Binary),            // fix 30
    K("TESSERACT_FIX_POLISH_SKIP_N", Kind::Binary),          // fix 2
    K("TESSERACT_FIX_GAPFILL_STRICT_BUDGET", Kind::Binary),  // fix 9
    I("TESSERACT_FIX_GAPFILL_BACKOFF", 0, 200),              // fix 11: 1 = 60 bp, 2..200 = bp
    K("TESSERACT_FIX_GAPFILL_SKIP_INPUT_N", Kind::Binary),   // fix 27
    K("TESSERACT_FIX_BOUNDARY_SAFE_TRIM", Kind::Binary),     // fix 10
    K("TESSERACT_FIX_TRIM_COPY_GUARD", Kind::Binary),        // fix 22
    K("TESSERACT_FIX_SPLIT_POSTPROCESS", Kind::Binary),      // fix 25
    K("TESSERACT_FIX_AGP_GFA_V2", Kind::Binary),             // fix 26
    K("TESSERACT_FIX_GAP_FLANK", Kind::Binary),              // fix 3
    K("TESSERACT_FIX_REVISIT_GUARD", Kind::Binary),          // fix 7
    K("TESSERACT_FIX_SCAFFOLD_CYCLE", Kind::Binary),         // fix 13
    K("TESSERACT_FIX_GAP_ESTIMATE", Kind::Binary),           // fix 20
    K("TESSERACT_FIX_TRUNC_GUARD", Kind::Binary),            // fix 21
    K("TESSERACT_FIX_COV_CONTRIB", Kind::Binary),            // fix 24
    K("TESSERACT_FIX_ROUTE_ORDER", Kind::Binary),            // fix 31
    K("TESSERACT_FIX_MIRROR_ROUTE", Kind::Binary),           // R6
    // organism model, layout and replicon calls
    R("TESSERACT_MODEL_MIN_PANEL", 0.0, 4294967295.0),       // cast to uint32_t
    R("TESSERACT_MODEL_MIN_FRACTION", -kAny, kAny),
    R("TESSERACT_MODEL_MIN_PAIRS", 0.0, 1e18),               // cast to size_t
    R("TESSERACT_MODEL_MAX_OVERLAP", -2147483648.0, 2147483647.0),  // cast to int32_t
    R("TESSERACT_MODEL_MIN_OVERLAP", 0.0, 1e18),             // cast to size_t
    I("TESSERACT_MODEL_ROUNDS", kIntMin, kIntMax),           // clamped to 1..32 where used
    C("TESSERACT_MODEL_MATCH", "greedy|mutual"),             // mutual is the default
    K("TESSERACT_IS_VETO_CHR", Kind::Binary),                // default on
    K("TESSERACT_PLASMID_COMPLETE", Kind::Binary),
    I("TESSERACT_COMEMBER_WEAK", LLONG_MIN, LLONG_MAX),      // <= 0 keeps the default
    I("TESSERACT_COMEMBER_STRONG", LLONG_MIN, LLONG_MAX),    // <= 0 keeps the default
    R("TESSERACT_COMEMBER_MIN", -kAny, kAny),                // outside (0, 1] keeps the default
    K("TESSERACT_HUB_GROUP", Kind::Switch),
    R("TESSERACT_HUB_MIN", -kAny, kAny),                     // outside (0, 1] keeps the default
    K("TESSERACT_DEBUG_ORGANISM", Kind::Presence),           // log only
    K("TESSERACT_DEBUG_LAYOUT", Kind::Presence),             // log only
    K("TESSERACT_MODEL_AUTHOR", Kind::Presence),             // unlocks --model
    K("TESSERACT_MODEL_DIR", Kind::Text),
    K("TESSERACT_JOIN_DUMP", Kind::Text),
    K("TESSERACT_WIRING_DUMP", Kind::Text),                  // the start of a file name: graph and reads before the wiring step (wiring_dump.h); no effect on the output
    K("TESSERACT_PLASMID_CLUSTERS", Kind::Text),
    K("TESSERACT_DEV_FORK_BATCH", Kind::Text),
    // Organism Model 2.0, C1 SEAM (om2_ledger.h); all unset = release behaviour
    K("TESSERACT_OM2_EVIDENCE", Kind::Binary),
    C("TESSERACT_OM2_SEAM", "0|audit|act"),
    C("TESSERACT_OM2_UNSIZED", "butt|break|sized"),
    C("TESSERACT_OM2_CAP", "keep|size"),
    K("TESSERACT_OM2_PAIRS", Kind::Binary),
    K("TESSERACT_OM2_PLASMID_RULE", Kind::Binary),
    K("TESSERACT_OM2_CLOSEGAPS_POLICY", Kind::Binary),
    K("TESSERACT_OM2_ADMIT", Kind::Text),
    I("TESSERACT_OM2_TANGLE_MAX", 1, kIntMax),
    // Organism Model 2.0, C2 close (om2_close.cpp, om2_alloc.cpp), all default off
    K("TESSERACT_OM2_CLOSE", Kind::Binary),                  // stage [4c/7]
    C("TESSERACT_OM2_FILL", "none|genome|contig"),           // genome is the default when on
    C("TESSERACT_OM2_ALLOC", "off|consensus|phased|prior"),  // phased is the default when on
    K("TESSERACT_OM2_CIRC", Kind::Binary),
    K("TESSERACT_OM2_RRN_PRIOR", Kind::Text),                // <org>.om2rrn, md5-pinned to the model
    K("TESSERACT_OM2_DNAA", Kind::Text),                     // <org>.om2dnaa, md5-pinned to the model
    K("TESSERACT_OM2_FLOW", Kind::Binary),
    // Organism Model 2.0, component C3 (om2_output.cpp, organism_detect.cpp); all default off
    K("TESSERACT_OM2_OUTPUT", Kind::Binary),                 // genome/ owner view, report.json om2 block
    K("TESSERACT_OM2_AGP_EVIDENCE", Kind::Binary),           // per-gap linkage evidence in scaffolds.agp
    C("TESSERACT_OM2_DETECT", "off|warn|gate"),              // check --organism against the reads
    K("TESSERACT_OM2_DETECT_SKETCH", Kind::Text),            // default <model dir>/om2detect.sketch
    // Organism Model 2.0, component C4 CLONAL (om2_clonal.cpp); all default off
    K("TESSERACT_OM2_CLONAL", Kind::Binary),                 // stage [4b2/7] + junction labels
    I("TESSERACT_OM2_CLONAL_K", 1, 32),                      // nearest relatives consulted (5)
    I("TESSERACT_OM2_CLONAL_KMIN", 1, 32),                   // relatives that must agree (3)
    K("TESSERACT_OM2_CLONAL_LAYOUT", Kind::Binary),          // propose joins (1)
    K("TESSERACT_OM2_CLONAL_BREAK", Kind::Binary),           // break contradicted panel-only joins (1)
    C("TESSERACT_OM2_CLONAL_NONPOS", "fill|gap"),            // non-positional elements with bases (fill)
    R("TESSERACT_OM2_CLONAL_DMAX", 0.0, 1.0),                // distance gate for clonal joins (1)
    R("TESSERACT_OM2_CLONAL_CONFIDENT", 0.5, 1.0),           // claim threshold (0.99)
    R("TESSERACT_OM2_CLONAL_CONF_DMAX", 0.0, 1.0),           // distance gate for `confident` (1)
    K("TESSERACT_OM2_CLONAL_CAL", Kind::Text),               // dev-fitted calibration table
    I("TESSERACT_OM2_CLONAL_MINMARK", 1, 32),                // markers placing an end (3)
    K("TESSERACT_OM2_CLONAL_NRP", Kind::Text),               // nearest-relative plasmid sidecar (<org>.om2nrp)
    C("TESSERACT_OM2_CLONAL_WEIGHT", "distance|count"),      // relatives' votes (distance)
    R("TESSERACT_OM2_CLONAL_DSCALE", 1e-6, 0.1),             // vote weight distance scale (0.0005)
    K("TESSERACT_OM2_CLONAL_OVERLAP", Kind::Binary),         // round 2: exact-overlap joins (1)
    K("TESSERACT_OM2_CLONAL_VOUCH", Kind::Binary),           // round 2: relatives vouch over C1 pair DENY at repeat ends (1)
    K("TESSERACT_OM2_CLONAL_BRACKET", Kind::Binary),         // round 2: walk / relatives size bracket (0)
    K("TESSERACT_OM2_CLONAL_RESIZE", Kind::Binary),          // round 2: clonal size check of panel-sized joins (1)
    K("TESSERACT_OM2_CLONAL_WALKSIZE", Kind::Binary),        // round 3: data-driven gap sizing from the isolate's walks (0)
    K("TESSERACT_OM2_CLONAL_KC2", Kind::Binary),             // round 3: KC2, non-positional elements never filled (0)
    K("TESSERACT_OM2_CLONAL_CONFRULE", Kind::Binary),        // round 3: count-based `confident` rule (0)
    I("TESSERACT_OM2_CLONAL_DISCORD", 0, 1000),              // round 3: CONFRULE discord threshold (2)
    K("TESSERACT_OM2_CLONAL_INDEL", Kind::Binary),           // round 3b: end placements tolerate a 250 kb indel (0)
    K("TESSERACT_OM2_CLONAL_UNVERIFIED", Kind::Binary),      // round 3b: break panel-sized layout gaps nobody sizes (0)
    K("TESSERACT_OM2_CLONAL_CAPWALK", Kind::Binary),         // round 3: C1 cap rule sized at the isolated shortest walk (0)
    K("TESSERACT_OM2_CLONAL_STRICT", Kind::Binary),          // round 3c: graph-first emission rule of model junctions (0)
    K("TESSERACT_OM2_CLONAL_STRICT_NR0", Kind::Binary),      // round 3c: STRICT also breaks junctions no relative places (0)
    K("TESSERACT_OM2_CLONAL_ALLOW_CONFIDENT", Kind::Binary), // 1.5: write the `confident` claim (0: KC1, written `supported`)
    // 1.5 layout-only genome view (om2_output.cpp); default off
    K("TESSERACT_OM2_LAYOUT_ONLY", Kind::Binary),            // join bases only at isolate-confirmed junctions
    C("TESSERACT_OM2_LAYOUT_CONFIRM", "isolate|c1pass"),     // what confirms a junction (isolate)
    // Phase 2 (EVAL_PLAN_P2.md), W1; all default off, unset = release behaviour
    // emit-A (p2_emit.h)
    K("TESSERACT_P2_LIBGUARD", Kind::Binary),                // R2: library orientation / insert-model guard
    C("TESSERACT_P2_CIRC", "off|close|verify"),              // R3: circle closure (close) + verified claims (verify)
    K("TESSERACT_P2_SPIKEIN", Kind::Binary),                 // F5: PhiX174 spike-in screen, `_spikein` label
    I("TESSERACT_CIRCLE_LR", 0, 2),                          // circle against linear end by likelihood (circle_lr.h; needs P2_CIRC=verify): 0 = off (default), 1 = act, 2 = audit only
    // emit-B (p2_emitb.h)
    K("TESSERACT_P2_ENDS", Kind::Binary),                    // ends.tsv (report-only)
    K("TESSERACT_P2_TIPS_LOWERCASE", Kind::Binary),          // lower-case unsupported tips (case-only)
    K("TESSERACT_P2_SELF_QA", Kind::Binary),                 // k-mer self-QA, report.json p2.self_qa (report-only)
    K("TESSERACT_P2_PROVENANCE", Kind::Binary),              // provenance manifest (report-only)
    K("TESSERACT_P2_DETECT_REPORT", Kind::Binary),           // organism detection as a report (report-only)
    K("TESSERACT_P2_DETECT_SKETCH", Kind::Text),             // its sketch (else OM2_DETECT_SKETCH / MODEL_DIR)
    // v1.8 (rule ids of the 1.8 plan; the port specification, section 5). Every flag below is default
    // OFF and is read through src/v18_flags.h (v18::graphRules, v18::resolverRules, v18::hooks);
    // unset, or set to its off value (0), the run is the 1.7.0 path byte for byte.
    // v1.8 graph rules (graph.cpp; package WP-G)
    K("TESSERACT_SPADES_EC_ORDER", Kind::Binary),            // PORT 5.1: connections removed in ascending coverage, re-tested, compressed
    R("TESSERACT_SPADES_BULGE_RATIO", 0.0, 2.0),             // PORT 5.2: bulge removed at cov <= ratio x best alternative; 0 = off
    K("TESSERACT_SPADES_TIP_TOPOLOGY", Kind::Binary),        // PORT 5.3: a tip may hang off a junction with several trunks
    K("TESSERACT_SPADES_TIP_REQUEUE", Kind::Binary),         // PORT 5.4: shortest first, compress and re-queue inside one pass
    K("TESSERACT_SPADES_SCHEDULE", Kind::Binary),            // PORT 5.5: ten ramped iterations, then until quiet
    K("TESSERACT_SPADES_ISOLATED_FINAL", Kind::Binary),      // PORT 5.6: isolated unitigs removed once, at the end, by length
    K("TESSERACT_SPADES_CLEANUP", Kind::Binary),             // PORT 5.7: tips and bulges again after gap closing
    K("TESSERACT_SPADES_UNITS", Kind::Binary),               // PORT 5.8: length bounds in k-mers, SPAdes rounding
    K("TESSERACT_SPADES_EC_BOUND", Kind::Binary),            // PORT 5.9: fitted connection bound (needs EC_ORDER and SCHEDULE)
    K("TESSERACT_SPADES_EARLY_GAPCLOSE", Kind::Binary),      // PORT 5.11: pair-nominated gap closer also before simplification
    K("TESSERACT_SPADES_BULGE_PATHS", Kind::Binary),         // PORT 5.12: the alternative may be a path of unitigs (needs BULGE_RATIO)
    K("TESSERACT_SPADES_BULGE_PROJECT", Kind::Binary),       // PORT 5.13: a removed bulge's coverage is added to the kept path
    R("TESSERACT_SPADES_TIP_RCTC", 0.0, 10.0),               // PORT 5.10: constant tip ratio, cov <= r x (sibling + 1); 0 = off
    R("TESSERACT_PATH_BULGE", 0.0, 1.0),                     // G1: path-aware bulge removal at this depth ratio; 0 = off
    K("TESSERACT_EC_ALL_LINKS", Kind::Binary),               // G3: the relative connector cut tests every link and guards dead ends
    K("TESSERACT_ROUNDS_TO_FULL", Kind::Binary),            // cleaning rounds go on until their bounds are at full strength
    K("TESSERACT_SIMPLIFY_CONVERGE", Kind::Binary),          // S1: simplify until a round changes nothing (hard cap)
    K("TESSERACT_LOCAL_WEAK_GUARD", Kind::Binary),           // M9: locally-weak removal gets a length cap and a dead-end guard
    // v1.8 resolver and join rules (resolve.cpp, dropout_bridge.cpp, gapfill.cpp; package WP-R)
    K("TESSERACT_GC_FIT_CONVERGE", Kind::Binary),            // R1: the GC-depth fit iterates to a fixed point
    K("TESSERACT_COLLAPSED_CORE", Kind::Binary),             // M2: a both-ends-branching over-covered core counts as a repeat
    K("TESSERACT_LONE_EVIDENCE", Kind::Binary),              // M3: a lone candidate still needs pairs or an exact thread
    K("TESSERACT_THREAD_SUPPORT", Kind::Binary),             // M4: thread joins need depth-scaled support on both sides
    K("TESSERACT_SCAF_RUNNERUP", Kind::Binary),              // M5: scaffold joins pass a runner-up ratio on both ports
    K("TESSERACT_GAPFILL_LOCAL_FLOOR", Kind::Binary),        // D1: gap-fill floor = max(2, 0.12 x local depth), no cap
    K("TESSERACT_LOCAL_UNIQUE", Kind::Binary),               // R4: local uniqueness makes a unitig anchorable
    K("TESSERACT_DROPOUT_LOCAL", Kind::Binary),              // R5: dropout-bridge eligibility from local expected depth
    K("TESSERACT_PAIR_BAR_LOCAL", Kind::Binary),             // R6: pair bar relative to the local expectation
    K("TESSERACT_SPADES_RR_AMBIGUOUS_ALL", Kind::Binary),    // PORT 5.14: a voter that supports every candidate is dropped
    K("TESSERACT_SPADES_RR_REACH_ALL", Kind::Binary),        // PORT 5.14: a voter must be able to reach every candidate
    K("TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", Kind::Binary),   // PORT 5.14: members after the last merge junction do not vote
    K("TESSERACT_SPADES_RR_WEIGHT", Kind::Binary),           // PORT 5.14: expected-weighted share of supporting voters
    K("TESSERACT_SPADES_SCAF_MUST_OVERLAP", Kind::Binary),   // PORT 5.14: refuse a scaffold join whose ends must overlap and do not
    R("TESSERACT_SPADES_RR_SUPPORT_RATIO", 0.0, 1.0),        // PORT 5.14: support iff observed >= ratio x expected pairs; 0 = off
    // v1.8 decision ledger, evaluation and graph figure (ledger.cpp, evaluate.cpp, report_graph.cpp)
    K("TESSERACT_LEDGER", Kind::Binary),                     // write <outdir>/decisions.tsv (report-only)
    C("TESSERACT_LEDGER_MODE", "sample|full"),               // graph-3: sample (default, bounded) or every graph row
    I("TESSERACT_LEDGER_MAX_ROWS", 1, 2000000000LL),         // graph-3: cap on graph rows written in sample mode (default 250000)
    I("TESSERACT_LEDGER_MAX_DM_ROWS", 1, 2000000000LL),      // cap on decision-matrix rows written in sample mode, counted apart from the graph rows (default 250000)
    K("TESSERACT_EVALUATE", Kind::Binary),                   // run the evaluation module (report-only)
    K("TESSERACT_EVAL_MAPPER", Kind::Text),                  // path of minimap2 or bwa for its read audit
    R("TESSERACT_EVAL_DEPTH", 0.0, 1e6),                     // read depth its audit samples to (default 125; 0 = every read)
    K("TESSERACT_GRAPH_VIEW", Kind::Binary),                 // 1.9.2: report.html carries the assembly graph, drawn by the browser (default on, report-only)
    K("TESSERACT_GRAPH_FIGURE_CMD", Kind::Text),             // a command run as: CMD <gfa> <svg-out> (report-only)
    // ---- v1.8 WP-G flags ----
    K("TESSERACT_BUBBLE_GUARDS", Kind::Binary),              // F7 + R7: guards on every bubble rule (relative branch only for single-edit bubbles, weaker-flank test, no pop of a copy difference in a raised-depth region)
    // ---- end v1.8 WP-G flags ----
    // ---- v1.8 WP-R part C flags ----
    // Join guards of the resolver (REGRESSION.md section 5 F1-F5, misassembly_patterns.md
    // section 11 R1-R9). All default OFF; read through v18::joinGuardRules() (src/v18_flags.h).
    K("TESSERACT_WEAK_CORE_GUARD", Kind::Binary),            // F1: a weak (near-tied) join is refused when either port is a topological core
    K("TESSERACT_ANCHOR_NONCORE", Kind::Binary),             // F2: a read hitting a core and a non-core unitig anchors on the non-core one
    K("TESSERACT_LOOP_DOMINANCE", Kind::Binary),             // F4: thread routes by dominance + diagonal; a pruned loop-back is a rival
    K("TESSERACT_CORE_LOOKTHROUGH", Kind::Binary),           // F5: a short, relatively deep or looping core is looked through, not anchored on
    K("TESSERACT_ARM_CORE", Kind::Binary),                   // R1: collapsed core defined by its own arms
    K("TESSERACT_LINKAGE_VETO", Kind::Binary),               // R2: entry-to-exit linkage PP/PA/AP required to cross a core
    K("TESSERACT_ROUTE_LINKED", Kind::Binary),               // R3: same-destination routes chosen by linked arm, then depth agreement
    K("TESSERACT_THREAD_REACH", Kind::Binary),               // R5: a lone observed thread route counts only if every rival exit is as reachable
    K("TESSERACT_DIRECT_REPEAT_GUARD", Kind::Binary),        // R8: a direct join may not skip a segment attached to the repeat at both ends
    K("TESSERACT_REPEAT_END_MARK", Kind::Binary),            // R9: ends.tsv overhang and depth ratio for contig ends inside multi-copy repeats
    // ---- end v1.8 WP-R part C flags ----
    // ---- v1.8 WP-R review-fix flags ----
    K("TESSERACT_GAPFILL_PROVE_TRUNCATED", Kind::Binary),    // WP-R: a budget-stopped fill is re-searched at the dominance floor
    // ---- end v1.8 WP-R review-fix flags ----
    // ---- F1: tandem copy-number certificate (tandem_cert.{h,cpp}, resolve.cpp) ----
    I("TESSERACT_TANDEM_CERT", 0, 2),                        // 0 = off, 1 = decide (default), 2 = audit only ([tandem] lines, no decision)
    R("TESSERACT_TANDEM_CERT_ALPHA", 1e-9, 0.5),             // a copy number is certified at posterior >= 1 - alpha (default 0.01)
    I("TESSERACT_TANDEM_CERT_MAX_COPIES", 1, 11),            // the largest copy number a certificate may carry (default 1; above 1 is unvalidated)
    I("TESSERACT_TANDEM_CONTRARY", 0, 2),                    // CT: the contrary-read allowance is the exact noise tail against alpha; 0 = release floor (default), 1 = decide, 2 = audit only
    I("TESSERACT_TANDEM_COUNT", 0, 2),                       // TC: the lengths of the pairs that hold the array take part in the copy number; 0 = off (default), 1 = decide, 2 = audit only ([tandem-count] lines)
    // ---- end F1 ----
    // ---- R2: rival certificates and thread-word gap filling (rival_cert.{h,cpp}, gapfill_thread.{h,cpp}) ----
    // All default 0; 1 = decide, 2 = audit only (every trigger is measured, decided and logged; the output does not change).
    I("TESSERACT_LOOP_RIVAL", 0, 2),                         // LR: a near-tied rival that is the end's own unitig by a direct loop, refuted by the missing wrap fragments
    K("TESSERACT_OWN_LOOP", Kind::Binary),                   // pairs and reads that lead from a unitig to its own next copy count as evidence, and a repeat with a loop of its own is not joined as if it stood once; needs one of the two rival flags
    I("TESSERACT_CHAIN_RIVAL", 0, 2),                        // CR: a near-tied rival that is an interior member of the pick's partner chain at the chain's own offset
    I("TESSERACT_GAPFILL_COPY", 0, 2),                       // gaps filled from their own fragments: the copy, the length and the bases by likelihood
    I("TESSERACT_GAPFILL_THREAD_WORD", 0, 2),                // GT: an ambiguous or budget-stopped gap fill re-searched with read-length words as a thread filter
    // ---- entry-to-exit wiring of collapsed cores (core_wiring.{h,cpp}, repeat_wiring.{h,cpp}) ----
    I("TESSERACT_CORE_WIRING", 0, 2),                        // 1 = split every core whose pairing the templates prove, before the resolver; 2 = audit only (logged, the graph is not changed)
    K("TESSERACT_LOST_ARMS", Kind::Switch),                          // with STRAIN_PHASE: letters that only the thinner of two close genomes has go back into the graph (on for --meta)
    I("TESSERACT_STRAIN_BAR", 2, kIntMax),                           // with STRAIN_PHASE: how many times likelier than all else a pairing has to be, 100 by default (20 in the bold mode)
    I("TESSERACT_STRAIN_CHAIN", 0, 1),                               // with STRAIN_PHASE: 1 = two genomes that share k - 1 letters and no word of k meet in a shared piece, too (on for --meta)
    K("TESSERACT_STRAIN_PHASE", Kind::Switch),                       // with CORE_WIRING: two close genomes are followed through a chain of shared pieces by pairs and depth together
    K("TESSERACT_STRAIN_UNEQUAL", Kind::Binary),                     // with STRAIN_PHASE: 1 = how often a shared piece holds more than two genomes is learned with how unequal its arms are; 0 = one share for all pieces of a kind (on for --meta)
    K("TESSERACT_OWN_SHARE", Kind::Switch),                  // own_copy.h, notDeepest(): the letter of the graph stands in a copy where two are shown; how open it is follows from the arm being the deepest of the piece or not
    K("TESSERACT_OWN_COPY", Kind::Switch),                   // the last step: every molecule that leads into a piece shared by several gets its own copy of it in contigs.fasta (own_copy.{h,cpp})
    I("TESSERACT_OWN_COPY_FORKS", 0, 2),                     // with OWN_COPY: a piece where molecules meet at one end only counts as shared, too: its other end leads into a piece that more of them hold, or to nothing. 1 = where the depths show at 100 to 1 that the molecule goes in, 2 = where they make it the more likely one (bold)
    I("TESSERACT_SHARED_FLOW", 0, 2),                        // which molecules pass through a piece that several hold, proven from the flows at 100 to 1 (shared_flow.h), before the resolver; the graph stays as it is. 0 = off (default), 1 = the passes are kept for the steps that join contig ends, 2 = log only
    K("TESSERACT_DEEP_THIN_PATH", Kind::Binary),             // the guard against a thin third path through a core that is split works at any depth (without it: up to about 18,000 templates a pair)
    I("TESSERACT_GAPFILL_DOMINANCE_CAL", 0, 2),              // DC: audit only (any non-zero value): the library-calibrated dominance decision next to the release's
    // ---- end R2 ----
    // ---- RJ: all repeats solved together (repeat_joint.{h,cpp}, resolve.cpp) ----
    I("TESSERACT_REPEAT_JOINT", 0, 2),                       // RJ: repeats solved together from pairs and crossing reads (repeat_joint.cpp); 0 = off (default), 1 = act, 2 = log only
    // ---- end RJ ----
    // ---- RS: a solver for the knots of the graph, asked before the resolver (knot_solver.h, route_knots.{h,cpp}, route_solver.cpp) ----
    I("TESSERACT_ROUTE_SOLVER", 0, 2),                       // the walk through a knot and the turns of its loops; 0 = off, 1 = act where both ends agree at 0.99 (one of the alpha rules), 2 = log only
    I("TESSERACT_ROUTE_LADDER", 0, 2),                       // with TESSERACT_ROUTE_SOLVER: the same question once inside the ladder, at k = 77; 1 = the agreed walks go into the word table of the next step, 2 = log only
    // ---- end RS ----
    // ---- one molecule, one place (one_place.{h,cpp}, assembler.cpp) ----
    I("TESSERACT_ONE_PLACE", 0, 2),                          // the last joining step, on the finished contigs: reads, overlaps and graph roads weighed together, every end has one neighbour; 0 = off (default), 1 = act, 2 = log only
    K("TESSERACT_BARE_OVERLAP_OPEN", Kind::Binary),          // one_place writes no join and no link, and claims nothing against the solver for contig ends, where the text rests on letters that two ends share (road=overlap): in a mixture one in ten of these ties two strains; 0 = off (default), 1 with --meta
    I("TESSERACT_RING_PROOF", 0, 2),                         // a circle whose length is open, since a loop in it turns within the reach of a pair, is written linear (p2_emit.h, oneLength); 0 = off, 1 = act (one of the alpha rules), 2 = log only
    K("TESSERACT_RING_PROOF_ROUTES", Kind::Binary),           // the same question for a circle that the reads closed through several segments of the graph, in the circle they chose
    K("TESSERACT_RING_TIED", Kind::Binary),                  // a circle with a place inside that no read pair ties, while pairs of another text leave and come there, is written linear; needs TESSERACT_MOSAIC and TESSERACT_RING_PROOF
    // ---- end one place ----
    // ---- the solver for contig ends (end_solver.{h,cpp}, end_bridge.{h,cpp}, end_state.{h,cpp}, end_stage.{h,cpp}, assembler.cpp) ----
    I("TESSERACT_END_SOLVER", 0, 2),                         // asked just before one_place: what follows every contig end, by the ways of the graph and by the molecules alone; 0 = off, 1 = act (one of the alpha rules), 2 = log only
    I("TESSERACT_EVIDENCE", 0, 2),                           // with TESSERACT_END_SOLVER: the ends it leaves open, where the graph has no way on, asked with all evidence at once (evidence.h, evidence_stage.h): letters known = join, pairs alone = link with N in the scaffold; 0 = off, 1 = act, 2 = log only
    R("TESSERACT_EVIDENCE_PRICE", 1, 1e9),                   // what a wrong join costs, in ends left open: a join or a link is made when the model counts it right so many times for each time it is wrong; 100 = normal (default), lower = bold: longer contigs, more wrong joins
    K("TESSERACT_END_RELATIVES", Kind::Binary),              // with TESSERACT_END_SOLVER: a join that holds in a part of the sample is given up where its molecules may be those of a relative that the assembly does not hold (end_relatives.h), at the price of TESSERACT_EVIDENCE_PRICE; 0 = off (default), 1 with --meta
    K("TESSERACT_EVIDENCE_DUMP", Kind::Text),                // for measuring: PATH.contigs.fasta, .candidates.tsv, .pairs.tsv, .breaks.tsv and .hangers.tsv: the contigs it was asked about, every candidate with its answer, every pair across two ends, every read that goes on with other letters than its contig, every read that hangs over an end
    // ---- end contig ends ----
    // ---- the second layer (second_layer*.{h,cpp}, assembler.cpp) ----
    I("TESSERACT_SECOND_LAYER", 0, 2),                       // behind the last joining step: every contig end that is still open, asked by three solvers that have to agree; 0 = off, 1 = act (one of the alpha rules), 2 = log only
    K("TESSERACT_LAYER_LAW_GAP", Kind::Binary),              // how usual a distance is, is asked for the distance of the contigs' own ends, by which the law was learned, also where letters are given up at the ends
    K("TESSERACT_LAYER_TRIM_BOTH", Kind::Binary),            // an overlap whose letters are given up at the first contig is the same evidence as one given up at the second
    K("TESSERACT_LAYER_ALL_READS", Kind::Binary),            // how often reads count a run of one letter wrongly, or have a letter too many or too few, is counted over all reads and not over those near the ends alone
    K("TESSERACT_LAYER_FOREIGN", Kind::Binary),              // a read contradicts a join only by letters of its molecule, not by the adapter behind it, and only by more of them than an error explains
    K("TESSERACT_LONE_JUDGED", Kind::Switch),                // where the text rests on one molecule all reads that belong there are heard, also those that contradict it elsewhere (base_certainty.h)
    K("TESSERACT_LAYER_AGREED", Kind::Switch),               // letters that a join leaves open are asked of all reads on the joined text, and written where two molecules agree as surely as on letters elsewhere
    K("TESSERACT_LAYER_GAP_MATES", Kind::Binary),            // a read that stands nowhere while its mate looks out of an end is laid behind that end, and asked who comes next there
    K("TESSERACT_LAYER_GROW", Kind::Binary),                 // an open contig end grows by the letters that a molecule shows behind it whose other mate stands in the contig alone, while each of them is wrong less than once in a hundred times
    K("TESSERACT_LAYER_END_PIECES", Kind::Binary),           // a contig end takes a short piece of the graph with it when a proven join leads into the piece and none out of it
    K("TESSERACT_LAYER_CONFIRM", Kind::Binary),              // what the trial names at the price of a wrong join, at a sure distance, needs of the others only that one of them holds it for more likely right than wrong
    K("TESSERACT_LAYER_DOUBT_ONCE", Kind::Binary),           // that the evidence for a pair of contig ends is false altogether is one doubt of the pair, not one of each of its ends
    K("TESSERACT_LAYER_OUTVOTED", Kind::Binary),             // a pair that the trial leaves open only for a second neighbour or an open order is made when both others name it, each at the full price
    R("TESSERACT_LAYER_BAR", 1, 1e6),                        // what a wrong join costs, in open ends: a join is made when it is wrong less than once in so many times and one; 100 by default. Letters keep the price of 100
    K("TESSERACT_LAYER_SECOND", Kind::Binary),               // a join or link stays open where another end goes on with the same letters and too few molecules say that it is not the main neighbour
    K("TESSERACT_BRIDGE_ALL_READS", Kind::Binary),           // end_bridge.cpp: how many reads have many errors is counted over all reads; every read that errs is kept, of the others only those near an end
    // ---- end second layer ----
    I("TESSERACT_SHORT_PIECES", 0, 1),                       // graph pieces too short for a contig that hold a base no contig shows, written behind the contigs (short_pieces.h)
    K("TESSERACT_SHORT_ERRORS", Kind::Binary),               // of these, the ones that a contig shows but for letters which its reads call misread are left out (error_pieces.h)
    K("TESSERACT_ERROR_ISLANDS", Kind::Binary),              // the same question for the loose pieces of the final graph, before anything is joined; what is an error leaves the graph
    I("TESSERACT_LABEL_READS_ONLY", 0, 1),                   // the depth in names, dp:f: and report counts reads alone, without the constant of the carried contigs (label_depth.h)
    I("TESSERACT_REPLICON_TRUE_DEPTH", 0, 1),                // the plasmid call sees the depth of all reads, those DEEP_NORM left out included (label_depth.h)
    I("TESSERACT_THIN_ORGANISM", 0, 1),                      // the pieces of a second organism, proven and at under a fifth of the depth, go to thin_contigs.fasta (thin_organism.h)
    // ---- OV: overlapping dead ends that disagree (tip_overlap.{h,cpp}, assembler.cpp) ----
    I("TESSERACT_TIP_OVERLAP", 0, 2),                        // OV: two dead ends whose tips overlap with a few differing bases, joined on spanning fragments; 0 = off (default), 1 = decide, 2 = audit only
    // ---- end OV ----
    // ---- TIPS: contig tips judged with base qualities (tip_overlap.{h,cpp}, dropout_bridge.cpp 4c) ----
    I("TESSERACT_LAST_JOINS", 0, 2),                         // tip_overlap: pairs that TIPS leaves open, judged with priors learned from this library's breaks and repeats; needs TESSERACT_TIPS; 0 = off (default), 1 = decide, 2 = audit only
    I("TESSERACT_TIPS", 0, 2),                               // TIPS: overlapping tips that disagree, and reads that cross a dropout without an exact anchor; 0 = off (default), 1 = decide, 2 = audit only
    // ---- end TIPS ----
    // ---- deep pass (flow_cert.{h,cpp}, resolve.cpp) ----
    K("TESSERACT_PEAK_VALLEY", Kind::Binary),                // DEPTH: the coverage mode of a thin library is not walked away from (counter.cpp, chooseCutoff)
    K("TESSERACT_JOIN_LETTERS", Kind::Switch),               // letters that a join leaves open are asked of the reads on the joined text (one_place.h)
    K("TESSERACT_BEST_LETTER", Kind::Binary),                // DEPTH: with THIN_LETTERS: where reads contradict each other, the clearly better one is heard and its letter written (base_certainty.h)
    K("TESSERACT_LETTER_TRUST", Kind::Binary),               // DEPTH: with THIN_LETTERS: what it is worth that a letter is written, and how often two genomes differ, is learned by depth; no fixed number of molecules (base_certainty.h)
    I("TESSERACT_ENDS_LETTERS", 0, 2),                       // with SMALL_LETTERS and END_SOLVER: letters that one molecule shows and none contradicts are read there whatever their chance: 1 = by the solver and EVIDENCE, 2 = by EVIDENCE alone; 0 = only those that are wrong once in 100 at most (end_stage.cpp)
    K("TESSERACT_THIN_LETTERS", Kind::Binary),               // DEPTH: a base on one or two molecules becomes N when their calls, worth what this library says, leave it more than 1 in 101 wrong (base_certainty.cpp)
    I("TESSERACT_THIN_PLACES", 0, 2),                        // DEPTH: the finished records are asked once more where single molecules made them: wrong joins cut, ends of noise and glued-on copies removed (thin_places.h); 0 = off, 1 = act, 2 = log only
    K("TESSERACT_SHARED_ERRORS", Kind::Binary),             // a letter that several reads misread alike is written over before the graph (letter_rates.h)
    K("TESSERACT_JUDGED_MASK", Kind::Binary),               // DEPTH: with ONCE_WORDS, the corrector masks a base where the depth beside it says it was misread, at any depth (correct.h)
    K("TESSERACT_LAST_WITNESS", Kind::Binary),              // DEPTH: with JUDGED_MASK, a hidden letter goes back into the only read that goes across (last_witness.h)
    I("TESSERACT_ONCE_WORDS", 0, 127),                        // DEPTH: rungs up to this k keep words seen once, and the corrector substitutes but never masks; 0 = off
    I("TESSERACT_DEPTH_FLOW", 0, 2),                         // DEPTH: 1 = set the four above when the open ends they heal in this library outweigh the wrong joins and letters they add (depth_flow.h), 2 = log only
    I("TESSERACT_DEEP_FLOW", 0, 2),                          // DEPTH: 1 = reads of a deep molecule of its own are thinned as far as its side branches ask for, 2 = log only (deep_own.h)
    I("TESSERACT_LOCAL_FLOOR", 0, 1),                        // DEPTH: the floor of two reads is asked at each place: lone reads between open ends are kept (weak_kmer.cpp, correct.cpp); 0 = off
    I("TESSERACT_DEEP_PASS", 0, 2),                          // second resolver pass over unitigs too deep for the genome-wide test, joined by flow shares (0 = off, 1 = act, 2 = audit only)
    // ---- v1.8 evaluation-completion flags ----
    // The evaluator's open items (review items 4 to 9). All default OFF and report-only;
    // read through v18::evalRules() (src/v18_flags.h). TESSERACT_EVAL_COMPLETE=1 switches all eight on.
    K("TESSERACT_EVAL_LINK_ALL", Kind::Binary),              // evaluation-4: the linkage pass maps every read, with the unscaled break floors
    K("TESSERACT_EVAL_PARITY_UNKNOWN", Kind::Binary),        // evaluation-4: a stretch with an unmeasured step has "parity unknown", not a parity
    K("TESSERACT_EVAL_R10", Kind::Binary),                   // evaluation-4: census R10 conditions decide REFUTED (break) against FLAGGED for a linkage hit
    K("TESSERACT_EVAL_ARMS", Kind::Binary),                  // evaluation-5: bubble-arm composite junction rows; linkage and core/link rows reconciled
    K("TESSERACT_EVAL_COMPOSITE", Kind::Binary),             // evaluation-6: composite core rows over several unitigs; a pair span must dominate PA and AP
    K("TESSERACT_EVAL_EVENTS", Kind::Binary),                // evaluation-7: rows merged into events in evaluation.tsv, evaluation.events.tsv and the report
    K("TESSERACT_EVAL_GRAPH_NA", Kind::Binary),              // evaluation-8: no refuted number without a graph (n/a); a foreign assembly's graph and paths accepted
    K("TESSERACT_EVAL_GC_FIT_LONG", Kind::Binary),           // evaluation-9: the GC-against-depth fit uses windows of contigs of at least 20 kb
    K("TESSERACT_EVAL_COMPLETE", Kind::Binary),              // all eight evaluation-completion flags on
    // ---- end v1.8 evaluation-completion flags ----
    // ---- v1.8 WP-DM flags ----
    // The decision-matrix engine (decision_matrix.{h,cpp}). Default off: with TESSERACT_DM unset or 0
    // nothing is evaluated and no row is written (invariant I1).
    C("TESSERACT_DM", "0|audit|act"),                        // matrix engine: off, audit (ledger only) or act
    K("TESSERACT_DM_CLASSES", Kind::Text),                   // classes that act (tip,bulge,con,iso,rep,join,gap); the rest only audit
    K("TESSERACT_DM_TABLE", Kind::Text),                     // path of a decision_matrix.tsv replacing the compiled-in table
    C("TESSERACT_DM_LEDGER", "0|sample|full"),               // ledger rows of the matrix (needs TESSERACT_LEDGER=1)
    // ---- end v1.8 WP-DM flags ----
    // ---- v1.8 SC flags ----
    // Self-calibration stage v1 (selfcal.{h,cpp}, strand_evidence.{h,cpp}). Every switch is default
    // OFF: with all of them unset no table is built, no read is scanned and the run is the 1.8
    // integration tree byte for byte. The ratios and the cap are tunables of the strand rules and
    // are read only when one of the switches is on.
    K("TESSERACT_SELFCAL", Kind::Binary),                    // 1 = TESSERACT_STRAND_BUBBLES + _TIPS + _EC together
    C("TESSERACT_STRAND_MODE", "additive|veto"),             // additive (default under SELFCAL): the release/base decision stands, the strand rule only adds ERROR-class removals; veto: veto semantics (a REAL call also keeps what the base removes) on the round-4 gate (measured false-error rate, arm-scale prior), not byte-for-byte round 3
    K("TESSERACT_SELFCAL_DUMP", Kind::Text),                 // DEBUG ONLY: a directory; per rung the gate sample, error-band branches and every strand decision (no effect on the output)
    K("TESSERACT_STRAND_BUBBLES", Kind::Binary),             // bubble arms (popBubbles, bulges, path bulges): strand verdict decides the relative pops
    K("TESSERACT_STRAND_TIPS", Kind::Binary),                // tips: a one-strand tip may go above the tip ratio, a balanced one never by the coverage rule
    K("TESSERACT_STRAND_EC", Kind::Binary),                  // connectors: a one-strand one may go above the bound, a balanced one never by the coverage rule
    K("TESSERACT_STRAND_ABS_VETO", Kind::Binary),            // a balanced arm is also kept against the absolute-cap bubble pop (default: absolute-cap pops are left alone)
    I("TESSERACT_STRAND_CAP", 1, 2000000000LL),              // query-set cap, k-mers per rung (default 4000000)
    R("TESSERACT_STRAND_FLOOR", 0.0, 1.0),                   // ratio at or under which any arm goes whatever its class (default 0.05)
    R("TESSERACT_STRAND_ERR_RATIO", 0.0, 1.0),               // error-class arm popped at ratio <= this (default 0.5)
    R("TESSERACT_STRAND_UND_RATIO", 0.0, 1.0),               // undecided arm popped at ratio <= this (default 0.2)
    R("TESSERACT_STRAND_TIP_CAP", 0.0, 10.0),                // one-strand tip clipped up to this ratio to its sibling (default 0.5)
    R("TESSERACT_STRAND_EC_CAP", 0.0, 1.0),                  // one-strand connector cut up to this ratio to its weaker junction's best sibling (default 0.3)
    // ---- end v1.8 SC flags ----
    // ---- v1.8 SC ledger flags ----
    // Ledger keys and the decision-matrix audit hooks (ledger.{h,cpp}, dm_audit.{h,cpp}). Default off.
    I("TESSERACT_LEDGER_GZIP_BYTES", 1, 2000000000LL), // gzip decisions.tsv at close when it is larger than this many bytes (default: never)
    K("TESSERACT_DM_OBJECTS", Kind::Binary),                 // with TESSERACT_DM=audit and the ledger on: write dm_objects.tsv(.gz), the sequence of each decided object, for dm_fit.py --ref
    // ---- end v1.8 SC ledger flags ----
    // read by tesseract-eskape, tesseract-klebsiella and tesseract-get-models
    K("TESSERACT_ASM", Kind::External),
    K("TESSERACT_KP_MODEL", Kind::External),
    K("TESSERACT_MODEL_URL", Kind::External),
    K("TESSERACT_TIME", Kind::External),
};

bool startsWithSpace(const char* v) { return std::isspace(static_cast<unsigned char>(*v)) != 0; }

bool parseInteger(const char* v, long long lo, long long hi, long long& out, std::string& why) {
    if (!*v) { why = "empty value"; return false; }
    if (startsWithSpace(v)) { why = "leading whitespace"; return false; }
    errno = 0;
    char* end = nullptr;
    const long long x = std::strtoll(v, &end, 10);
    if (end == v || *end != '\0') { why = "not a base-10 integer"; return false; }
    if (errno == ERANGE) { why = "out of range"; return false; }
    if (x < lo || x > hi) { why = "out of range"; return false; }
    out = x;
    return true;
}

std::string shortest(double x) {
    char buf[64];
    for (int p = 1; p <= 17; ++p) {
        std::snprintf(buf, sizeof buf, "%.*g", p, x);
        if (std::strtod(buf, nullptr) == x) break;
    }
    return buf;
}

bool isChoice(const char* words, const char* v, long long lo = 0, long long hi = -1,
              double rlo = 0.0, double rhi = -1.0) {
    const size_t n = std::strlen(v);
    if (n == 0) return false;
    for (const char* p = words; *p;) {
        const char* bar = std::strchr(p, '|');
        const size_t len = bar ? static_cast<size_t>(bar - p) : std::strlen(p);
        if (len == n && std::strncmp(p, v, n) == 0 && !(len == 1 && *p == '~')) return true;
        if (len == 1 && *p == '#' && lo <= hi) {   // an integer in [lo, hi]
            long long x = 0;
            std::string whyNot;
            if (parseInteger(v, lo, hi, x, whyNot)) return true;
        }
        if (len == 1 && *p == '~' && rlo <= rhi && !startsWithSpace(v)) {   // a number in [rlo, rhi]
            char* end = nullptr;
            const double x = std::strtod(v, &end);
            if (end != v && *end == '\0' && std::isfinite(x) && x >= rlo && x <= rhi) return true;
        }
        if (!bar) break;
        p = bar + 1;
    }
    return false;
}

const Spec& lookup(const char* name, std::initializer_list<Kind> kinds, const char* reader) {
    const Spec* s = find(name);
    if (!s) {
        std::fprintf(stderr, "internal error: %s is read through env::%s but is not in the "
                             "flag table (src/envflags.cpp)\n", name, reader);
        std::abort();
    }
    for (Kind k : kinds)
        if (s->kind == k) return *s;
    std::fprintf(stderr, "internal error: %s is a %s flag but is read through env::%s\n",
                 name, kindName(s->kind), reader);
    std::abort();
}

std::string errorLine(const Spec& s, const char* v, const std::string& why) {
    return "error: " + std::string(s.name) + "='" + v + "' is not valid: " + why;
}

[[noreturn]] void reject(const Spec& s, const char* v, const std::string& why) {
    std::fflush(stdout);
    std::fprintf(stderr, "%s\n", errorLine(s, v, why).c_str());
    std::exit(2);
}

Parsed parsedOrExit(const Spec& s, const char* v) {
    Parsed p;
    std::string why;
    if (!parse(s, v, p, why)) reject(s, v, why);
    return p;
}

}  // namespace

const char* kindName(Kind k) {
    switch (k) {
        case Kind::Integer:  return "integer";
        case Kind::Real:     return "real";
        case Kind::Switch:   return "switch";
        case Kind::Binary:   return "binary";
        case Kind::Presence: return "presence";
        case Kind::One:      return "one";
        case Kind::Text:     return "text";
        case Kind::Choice:   return "choice";
        case Kind::External: return "external";
    }
    return "?";
}

const Spec* table(std::size_t& count) {
    count = sizeof(kTable) / sizeof(kTable[0]);
    return kTable;
}

const Spec* find(const char* name) {
    if (!name) return nullptr;
    for (const Spec& s : kTable)
        if (std::strcmp(s.name, name) == 0) return &s;
    return nullptr;
}

bool parse(const Spec& s, const char* v, Parsed& out, std::string& why) {
    out = Parsed();
    if (!v) { why = "no value"; return false; }
    switch (s.kind) {
        case Kind::Integer:
            if (!parseInteger(v, s.ilo, s.ihi, out.i, why)) {
                why += " (expected a base-10 integer in [" + std::to_string(s.ilo) + ", " +
                       std::to_string(s.ihi) + "])";
                return false;
            }
            out.canonical = std::to_string(out.i);
            return true;
        case Kind::Real: {
            const std::string expect = " (expected a finite number in [" + shortest(s.rlo) + ", " +
                                       shortest(s.rhi) + "])";
            if (!*v) { why = "empty value" + expect; return false; }
            if (startsWithSpace(v)) { why = "leading whitespace" + expect; return false; }
            char* end = nullptr;
            const double x = std::strtod(v, &end);   // atof(v) is defined as this call
            if (end == v || *end != '\0') { why = "not a number" + expect; return false; }
            if (!std::isfinite(x)) { why = "not finite" + expect; return false; }
            if (x < s.rlo || x > s.rhi) { why = "out of range" + expect; return false; }
            out.r = x;
            out.canonical = shortest(x);
            return true;
        }
        case Kind::Switch: {
            long long x = 0;
            if (!parseInteger(v, kIntMin, kIntMax, x, why)) {
                why += " (expected an integer: 0 = off, any other value = on)";
                return false;
            }
            out.i = x;
            out.on = x != 0;
            out.canonical = std::to_string(x) + (out.on ? " (on)" : " (off)");
            return true;
        }
        case Kind::Binary:
            if (std::strcmp(v, "0") == 0) { out.on = false; out.canonical = "0 (off)"; return true; }
            if (std::strcmp(v, "1") == 0) { out.on = true; out.canonical = "1 (on)"; return true; }
            why = "expected exactly 0 or 1";
            return false;
        case Kind::One:
            if (std::strcmp(v, "1") == 0) { out.on = true; out.canonical = "1 (on)"; return true; }
            why = "expected exactly 1 (any setting turns this on; unset it to turn it off)";
            return false;
        case Kind::Presence:
            out.on = true;
            out.canonical = std::string(v) + " (set)";
            return true;
        case Kind::Text:
        case Kind::External:
            out.canonical = v;
            return true;
        case Kind::Choice:
            if (!isChoice(s.choices, v, s.ilo, s.ihi, s.rlo, s.rhi)) {
                why = std::string("expected one of ") + s.choices;
                if (s.ilo <= s.ihi && std::strchr(s.choices, '#'))
                    why += " (# = a base-10 integer in [" + std::to_string(s.ilo) + ", " +
                           std::to_string(s.ihi) + "])";
                if (s.rlo <= s.rhi && std::strchr(s.choices, '~'))
                    why += " (~ = a finite number in [" + shortest(s.rlo) + ", " +
                           shortest(s.rhi) + "])";
                return false;
            }
            out.canonical = v;
            return true;
    }
    why = "unknown kind";
    return false;
}

long long integer(const char* name, long long def) {
    const Spec& s = lookup(name, {Kind::Integer}, "integer");
    const char* v = std::getenv(name);
    return v ? parsedOrExit(s, v).i : def;
}

double real(const char* name, double def) {
    const Spec& s = lookup(name, {Kind::Real}, "real");
    const char* v = std::getenv(name);
    return v ? parsedOrExit(s, v).r : def;
}

bool on(const char* name, bool def) {
    const Spec& s = lookup(name, {Kind::Switch, Kind::Binary}, "on");
    const char* v = std::getenv(name);
    return v ? parsedOrExit(s, v).on : def;
}

bool present(const char* name) {
    const Spec& s = lookup(name, {Kind::Presence, Kind::One}, "present");
    const char* v = std::getenv(name);
    return v ? parsedOrExit(s, v).on : false;
}

const char* text(const char* name) {
    const Spec& s = lookup(name, {Kind::Text, Kind::Choice}, "text");
    const char* v = std::getenv(name);
    if (v) parsedOrExit(s, v);
    return v;
}

bool isSet(const char* name) {
    if (!find(name)) {
        std::fprintf(stderr, "internal error: %s is read through env::isSet but is not in the "
                             "flag table (src/envflags.cpp)\n", name);
        std::abort();
    }
    return std::getenv(name) != nullptr;
}

int validateEnvironment(std::FILE* log) {
    std::vector<std::pair<std::string, std::string>> lines, errors;
    for (char** e = ::environ; e && *e; ++e) {
        if (std::strncmp(*e, "TESSERACT_", 10) != 0) continue;
        const char* eq = std::strchr(*e, '=');
        const std::string name = eq ? std::string(*e, static_cast<size_t>(eq - *e)) : std::string(*e);
        const char* value = eq ? eq + 1 : "";
        const Spec* s = find(name.c_str());
        if (!s) {
            lines.push_back({name, "[config] warning: " + name +
                                   " is set but is not a TesserACT flag; it has no effect"});
            continue;
        }
        if (s->kind == Kind::External) continue;
        Parsed p;
        std::string why;
        if (!parse(*s, value, p, why)) {
            errors.push_back({name, errorLine(*s, value, why)});
            continue;
        }
        lines.push_back({name, "[config] " + name + "=" + p.canonical});
    }
    if (!errors.empty()) {
        ::steady::sort(errors.begin(), errors.end());
        for (const auto& l : errors) std::fprintf(log, "%s\n", l.second.c_str());
        std::fflush(log);
        return 2;
    }
    ::steady::sort(lines.begin(), lines.end());
    for (const auto& l : lines) std::fprintf(log, "%s\n", l.second.c_str());
    std::fflush(log);
    return 0;
}

std::vector<SetVariable> setVariables() {
    std::vector<SetVariable> out;
    for (char** e = ::environ; e && *e; ++e) {
        if (std::strncmp(*e, "TESSERACT_", 10) != 0) continue;
        const char* eq = std::strchr(*e, '=');
        SetVariable v;
        v.name = eq ? std::string(*e, static_cast<size_t>(eq - *e)) : std::string(*e);
        v.value = eq ? std::string(eq + 1) : std::string();
        if (const Spec* s = find(v.name.c_str())) {
            v.registered = true;
            v.kind = kindName(s->kind);
            Parsed p;
            std::string why;
            v.valid = parse(*s, v.value.c_str(), p, why);
            v.canonical = v.valid ? p.canonical : why;
        }
        out.push_back(v);
    }
    ::steady::sort(out.begin(), out.end(), [](const SetVariable& a, const SetVariable& b) { return a.name < b.name; });
    return out;
}

}}  // namespace ts::env
