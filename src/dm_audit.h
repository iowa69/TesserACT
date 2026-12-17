// The decision-matrix engine in AUDIT mode (v1.8, DECISION_MATRIX.md section 3.3; TESSERACT_DM=audit).
//
// At every decision point of graph simplification and of the resolver, the hook builds the feature
// vector of the decided object, asks dm::Engine::decide what each matrix cell says, and the engine
// writes one ledger row with the cell id and the verdict (rule "dm:<cell>", reason
// "cell=...;mode=audit;binding=0;acted=0;nominal=...;obj_key=...;f:<features>"). It NEVER changes a
// decision: nothing here returns a value the caller reads, and in audit mode a Decision is never
// binding (the engine is initialised with mode Audit whatever TESSERACT_DM says: "act" is reported
// and run as audit, because no hook executes a verdict yet). contigs.fasta, the GFA and every other
// output are byte-identical with the audit on or off (tests/test_dm_audit.cpp, tests/check_flags.sh).
//
// Off (TESSERACT_DM unset or 0, or TESSERACT_LEDGER off): on() is false, one relaxed load, and the
// hooks return before building anything. The audit writes through the ledger, so it needs
// TESSERACT_LEDGER=1; with the ledger off it stays off and says so. The volume of its rows follows
// TESSERACT_DM_LEDGER (sample | full; "0" counts the cells only).
//
// Files, next to decisions.tsv:
//   decisions.dm_cells.tsv   cell, fired, acted, demoted: how often each cell matched (always, when on)
//   dm_objects.tsv(.gz)      with TESSERACT_DM_OBJECTS=1: one row per object a ledger row was written for,
//                            keyed by obj_key: class, k, length and the sequence(s) scripts/dm_fit.py
//                            aligns to a reference or to long reads to label the decision
//                            (columns obj_key class k len_bp seq_a seq_b; a graph object has seq_a only, a
//                            join has the two flanks, each read toward / away from the junction)
//
// The features each hook can fill are listed with the hook (graph_dm.cpp, resolve.cpp). A feature a
// hook cannot compute stays NaN, and a matrix row that needs it does not match: the engine's
// unknown / guard_unknown fields in the reason say which.
#pragma once

#include <atomic>
#include <cstdint>
#include <functional>
#include <string>
#include <string_view>

#include "decision_matrix.h"

namespace ts {
namespace dmaudit {

namespace detail {
extern std::atomic<bool> gOn;
}  // namespace detail

// True between a successful open() and close().
inline bool on() { return detail::gOn.load(std::memory_order_relaxed); }

// Starts the audit of one run: reads TESSERACT_DM*, builds the engine (the compiled-in matrix or
// TESSERACT_DM_TABLE). Call after ledger::open(). Returns true when the audit is live. `notice`
// receives one line to print ("" when TESSERACT_DM is unset or 0). An unusable table, a ledger that
// is off, and the unwired "act" mode are notices, never failures of the run.
bool open(const std::string& outDir, std::string* notice = nullptr);

// Writes decisions.dm_cells.tsv, flushes and (above TESSERACT_LEDGER_GZIP_BYTES) compresses
// dm_objects.tsv, turns the audit off. Returns a one-line summary ("" when it was off). Safe twice.
std::string close();

const dm::Engine& engine();

// The run's length bounds for read length `readLength` and rung `k` (TesserACT's present grid).
dm::Bounds boundsFor(int readLength, int k);

// What is stored for an object of a written row: one sequence (graph object) or two flanks (join).
struct ObjectSeq {
    std::string a, b;
};

// Evaluates one decision of class `c`. Returns the engine's Decision, which a hook must ignore.
// `seqs` is called only when the ledger row is written, the objects file is on and the key has not
// been stored yet.
// `bounds`, when given, replaces the default grid (the resolver passes its own tie ratio and insert
// quantiles).
dm::Decision decide(dm::Class c, const dm::Features& f, int readLength, const dm::Context& ctx,
                    const std::function<ObjectSeq()>& seqs = nullptr, const dm::Bounds* bounds = nullptr);

// One GAP decision (class GAP) of a join-like site that has two ends and a key: the overlap closer,
// the dropout bridge, the scaffold gap filler. `what` names it in the reason ("gapclose", "dropout",
// "gapfill"); `decision` is what the 1.7 code did (accept / refuse). Ignore the result.
dm::Decision gap(const char* what, int k, int readLength, long long a, int ea, long long b, int eb,
                 std::uint64_t key, const char* decision, const dm::Features& f,
                 const std::function<ObjectSeq()>& seqs = nullptr);

// The matrix class that decides a graph-simplification rule of the ledger ("tip", "bubble", "ec_order",
// "local_weak", ...). False for rules that are not decisions of the matrix (arm_core, ...).
bool classOfRule(std::string_view rule, dm::Class& out);

// Fills strand_bal / strand_n / strand_bf / strand_kept from a ledger reason that carries a
// selfcal::Call::note() ("strand n=12;minor=0.417;kept_minor=0.480;bf=35"). False when it has none.
bool strandFromReason(std::string_view reason, dm::Features& f);

// Number of objects written to dm_objects.tsv so far (0 when off), for tests.
std::size_t objectsWritten();

}  // namespace dmaudit
}  // namespace ts
