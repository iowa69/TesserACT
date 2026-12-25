// FILE repeat_wiring.h PART 1/1 LINES 1-255
#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#ifdef TS_WIRING_WITH_TANDEM
#include "tandem_cert.h"
#endif

namespace ts {
namespace wiring {

// Direction in which empirical calibration is allowed to move a parameter from its prior.
enum class ShrinkDirection {
    Both,
    UpOnly,
    DownOnly,
};

// Self-calibrated parameter with conjugate-style shrinkage toward `prior` and directional limit.
// With no control data (n <= 0), value() returns `prior` exactly.
struct Calibrated {
    double prior = 0.0;
    double n0 = 1.0;
    double estimate = 0.0;
    double n = 0.0;
    ShrinkDirection direction = ShrinkDirection::Both;
    double min_val = -std::numeric_limits<double>::infinity();
    double max_val = std::numeric_limits<double>::infinity();

    double value() const noexcept {
        if (!(n > 0.0)) return prior;
        const double denom = n0 + n;
        double shrunk = denom > 0.0 ? (n0 * prior + n * estimate) / denom : prior;
        if (direction == ShrinkDirection::UpOnly && shrunk < prior) shrunk = prior;
        if (direction == ShrinkDirection::DownOnly && shrunk > prior) shrunk = prior;
        if (shrunk < min_val) shrunk = min_val;
        if (shrunk > max_val) shrunk = max_val;
        return shrunk;
    }
};

// One independent evidence channel (read threads, templates, wrap pairs, end links).
// Each molecule appears in at most one channel. Arrays are row-major (rows x cols).
struct Channel {
    int rows = 0;
    int cols = 0;
    std::vector<double> counts;       // M_ij >= 0 (may be non-integer after duplicate deflation)
    std::vector<double> opportunity;  // o_ij > 0 on observed cells
    std::vector<uint8_t> observed;    // explicit boolean mask (0/1); never inferred from indices

    Calibrated mean{10.0, 0.0, 0.0, 0.0, ShrinkDirection::Both, 1e-12, 1e12};
    Calibrated rho{20.0, 10.0, 0.0, 0.0, ShrinkDirection::Both, 0.5, 20.0};
    Calibrated eta{0.02, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 1e-6, 0.5};
    int control_windows = 0;          // must be >= settings.min_control_windows

    double cost = 1.0;                // relative cost of acquiring more reads in this channel
    double other_count = 0.0;         // reads through R whose flanks match no graph neighbour
    double other_opportunity = 0.0;   // > 0 enables hidden-copy likelihood on other_count

    size_t idx(int r, int c) const noexcept {
        return static_cast<size_t>(r) * static_cast<size_t>(cols) + static_cast<size_t>(c);
    }
};

// Links an exit column and an entry row that are the two ends of one repeat-flanked body.
struct BodyPair {
    int entry = -1;  // row index where body re-enters repeat R
    int exit = -1;   // column index where body leaves repeat R
};

// Optional census of reads matching R with 1..3 substitutions (unseen variant-copy hypothesis).
struct NearMatchData {
    bool present = false;
    double exact_reads = 0.0;
    double near_reads = 0.0;
    Calibrated near_rate{0.005, 10.0, 0.0, 0.0, ShrinkDirection::Both, 1e-9, 0.5};
    int control_windows = 0;
    double empirical_p = 1.0;  // empirical control-window tail p-value, if available (< 1.0)
};

// Optional calibrated log(B / R) depth ratio for tandem / loop-rival queries.
struct DepthRatioData {
    bool present = false;
    double ratio = 0.0;
    double center = 0.0;
    double sd = 0.0;
    std::vector<double> control_devs;  // control (log ratio - center) values
};

// Pure problem description for a repeat core, tandem array, or loop rival.
struct Region {
    std::vector<double> entry_depths;   // size R; normalized copy-number depth (<= 0 if unmeasured/sink)
    std::vector<double> exit_depths;    // size K; normalized copy-number depth (<= 0 if unmeasured/sink)
    double core_depth = 0.0;            // normalized depth of repeat core R (<= 0 if unmeasured)

    std::vector<uint8_t> entry_is_sink; // empty or size R; at most one sink row
    std::vector<uint8_t> exit_is_sink;  // empty or size K; at most one sink column
    std::vector<BodyPair> bodies;       // body classes; bodies[0] is the queried body for tandem/loop
    std::vector<Channel> channels;

    int target_entry = 0;               // queried entry for solveCore()
    int target_exit = 0;                // queried exit for solveCore()

    // Optional per-branch copy bounds (empty or size R/K; negative means default).
    std::vector<int> entry_min_copies;
    std::vector<int> entry_max_copies;
    std::vector<int> exit_min_copies;
    std::vector<int> exit_max_copies;
    int min_total_copies = 1;
    int max_total_copies = 0;           // 0 means use settings.c_max

    // Optional explicit attaching molecule counts per side (negative means infer from channels).
    double entry_side_support = -1.0;
    double exit_side_support = -1.0;

    NearMatchData near_match;
    DepthRatioData depth_ratio;

    int numEntries() const noexcept { return static_cast<int>(entry_depths.size()); }
    int numExits() const noexcept { return static_cast<int>(exit_depths.size()); }
};

enum class SolverMode {
    Auto,
    ForceDP,
    ForceEnum,
};

struct Settings {
    double lambda = 100.0;
    int c_max = 12;
    int max_tandem_n = 12;
    int min_control_windows = 30;

    uint64_t max_col_states = 65536ULL;
    uint64_t max_dp_steps = 20000000ULL;
    uint64_t max_enumerated_tables = 50000ULL;

    Calibrated w{0.15, 50.0, 0.0, 0.0, ShrinkDirection::UpOnly, 0.0, 0.99};
    Calibrated sigma{0.21, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 1e-3, 5.0};
    Calibrated eps_circ{0.01, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 0.0, 0.49};
    Calibrated variant_prior{0.05, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 0.0, 0.5};

    double fit_p_threshold = 0.01;
    double reads_only_floor = 0.90;
    double depth_odds_cap = 10.0;
    double min_attach_total = 4.0;
    double min_attach_side = 1.0;

    SolverMode solver_mode = SolverMode::Auto;
};

struct SizeEstimate {
    uint64_t col_states = 0;
    uint64_t dp_steps = 0;
    uint64_t enumerated_tables = 0;
    bool overflow = false;
    bool over_cap = false;
};

enum class Status {
    Commit,
    Contradict,
    Undecided,
    NotCalibrated,
    RefusedSize,
    BadInput,
};

struct StateSummary {
    int total_copies = 0;
    std::vector<int> row_copies;
    std::vector<int> col_copies;
    std::vector<int> map_table;   // row-major R x K MAP wiring table in this (C, r, c) state
    double posterior = 0.0;
    int tandem_n = -1;
};

struct FitReport {
    std::vector<double> channel_total_p;
    double balance_p = 1.0;
    double core_depth_p = 1.0;
    double ratio_p = 1.0;
    double near_p = 1.0;
    double fisher_p = 1.0;
    double attaching_total = 0.0;
    double attaching_entry_side = 0.0;
    double attaching_exit_side = 0.0;
    bool passed = false;
};

struct Result {
    Status status = Status::Undecided;
    double posterior_j = 0.0;
    double posterior_reads_only = 0.0;
    double posterior_variant = 0.0;
    double posterior_hidden_copy = 0.0;

    std::vector<double> posterior_n;  // tandem / loop-rival posterior over n = 0..max_tandem_n
    int best_n = -1;

    // Posterior edge marginals in caller's original (R x K) row/column indexing.
    std::vector<double> edge_expected;
    std::vector<double> edge_present_prob;
    std::vector<double> edge_exclusive_prob;

    StateSummary best_state;
    StateSummary second_state;
    FitReport fit;

    // For UNDECIDED regions: channel index minimizing expected posterior loss per unit cost.
    int recommended_channel = -1;
    std::vector<double> channel_expected_loss_reduction;

    const char* reason = "";
};

SizeEstimate estimateSize(const Region& region, const Settings& settings = Settings{});

// Core repeat query: J = (a[target_entry][target_exit] == r[target_entry] == c[target_exit] > 0).
Result solveCore(const Region& region, const Settings& settings = Settings{});

// Tandem array query: A R (B R)^n E with flat prior on n in 0..settings.max_tandem_n.
Result solveTandem(const Region& region, const Settings& settings = Settings{});

// Loop rival query: J = "no second copy" (body copies n == 0) vs n >= 1.
Result solveLoopRival(const Region& region, const Settings& settings = Settings{});

// Exact joint posterior probability that ALL listed cells hold (a_ij = r_i = c_j > 0) together.
// Any negative value (-1.0) means no answer (bad input, missing calibration, or size refusal).
// Incompatible cells return 0.0.
double jointEvent(const Region& region, const std::vector<std::pair<int, int>>& cells,
                  const Settings& settings = Settings{});

// Exact single-trail share det(L) / prod_{c_v > 0} c_v for a wiring table and body list.
double singleTrailShare(int num_rows, int num_cols, const std::vector<int>& row_copies,
                        const std::vector<int>& col_copies, const std::vector<int>& table,
                        const std::vector<BodyPair>& bodies);

// Pure self-calibration estimators (every estimator returns its prior exactly on empty data).
struct RateCalibration {
    Calibrated mean;
    Calibrated rho;
    int windows = 0;
};

RateCalibration calibrateChannelRate(
    const std::vector<double>& window_counts,
    const Calibrated& prior_mean = Calibrated{10.0, 0.0, 0.0, 0.0, ShrinkDirection::Both, 1e-12, 1e12},
    const Calibrated& prior_rho = Calibrated{20.0, 10.0, 0.0, 0.0, ShrinkDirection::Both, 0.5, 20.0},
    const std::vector<double>& window_depths = {});

Calibrated calibrateNoiseEta(
    const std::vector<std::pair<double, double>>& stray_and_carried,
    const Calibrated& prior_eta = Calibrated{0.02, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 1e-6, 0.5});

struct KnownWiringControl {
    Region region;
    std::vector<int> row_copies;
    std::vector<int> col_copies;
    std::vector<int> table;
};

Calibrated calibrateContaminationW(
    const std::vector<KnownWiringControl>& controls, const Settings& settings = Settings{},
    const Calibrated& prior_w = Calibrated{0.15, 50.0, 0.0, 0.0, ShrinkDirection::UpOnly, 0.0, 0.99});

Calibrated calibrateDepthSigma(
    const std::vector<double>& control_depths,
    const Calibrated& prior_sigma = Calibrated{0.21, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 1e-3, 5.0});

Calibrated calibrateEpsCirc(
    int total_controls, int circle_controls,
    const Calibrated& prior_eps = Calibrated{0.01, 30.0, 0.0, 0.0, ShrinkDirection::UpOnly, 0.0, 0.49});

#ifdef TS_WIRING_WITH_TANDEM
// Side-by-side adapter translating tandem::Evidence into a Region and enforcing every decide() gate.
tandem::Verdict decideWired(const tandem::Evidence& evidence,
                            const tandem::Params& params = tandem::Params{});
#endif

}  // namespace wiring
}  // namespace ts
