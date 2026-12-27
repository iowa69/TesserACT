// FILE repeat_wiring.cpp PART 1/6 LINES 1-244
#include "repeat_wiring.h"
#include "steady_sort.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ts {
namespace wiring {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kLogEps = 1e-300;
constexpr double kLog2 = 0.693147180559945309417232121458176568;
constexpr double kInvSqrt2 = 0.707106781186547524400844362104849039;

uint64_t satAdd(uint64_t a, uint64_t b, bool& overflow) noexcept {
    if (a > std::numeric_limits<uint64_t>::max() - b) {
        overflow = true;
        return std::numeric_limits<uint64_t>::max();
    }
    return a + b;
}

uint64_t satMul(uint64_t a, uint64_t b, bool& overflow) noexcept {
    if (a == 0 || b == 0) return 0;
    if (a > std::numeric_limits<uint64_t>::max() / b) {
        overflow = true;
        return std::numeric_limits<uint64_t>::max();
    }
    return a * b;
}

bool isFiniteNonNeg(double x) noexcept { return std::isfinite(x) && x >= 0.0; }
bool isFinitePos(double x) noexcept { return std::isfinite(x) && x > 0.0; }

double logAddExp(double a, double b) noexcept {
    if (a == -kInf) return b;
    if (b == -kInf) return a;
    if (a < b) std::swap(a, b);
    const double diff = b - a;
    if (diff < -745.0) return a;
    return a + std::log1p(std::exp(diff));
}

double logSumExp(const std::vector<double>& vals) noexcept {
    double top = -kInf;
    for (double x : vals) {
        if (x > top) top = x;
    }
    if (top == -kInf) return -kInf;
    double sum = 0.0;
    for (double x : vals) {
        if (x != -kInf) sum += std::exp(x - top);
    }
    return top + std::log(sum);
}

double logFact(int n) noexcept {
    if (n <= 1) return 0.0;
    static constexpr std::array<double, 21> kTable = {
        0.0,
        0.0,
        0.69314718055994530942,
        1.79175946922805500081,
        3.17805383034794561965,
        4.78749174278204599425,
        6.57925121201010099506,
        8.52516136106541430017,
        10.60460290274525022842,
        12.80182748008146961121,
        15.10441257307551529523,
        17.50230784587388583929,
        19.98721449566188614952,
        22.55216385312342288557,
        25.19122118273868150009,
        27.89927138384089156609,
        30.67186010608067280376,
        33.50507345013688888401,
        36.39544520803305357622,
        39.33988418719949403622,
        42.33561646075348502966,
    };
    if (n < static_cast<int>(kTable.size())) return kTable[static_cast<size_t>(n)];
    return std::lgamma(static_cast<double>(n) + 1.0);
}

double normalTwoSided(double z) noexcept {
    if (!std::isfinite(z)) return 0.0;
    return std::min(1.0, std::erfc(std::fabs(z) * kInvSqrt2));
}

// Regularized incomplete beta I_x(a, b) via Lentz's continued fraction.
double regIncompleteBeta(double x, double a, double b) noexcept {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const double bt = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                               a * std::log(x) + b * std::log1p(-x));
    const bool flip = x >= (a + 1.0) / (a + b + 2.0);
    const double xx = flip ? (1.0 - x) : x;
    const double aa = flip ? b : a;
    const double bb = flip ? a : b;
    constexpr double kTiny = 1e-300;
    constexpr double kEps = 1e-14;
    const double qab = aa + bb;
    const double qap = aa + 1.0;
    const double qam = aa - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * xx / qap;
    if (std::fabs(d) < kTiny) d = kTiny;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 200; ++m) {
        const double dm = static_cast<double>(m);
        const double m2 = 2.0 * dm;
        double num = dm * (bb - dm) * xx / ((qam + m2) * (aa + m2));
        d = 1.0 + num * d;
        if (std::fabs(d) < kTiny) d = kTiny;
        c = 1.0 + num / c;
        if (std::fabs(c) < kTiny) c = kTiny;
        d = 1.0 / d;
        h *= d * c;
        num = -(aa + dm) * (qab + dm) * xx / ((aa + m2) * (qap + m2));
        d = 1.0 + num * d;
        if (std::fabs(d) < kTiny) d = kTiny;
        c = 1.0 + num / c;
        if (std::fabs(c) < kTiny) c = kTiny;
        d = 1.0 / d;
        const double delta = d * c;
        h *= delta;
        if (std::fabs(delta - 1.0) < kEps) break;
    }
    const double res = std::min(1.0, std::max(0.0, bt * h / aa));
    return flip ? (1.0 - res) : res;
}

// Two-sided tail of Gamma-Poisson (negative binomial) with gamma shape r and mean m.
double countTwoSided(double c, double r, double m) noexcept {
    if (!(m > 0.0) || !(r > 0.0) || !std::isfinite(c)) return 1.0;
    const long n = std::max(0L, std::lround(c));
    const double q = m / (r + m);
    if (n <= 2000L) {
        double logp = r * std::log1p(-q);
        double lower = 0.0;
        double below = 0.0;
        for (long k = 0; k <= n; ++k) {
            const double pk = std::exp(logp);
            lower += pk;
            if (k < n) below += pk;
            logp += std::log((static_cast<double>(k) + r) / (static_cast<double>(k) + 1.0)) + std::log(q);
        }
        return std::min(1.0, std::max(0.0, 2.0 * std::min(lower, 1.0 - below)));
    }
    const double p_le = regIncompleteBeta(1.0 - q, r, static_cast<double>(n) + 1.0);
    const double p_lt = regIncompleteBeta(1.0 - q, r, static_cast<double>(n));
    return std::min(1.0, std::max(0.0, 2.0 * std::min(p_le, 1.0 - p_lt)));
}

// Two-sided exact binomial tail of a : b under equal rates (0.5).
double splitTwoSided(double a, double b) noexcept {
    if (!isFiniteNonNeg(a) || !isFiniteNonNeg(b)) return 1.0;
    const long n = std::lround(a + b);
    const long k = std::lround(std::min(a, b));
    if (n <= 0L) return 1.0;
    if (n <= 2000L) {
        const double ln_n = std::lgamma(static_cast<double>(n) + 1.0);
        const double ln_half = -static_cast<double>(n) * kLog2;
        double tail = 0.0;
        for (long i = 0; i <= k; ++i) {
            tail += std::exp(ln_n - std::lgamma(static_cast<double>(i) + 1.0) -
                             std::lgamma(static_cast<double>(n - i) + 1.0) + ln_half);
        }
        return std::min(1.0, std::max(0.0, 2.0 * tail));
    }
    const double p_le = regIncompleteBeta(0.5, static_cast<double>(n - k), static_cast<double>(k) + 1.0);
    return std::min(1.0, std::max(0.0, 2.0 * p_le));
}

// Exact upper tail of Poisson(mu): P(X >= c). Sums away from the mode, so terms only shrink.
double poissonUpperTail(double c, double mu) noexcept {
    if (!(mu > 0.0)) return c > 0.0 ? 0.0 : 1.0;
    const long n = std::max(0L, std::lround(c));
    if (n <= 0L) return 1.0;
    const double lmu = std::log(mu);
    const bool upper = static_cast<double>(n) > mu;
    double k = static_cast<double>(upper ? n : n - 1L);
    const double log_first = -mu + k * lmu - std::lgamma(k + 1.0);
    double term = 1.0;
    double sum = 0.0;
    while (term > 1e-18 * sum) {
        sum += term;
        if (upper) {
            k += 1.0;
            term *= mu / k;
        } else {
            if (k <= 0.0) break;
            term *= k / mu;
            k -= 1.0;
        }
    }
    const double part = std::exp(log_first + std::log(sum));
    return std::min(1.0, std::max(0.0, upper ? part : 1.0 - part));
}

// Exact Fisher combination: upper tail of chi^2_{2m}(2x) at x = -sum log p_k.
double fisherCombine(const std::vector<double>& pvals) noexcept {
    if (pvals.empty()) return 1.0;
    double x = 0.0;
    for (double p : pvals) x -= std::log(std::max(p, kLogEps));
    const int m = static_cast<int>(pvals.size());
    if (x <= 0.0) return 1.0;
    double log_term = -x;
    double log_sum = log_term;
    for (int j = 1; j < m; ++j) {
        log_term += std::log(x) - std::log(static_cast<double>(j));
        log_sum = logAddExp(log_sum, log_term);
    }
    return std::min(1.0, std::max(0.0, std::exp(log_sum)));
}

}  // namespace

double singleTrailShare(int num_rows, int num_cols, const std::vector<int>& row_copies,
                        const std::vector<int>& col_copies, const std::vector<int>& table,
                        const std::vector<BodyPair>& bodies) {
    if (num_rows <= 0 || num_cols <= 0) return 0.0;
    if (static_cast<int>(row_copies.size()) != num_rows ||
        static_cast<int>(col_copies.size()) != num_cols ||
        table.size() != static_cast<size_t>(num_rows) * static_cast<size_t>(num_cols)) {
        return 0.0;
    }
    std::vector<BodyPair> active;
    active.reserve(bodies.size());
    int max_c = 0;
    for (const BodyPair& bp : bodies) {
        if (bp.entry < 0 || bp.entry >= num_rows || bp.exit < 0 || bp.exit >= num_cols) return 0.0;
        const int cv = col_copies[static_cast<size_t>(bp.exit)];
        if (cv != row_copies[static_cast<size_t>(bp.entry)] || cv < 0) return 0.0;
        if (cv > 0) {
            active.push_back(bp);
            if (cv > max_c) max_c = cv;
        }
    }
    const int m = static_cast<int>(active.size());
    if (m == 0) return 1.0;
    if (m == 1) {
        const int cv = col_copies[static_cast<size_t>(active[0].exit)];
        const int a_self = table[static_cast<size_t>(active[0].entry) * static_cast<size_t>(num_cols) +
                                 static_cast<size_t>(active[0].exit)];
        const double share = static_cast<double>(cv - a_self) / static_cast<double>(cv);
        return std::min(1.0, std::max(0.0, share));
    }
    double denom = 1.0;
    for (int u = 0; u < m; ++u) denom *= static_cast<double>(col_copies[static_cast<size_t>(active[u].exit)]);

    // Exact Bareiss integer determinant when guaranteed free of int64 overflow.
    if (m <= 5 && max_c <= 16) {
        std::vector<std::vector<int64_t>> mat(static_cast<size_t>(m), std::vector<int64_t>(static_cast<size_t>(m), 0));
        for (int u = 0; u < m; ++u) {
            for (int v = 0; v < m; ++v) {
                const int a_uv = table[static_cast<size_t>(active[u].entry) * static_cast<size_t>(num_cols) +
                                       static_cast<size_t>(active[v].exit)];
                mat[static_cast<size_t>(u)][static_cast<size_t>(v)] =
                    (u == v ? static_cast<int64_t>(col_copies[static_cast<size_t>(active[u].exit)]) : 0) -
                    static_cast<int64_t>(a_uv);
            }
        }
        int64_t sign = 1;
        int64_t prev = 1;
        for (int k = 0; k < m; ++k) {
            const size_t ku = static_cast<size_t>(k);
            if (mat[ku][ku] == 0) {
                int piv = -1;
                for (int i = k + 1; i < m; ++i) {
                    if (mat[static_cast<size_t>(i)][ku] != 0) { piv = i; break; }
                }
                if (piv < 0) return 0.0;
                std::swap(mat[ku], mat[static_cast<size_t>(piv)]);
                sign = -sign;
            }
            const int64_t pk = mat[ku][ku];
            for (int i = k + 1; i < m; ++i) {
                const size_t iu = static_cast<size_t>(i);
                for (int j = k + 1; j < m; ++j) {
                    const size_t ju = static_cast<size_t>(j);
                    mat[iu][ju] = (pk * mat[iu][ju] - mat[iu][ku] * mat[ku][ju]) / prev;
                }
                mat[iu][ku] = 0;
            }
            prev = pk;
        }
        const int64_t det = sign * mat[static_cast<size_t>(m - 1)][static_cast<size_t>(m - 1)];
        return std::min(1.0, std::max(0.0, static_cast<double>(det) / denom));
    }

    // Partial-pivoting Gaussian elimination in long double; L is an M-matrix so det(L) >= 0.
    std::vector<std::vector<long double>> mat(static_cast<size_t>(m),
                                              std::vector<long double>(static_cast<size_t>(m), 0.0L));
    for (int u = 0; u < m; ++u) {
        for (int v = 0; v < m; ++v) {
            const int a_uv = table[static_cast<size_t>(active[u].entry) * static_cast<size_t>(num_cols) +
                                   static_cast<size_t>(active[v].exit)];
            mat[static_cast<size_t>(u)][static_cast<size_t>(v)] =
                static_cast<long double>(u == v ? col_copies[static_cast<size_t>(active[u].exit)] : 0) -
                static_cast<long double>(a_uv);
        }
    }
    long double det = 1.0L;
    for (int k = 0; k < m; ++k) {
        const size_t ku = static_cast<size_t>(k);
        int piv = k;
        long double best_abs = std::fabs(mat[ku][ku]);
        for (int i = k + 1; i < m; ++i) {
            const long double v_abs = std::fabs(mat[static_cast<size_t>(i)][ku]);
            if (v_abs > best_abs) { best_abs = v_abs; piv = i; }
        }
        if (best_abs <= 1e-18L) return 0.0;
        if (piv != k) {
            std::swap(mat[ku], mat[static_cast<size_t>(piv)]);
            det = -det;
        }
        const long double pk = mat[ku][ku];
        det *= pk;
        for (int i = k + 1; i < m; ++i) {
            const size_t iu = static_cast<size_t>(i);
            const long double f = mat[iu][ku] / pk;
            for (int j = k + 1; j < m; ++j) {
                mat[iu][static_cast<size_t>(j)] -= f * mat[ku][static_cast<size_t>(j)];
            }
        }
    }
    const double share = static_cast<double>(det / static_cast<long double>(denom));
    return std::min(1.0, std::max(0.0, share));
}
// FILE repeat_wiring.cpp PART 2/6 LINES 245-538
namespace {

enum class QueryKind {
    Core,
    Tandem,
    LoopRival,
    Joint,
};

uint64_t canonicalDoubleBits(double x) noexcept {
    if (x == 0.0) x = 0.0;  // normalize -0.0 to +0.0
    uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof(bits));
    return bits;
}

struct BranchBounds {
    int c_lo = 1;
    int c_hi = 12;
    std::vector<int> r_min;
    std::vector<int> r_max;
    std::vector<int> c_min;
    std::vector<int> c_max;
    std::vector<uint8_t> r_sink;
    std::vector<uint8_t> c_sink;
    std::vector<int> r_body;  // index in bodies, or -1
    std::vector<int> c_body;  // index in bodies, or -1
    int sink_row = -1;
    int sink_col = -1;
};

BranchBounds buildBranchBounds(const Region& region, const Settings& settings, QueryKind kind,
                               int queried_body_idx);

constexpr int kMaxDim = 64;         // rows or columns
constexpr int kMaxCopyBound = 1000; // any copy-number limit; far above every size cap, avoids int overflow

// Validates Region and Settings; returns Commit (as OK sentinel), BadInput, NotCalibrated or RefusedSize.
Status validateInputs(const Region& region, const Settings& settings, QueryKind kind,
                      const std::vector<std::pair<int, int>>& joint_cells, const char*& reason) {
    if (!isFinitePos(settings.lambda) || settings.c_max < 1 || settings.max_tandem_n < 0 ||
        settings.min_control_windows < 0 || !isFinitePos(settings.depth_odds_cap) ||
        settings.depth_odds_cap < 1.0 || !std::isfinite(settings.fit_p_threshold) ||
        !std::isfinite(settings.reads_only_floor) || !std::isfinite(settings.min_attach_total) ||
        !std::isfinite(settings.min_attach_side)) {
        reason = "bad_settings";
        return Status::BadInput;
    }
    const double w = settings.w.value();
    const double sigma = settings.sigma.value();
    const double eps_circ = settings.eps_circ.value();
    const double var_prior = settings.variant_prior.value();
    if (!std::isfinite(w) || w < 0.0 || w >= 1.0 || !isFinitePos(sigma) ||
        !std::isfinite(eps_circ) || eps_circ < 0.0 || eps_circ >= 0.5 ||
        !std::isfinite(var_prior) || var_prior < 0.0 || var_prior >= 1.0) {
        reason = "bad_calibrated_settings";
        return Status::BadInput;
    }

    const int R = region.numEntries();
    const int K = region.numExits();
    if (R < 1 || K < 1) {
        reason = "empty_region";
        return Status::BadInput;
    }
    if (R > kMaxDim || K > kMaxDim) {
        reason = "refused_size_dimensions";
        return Status::RefusedSize;
    }
    bool bound_too_large = settings.c_max > kMaxCopyBound || settings.max_tandem_n > kMaxCopyBound ||
                           region.min_total_copies > kMaxCopyBound || region.max_total_copies > kMaxCopyBound;
    for (const std::vector<int>* v : {&region.entry_min_copies, &region.entry_max_copies,
                                      &region.exit_min_copies, &region.exit_max_copies}) {
        for (int x : *v) bound_too_large = bound_too_large || x > kMaxCopyBound;
    }
    if (bound_too_large) {
        reason = "refused_size_copy_bounds";
        return Status::RefusedSize;
    }
    if (std::isnan(region.entry_side_support) || std::isnan(region.exit_side_support)) {
        reason = "bad_side_support";
        return Status::BadInput;
    }
    if (!std::isfinite(region.core_depth)) {
        reason = "bad_core_depth";
        return Status::BadInput;
    }
    for (double d : region.entry_depths) {
        if (!std::isfinite(d)) { reason = "bad_entry_depth"; return Status::BadInput; }
    }
    for (double d : region.exit_depths) {
        if (!std::isfinite(d)) { reason = "bad_exit_depth"; return Status::BadInput; }
    }
    if (!region.entry_is_sink.empty() && static_cast<int>(region.entry_is_sink.size()) != R) {
        reason = "bad_entry_sink_size";
        return Status::BadInput;
    }
    if (!region.exit_is_sink.empty() && static_cast<int>(region.exit_is_sink.size()) != K) {
        reason = "bad_exit_sink_size";
        return Status::BadInput;
    }
    int r_sink_cnt = 0;
    for (uint8_t s : region.entry_is_sink) {
        if (s != 0) ++r_sink_cnt;
    }
    int c_sink_cnt = 0;
    for (uint8_t s : region.exit_is_sink) {
        if (s != 0) ++c_sink_cnt;
    }
    if (r_sink_cnt > 1 || c_sink_cnt > 1) {
        reason = "multiple_sinks";
        return Status::BadInput;
    }
    if ((!region.entry_min_copies.empty() && static_cast<int>(region.entry_min_copies.size()) != R) ||
        (!region.entry_max_copies.empty() && static_cast<int>(region.entry_max_copies.size()) != R) ||
        (!region.exit_min_copies.empty() && static_cast<int>(region.exit_min_copies.size()) != K) ||
        (!region.exit_max_copies.empty() && static_cast<int>(region.exit_max_copies.size()) != K)) {
        reason = "bad_copy_bounds_size";
        return Status::BadInput;
    }

    std::vector<uint8_t> body_r_used(static_cast<size_t>(R), 0);
    std::vector<uint8_t> body_c_used(static_cast<size_t>(K), 0);
    for (const BodyPair& bp : region.bodies) {
        if (bp.entry < 0 || bp.entry >= R || bp.exit < 0 || bp.exit >= K) {
            reason = "bad_body_index";
            return Status::BadInput;
        }
        if (body_r_used[static_cast<size_t>(bp.entry)] || body_c_used[static_cast<size_t>(bp.exit)]) {
            reason = "duplicate_body";
            return Status::BadInput;
        }
        if ((!region.entry_is_sink.empty() && region.entry_is_sink[static_cast<size_t>(bp.entry)] != 0) ||
            (!region.exit_is_sink.empty() && region.exit_is_sink[static_cast<size_t>(bp.exit)] != 0)) {
            reason = "sink_as_body";
            return Status::BadInput;
        }
        body_r_used[static_cast<size_t>(bp.entry)] = 1;
        body_c_used[static_cast<size_t>(bp.exit)] = 1;
    }

    if (kind == QueryKind::Core) {
        if (region.target_entry < 0 || region.target_entry >= R ||
            region.target_exit < 0 || region.target_exit >= K) {
            reason = "bad_target_cell";
            return Status::BadInput;
        }
    } else if (kind == QueryKind::Tandem || kind == QueryKind::LoopRival) {
        if (region.bodies.empty()) {
            reason = "missing_body";
            return Status::BadInput;
        }
    } else if (kind == QueryKind::Joint) {
        if (joint_cells.empty()) {
            reason = "empty_joint_cells";
            return Status::BadInput;
        }
        for (const auto& cell : joint_cells) {
            if (cell.first < 0 || cell.first >= R || cell.second < 0 || cell.second >= K) {
                reason = "bad_joint_cell";
                return Status::BadInput;
            }
        }
    }

    if (region.near_match.present) {
        if (!isFiniteNonNeg(region.near_match.exact_reads) ||
            !isFiniteNonNeg(region.near_match.near_reads) ||
            !isFinitePos(region.near_match.near_rate.value()) ||
            !(region.near_match.empirical_p >= 0.0 && region.near_match.empirical_p <= 1.0)) {
            reason = "bad_near_match";
            return Status::BadInput;
        }
    }
    if (region.depth_ratio.present) {
        if (!isFinitePos(region.depth_ratio.ratio) || !std::isfinite(region.depth_ratio.center) ||
            !isFinitePos(region.depth_ratio.sd)) {
            reason = "bad_depth_ratio";
            return Status::BadInput;
        }
        for (double d : region.depth_ratio.control_devs) {
            if (!std::isfinite(d)) { reason = "bad_depth_ratio"; return Status::BadInput; }
        }
    }

    const size_t rk = static_cast<size_t>(R) * static_cast<size_t>(K);
    for (const Channel& ch : region.channels) {
        if (ch.rows != R || ch.cols != K || ch.counts.size() != rk ||
            ch.opportunity.size() != rk || ch.observed.size() != rk) {
            reason = "bad_channel_shape";
            return Status::BadInput;
        }
        if (!isFinitePos(ch.mean.value()) || !isFinitePos(ch.rho.value()) ||
            !isFinitePos(ch.eta.value()) || !isFinitePos(ch.cost) ||
            !isFiniteNonNeg(ch.other_count) || !isFiniteNonNeg(ch.other_opportunity)) {
            reason = "bad_channel_params";
            return Status::BadInput;
        }
        for (size_t idx = 0; idx < rk; ++idx) {
            if (!isFiniteNonNeg(ch.counts[idx])) {
                reason = "bad_channel_count";
                return Status::BadInput;
            }
            if (ch.observed[idx] != 0 && !isFinitePos(ch.opportunity[idx])) {
                reason = "bad_channel_opportunity";
                return Status::BadInput;
            }
        }
    }

    {
        const int qb = (kind == QueryKind::Tandem || kind == QueryKind::LoopRival) ? 0 : -1;
        const BranchBounds bb = buildBranchBounds(region, settings, kind, qb);
        bool ok = bb.c_lo <= bb.c_hi;
        for (size_t i = 0; i < bb.r_min.size(); ++i) ok = ok && bb.r_min[i] <= bb.r_max[i];
        for (size_t j = 0; j < bb.c_min.size(); ++j) ok = ok && bb.c_min[j] <= bb.c_max[j];
        if (!ok) {
            reason = "contradictory_copy_bounds";
            return Status::BadInput;
        }
    }

    for (const Channel& ch : region.channels) {
        if (!(ch.mean.n > 0.0) || ch.control_windows < settings.min_control_windows) {
            reason = "channel_not_calibrated";
            return Status::NotCalibrated;
        }
    }
    return Status::Commit;
}

BranchBounds buildBranchBounds(const Region& region, const Settings& settings, QueryKind kind,
                               int queried_body_idx) {
    BranchBounds bb;
    const int R = region.numEntries();
    const int K = region.numExits();
    bb.c_lo = std::max(1, region.min_total_copies);
    if (region.max_total_copies > 0) {
        bb.c_hi = region.max_total_copies;
    } else if (kind == QueryKind::Tandem || kind == QueryKind::LoopRival) {
        bb.c_hi = std::max(settings.c_max, settings.max_tandem_n + 1);
    } else {
        bb.c_hi = settings.c_max;
    }

    bb.r_sink.assign(static_cast<size_t>(R), 0);
    bb.c_sink.assign(static_cast<size_t>(K), 0);
    for (int i = 0; i < R; ++i) {
        if (!region.entry_is_sink.empty() && region.entry_is_sink[static_cast<size_t>(i)] != 0) {
            bb.r_sink[static_cast<size_t>(i)] = 1;
            bb.sink_row = i;
        }
    }
    for (int j = 0; j < K; ++j) {
        if (!region.exit_is_sink.empty() && region.exit_is_sink[static_cast<size_t>(j)] != 0) {
            bb.c_sink[static_cast<size_t>(j)] = 1;
            bb.sink_col = j;
        }
    }
    bb.r_body.assign(static_cast<size_t>(R), -1);
    bb.c_body.assign(static_cast<size_t>(K), -1);
    for (int b = 0; b < static_cast<int>(region.bodies.size()); ++b) {
        bb.r_body[static_cast<size_t>(region.bodies[static_cast<size_t>(b)].entry)] = b;
        bb.c_body[static_cast<size_t>(region.bodies[static_cast<size_t>(b)].exit)] = b;
    }

    bb.r_min.assign(static_cast<size_t>(R), 1);
    bb.r_max.assign(static_cast<size_t>(R), bb.c_hi);
    bb.c_min.assign(static_cast<size_t>(K), 1);
    bb.c_max.assign(static_cast<size_t>(K), bb.c_hi);

    for (int i = 0; i < R; ++i) {
        const size_t iu = static_cast<size_t>(i);
        if (bb.r_sink[iu] != 0 || bb.r_body[iu] >= 0) bb.r_min[iu] = 0;
        if (bb.r_body[iu] == queried_body_idx &&
            (kind == QueryKind::Tandem || kind == QueryKind::LoopRival)) {
            bb.r_max[iu] = std::min(bb.r_max[iu], settings.max_tandem_n);
        }
        if (!region.entry_min_copies.empty() && region.entry_min_copies[iu] >= 0) {
            bb.r_min[iu] = region.entry_min_copies[iu];
        }
        if (!region.entry_max_copies.empty() && region.entry_max_copies[iu] >= 0) {
            bb.r_max[iu] = std::min(bb.r_max[iu], region.entry_max_copies[iu]);
        }
    }
    for (int j = 0; j < K; ++j) {
        const size_t ju = static_cast<size_t>(j);
        if (bb.c_sink[ju] != 0 || bb.c_body[ju] >= 0) bb.c_min[ju] = 0;
        if (bb.c_body[ju] == queried_body_idx &&
            (kind == QueryKind::Tandem || kind == QueryKind::LoopRival)) {
            bb.c_max[ju] = std::min(bb.c_max[ju], settings.max_tandem_n);
        }
        if (!region.exit_min_copies.empty() && region.exit_min_copies[ju] >= 0) {
            bb.c_min[ju] = region.exit_min_copies[ju];
        }
        if (!region.exit_max_copies.empty() && region.exit_max_copies[ju] >= 0) {
            bb.c_max[ju] = std::min(bb.c_max[ju], region.exit_max_copies[ju]);
        }
    }
    // Synchronize body entry/exit bounds.
    for (const BodyPair& bp : region.bodies) {
        const size_t eu = static_cast<size_t>(bp.entry);
        const size_t xu = static_cast<size_t>(bp.exit);
        const int lo = std::max(bb.r_min[eu], bb.c_min[xu]);
        const int hi = std::min(bb.r_max[eu], bb.c_max[xu]);
        bb.r_min[eu] = bb.c_min[xu] = lo;
        bb.r_max[eu] = bb.c_max[xu] = hi;
    }
    return bb;
}

struct CanonicalProblem {
    Region region;
    std::vector<int> row_perm;      // canon_i -> orig_i
    std::vector<int> col_perm;      // canon_j -> orig_j
    std::vector<int> inv_row_perm;  // orig_i -> canon_i
    std::vector<int> inv_col_perm;  // orig_j -> canon_j
    std::vector<std::pair<int, int>> forced_cells;  // deduplicated, canonical coords
    int queried_body_idx = -1;
    bool truncated = false;  // search cut off: the order is not canonical, the solver must return RefusedSize
};

// Canonicalizes row and column order via Weisfeiler-Lehman color refinement + bounded
// individualization-refinement so results are bit-identical under arbitrary row/col permutations.
CanonicalProblem canonicalizeProblem(const Region& in, const Settings& settings, QueryKind kind,
                                     const std::vector<std::pair<int, int>>& orig_forced) {
    const int R = in.numEntries();
    const int K = in.numExits();
    const int H = static_cast<int>(in.channels.size());
    const int orig_qbody = (kind == QueryKind::Tandem || kind == QueryKind::LoopRival) ? 0 : -1;
    const BranchBounds orig_bb = buildBranchBounds(in, settings, kind, orig_qbody);

    std::vector<uint8_t> is_forced(static_cast<size_t>(R) * static_cast<size_t>(K), 0);
    std::vector<uint8_t> row_forced(static_cast<size_t>(R), 0);
    std::vector<uint8_t> col_forced(static_cast<size_t>(K), 0);
    if (kind == QueryKind::Core) {
        is_forced[static_cast<size_t>(in.target_entry) * static_cast<size_t>(K) +
                  static_cast<size_t>(in.target_exit)] = 1;
        row_forced[static_cast<size_t>(in.target_entry)] = 1;
        col_forced[static_cast<size_t>(in.target_exit)] = 1;
    } else if (kind == QueryKind::Joint) {
        for (const auto& cell : orig_forced) {
            is_forced[static_cast<size_t>(cell.first) * static_cast<size_t>(K) +
                      static_cast<size_t>(cell.second)] = 1;
            row_forced[static_cast<size_t>(cell.first)] = 1;
            col_forced[static_cast<size_t>(cell.second)] = 1;
        }
    }

    std::vector<uint8_t> is_body_pair(static_cast<size_t>(R) * static_cast<size_t>(K), 0);
    for (int b = 0; b < static_cast<int>(in.bodies.size()); ++b) {
        const size_t idx = static_cast<size_t>(in.bodies[static_cast<size_t>(b)].entry) * static_cast<size_t>(K) +
                           static_cast<size_t>(in.bodies[static_cast<size_t>(b)].exit);
        is_body_pair[idx] = (b == orig_qbody) ? 2 : 1;
    }

    using CellSig = std::vector<uint64_t>;
    std::vector<CellSig> cell_sigs(static_cast<size_t>(R) * static_cast<size_t>(K));
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < K; ++j) {
            const size_t idx = static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j);
            CellSig& cs = cell_sigs[idx];
            cs.reserve(static_cast<size_t>(2 + 3 * H));
            cs.push_back(is_body_pair[idx]);
            cs.push_back(is_forced[idx]);
            for (int h = 0; h < H; ++h) {
                const Channel& ch = in.channels[static_cast<size_t>(h)];
                const uint8_t obs = ch.observed[idx] != 0 ? 1 : 0;
                cs.push_back(obs);
                cs.push_back(obs ? canonicalDoubleBits(ch.counts[idx]) : 0ULL);
                cs.push_back(obs ? canonicalDoubleBits(ch.opportunity[idx]) : 0ULL);
            }
        }
    }

    // Assign compact integer IDs to unique cell signatures.
    std::vector<int> cell_id(cell_sigs.size(), 0);
    {
        std::vector<size_t> ord(cell_sigs.size());
        std::iota(ord.begin(), ord.end(), 0);
        ::steady::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return cell_sigs[a] < cell_sigs[b]; });
        int cid = 0;
        for (size_t t = 0; t < ord.size(); ++t) {
            if (t > 0 && cell_sigs[ord[t - 1]] < cell_sigs[ord[t]]) ++cid;
            cell_id[ord[t]] = cid;
        }
    }

    auto makeRowIntrinsic = [&](int i) {
        const size_t iu = static_cast<size_t>(i);
        const int b_role = orig_bb.r_body[iu] < 0 ? 0 : (orig_bb.r_body[iu] == orig_qbody ? 2 : 1);
        return std::array<uint64_t, 6>{
            static_cast<uint64_t>(orig_bb.r_sink[iu]),
            static_cast<uint64_t>(b_role),
            static_cast<uint64_t>(row_forced[iu]),
            static_cast<uint64_t>(orig_bb.r_min[iu]),
            static_cast<uint64_t>(orig_bb.r_max[iu]),
            canonicalDoubleBits(in.entry_depths[iu] > 0.0 ? in.entry_depths[iu] : 0.0),
        };
    };
    auto makeColIntrinsic = [&](int j) {
        const size_t ju = static_cast<size_t>(j);
        const int b_role = orig_bb.c_body[ju] < 0 ? 0 : (orig_bb.c_body[ju] == orig_qbody ? 2 : 1);
        return std::array<uint64_t, 6>{
            static_cast<uint64_t>(orig_bb.c_sink[ju]),
            static_cast<uint64_t>(b_role),
            static_cast<uint64_t>(col_forced[ju]),
            static_cast<uint64_t>(orig_bb.c_min[ju]),
            static_cast<uint64_t>(orig_bb.c_max[ju]),
            canonicalDoubleBits(in.exit_depths[ju] > 0.0 ? in.exit_depths[ju] : 0.0),
        };
    };

    std::vector<std::array<uint64_t, 6>> row_intr(static_cast<size_t>(R));
    std::vector<std::array<uint64_t, 6>> col_intr(static_cast<size_t>(K));
    for (int i = 0; i < R; ++i) row_intr[static_cast<size_t>(i)] = makeRowIntrinsic(i);
    for (int j = 0; j < K; ++j) col_intr[static_cast<size_t>(j)] = makeColIntrinsic(j);

    auto assignColors = [](const auto& keys, std::vector<int>& colors) -> int {
        const size_t n = keys.size();
        std::vector<size_t> ord(n);
        std::iota(ord.begin(), ord.end(), 0);
        ::steady::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return keys[a] < keys[b]; });
        colors.assign(n, 0);
        int c = 0;
        for (size_t t = 0; t < n; ++t) {
            if (t > 0 && keys[ord[t - 1]] < keys[ord[t]]) ++c;
            colors[ord[t]] = c;
        }
        return c + 1;
    };

    auto refine = [&](std::vector<int>& r_col, std::vector<int>& c_col) {
        int r_classes = 0, c_classes = 0;
        for (int x : r_col) r_classes = std::max(r_classes, x + 1);
        for (int x : c_col) c_classes = std::max(c_classes, x + 1);
        for (int iter = 0; iter < R + K + 2; ++iter) {
            std::vector<std::pair<int, std::vector<std::pair<int, int>>>> r_keys(static_cast<size_t>(R));
            for (int i = 0; i < R; ++i) {
                r_keys[static_cast<size_t>(i)].first = r_col[static_cast<size_t>(i)];
                auto& nbrs = r_keys[static_cast<size_t>(i)].second;
                nbrs.resize(static_cast<size_t>(K));
                for (int j = 0; j < K; ++j) {
                    nbrs[static_cast<size_t>(j)] = {
                        c_col[static_cast<size_t>(j)],
                        cell_id[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)]};
                }
                ::steady::sort(nbrs.begin(), nbrs.end());
            }
            const int new_r = assignColors(r_keys, r_col);

            std::vector<std::pair<int, std::vector<std::pair<int, int>>>> c_keys(static_cast<size_t>(K));
            for (int j = 0; j < K; ++j) {
                c_keys[static_cast<size_t>(j)].first = c_col[static_cast<size_t>(j)];
                auto& nbrs = c_keys[static_cast<size_t>(j)].second;
                nbrs.resize(static_cast<size_t>(R));
                for (int i = 0; i < R; ++i) {
                    nbrs[static_cast<size_t>(i)] = {
                        r_col[static_cast<size_t>(i)],
                        cell_id[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)]};
                }
                ::steady::sort(nbrs.begin(), nbrs.end());
            }
            const int new_c = assignColors(c_keys, c_col);
            if (new_r == r_classes && new_c == c_classes) break;
            r_classes = new_r;
            c_classes = new_c;
        }
    };

    std::vector<int> init_r_col, init_c_col;
    assignColors(row_intr, init_r_col);
    assignColors(col_intr, init_c_col);
    refine(init_r_col, init_c_col);

    // Individualization-refinement search for canonical tie breaking on symmetric instances.
    // Sibling picks whose first leaf matrix was already produced by an explored sibling are related by an
    // automorphism that keeps the node's colouring, so their subtree holds the same leaves and is skipped.
    std::vector<int> best_rp, best_cp;
    std::vector<int> best_mat;
    bool have_best = false;
    int leaves_visited = 0;
    bool truncated = false;
    constexpr int kMaxLeaves = 4096;

    using LeafSet = std::vector<std::vector<int>>;  // leaf matrices below a node
    auto searchCanon = [&](auto& self, std::vector<int> rc, std::vector<int> cc, bool first_only) -> LeafSet {
        LeafSet leaves;
        if (leaves_visited >= kMaxLeaves) {
            truncated = true;
            return leaves;
        }
        // Find smallest color class with size > 1 (rows first, then cols).
        int split_side = -1;  // 0 = row, 1 = col
        int split_color = -1;
        std::vector<int> members;

        auto findClass = [&](const std::vector<int>& col_vec, int side) {
            int max_c = -1;
            for (int x : col_vec) max_c = std::max(max_c, x);
            for (int c = 0; c <= max_c; ++c) {
                std::vector<int> m;
                for (int idx = 0; idx < static_cast<int>(col_vec.size()); ++idx) {
                    if (col_vec[static_cast<size_t>(idx)] == c) m.push_back(idx);
                }
                if (m.size() > 1) {
                    split_side = side;
                    split_color = c;
                    members = std::move(m);
                    return true;
                }
            }
            return false;
        };

        if (!findClass(rc, 0)) findClass(cc, 1);
        if (split_side < 0) {
            ++leaves_visited;
            std::vector<int> rp(static_cast<size_t>(R));
            std::vector<int> cp(static_cast<size_t>(K));
            for (int i = 0; i < R; ++i) rp[static_cast<size_t>(rc[static_cast<size_t>(i)])] = i;
            for (int j = 0; j < K; ++j) cp[static_cast<size_t>(cc[static_cast<size_t>(j)])] = j;
            std::vector<int> mat(static_cast<size_t>(R) * static_cast<size_t>(K));
            for (int i = 0; i < R; ++i) {
                for (int j = 0; j < K; ++j) {
                    mat[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)] =
                        cell_id[static_cast<size_t>(rp[static_cast<size_t>(i)]) * static_cast<size_t>(K) +
                                static_cast<size_t>(cp[static_cast<size_t>(j)])];
                }
            }
            leaves.push_back(mat);
            if (!have_best || mat < best_mat) {
                have_best = true;
                best_mat = std::move(mat);
                best_rp = std::move(rp);
                best_cp = std::move(cp);
            }
            return leaves;
        }
        for (int pick : members) {
            std::vector<int> nrc = rc;
            std::vector<int> ncc = cc;
            if (split_side == 0) {
                for (int i = 0; i < R; ++i) {
                    if (nrc[static_cast<size_t>(i)] > split_color) ++nrc[static_cast<size_t>(i)];
                }
                nrc[static_cast<size_t>(pick)] = split_color + 1;
            } else {
                for (int j = 0; j < K; ++j) {
                    if (ncc[static_cast<size_t>(j)] > split_color) ++ncc[static_cast<size_t>(j)];
                }
                ncc[static_cast<size_t>(pick)] = split_color + 1;
            }
            refine(nrc, ncc);
            if (first_only) return self(self, std::move(nrc), std::move(ncc), true);
            if (!leaves.empty()) {
                const LeafSet probe = self(self, nrc, ncc, true);
                if (probe.empty() || std::find(leaves.begin(), leaves.end(), probe.front()) != leaves.end()) continue;
            }
            for (std::vector<int>& m : self(self, std::move(nrc), std::move(ncc), false)) {
                if (std::find(leaves.begin(), leaves.end(), m) == leaves.end()) leaves.push_back(std::move(m));
            }
        }
        return leaves;
    };
    searchCanon(searchCanon, init_r_col, init_c_col, false);

    CanonicalProblem cp;
    cp.truncated = truncated;
    cp.row_perm = std::move(best_rp);
    cp.col_perm = std::move(best_cp);
    cp.inv_row_perm.assign(static_cast<size_t>(R), 0);
    cp.inv_col_perm.assign(static_cast<size_t>(K), 0);
    for (int i = 0; i < R; ++i) cp.inv_row_perm[static_cast<size_t>(cp.row_perm[static_cast<size_t>(i)])] = i;
    for (int j = 0; j < K; ++j) cp.inv_col_perm[static_cast<size_t>(cp.col_perm[static_cast<size_t>(j)])] = j;

    Region& out = cp.region;
    out.core_depth = in.core_depth;
    out.min_total_copies = in.min_total_copies;
    out.max_total_copies = in.max_total_copies;
    out.entry_side_support = in.entry_side_support;
    out.exit_side_support = in.exit_side_support;
    out.near_match = in.near_match;
    out.depth_ratio = in.depth_ratio;

    out.entry_depths.resize(static_cast<size_t>(R));
    for (int i = 0; i < R; ++i) out.entry_depths[static_cast<size_t>(i)] = in.entry_depths[static_cast<size_t>(cp.row_perm[static_cast<size_t>(i)])];
    out.exit_depths.resize(static_cast<size_t>(K));
    for (int j = 0; j < K; ++j) out.exit_depths[static_cast<size_t>(j)] = in.exit_depths[static_cast<size_t>(cp.col_perm[static_cast<size_t>(j)])];

    if (!in.entry_is_sink.empty()) {
        out.entry_is_sink.resize(static_cast<size_t>(R));
        for (int i = 0; i < R; ++i) out.entry_is_sink[static_cast<size_t>(i)] = in.entry_is_sink[static_cast<size_t>(cp.row_perm[static_cast<size_t>(i)])];
    }
    if (!in.exit_is_sink.empty()) {
        out.exit_is_sink.resize(static_cast<size_t>(K));
        for (int j = 0; j < K; ++j) out.exit_is_sink[static_cast<size_t>(j)] = in.exit_is_sink[static_cast<size_t>(cp.col_perm[static_cast<size_t>(j)])];
    }
    if (!in.entry_min_copies.empty()) {
        out.entry_min_copies.resize(static_cast<size_t>(R));
        for (int i = 0; i < R; ++i) out.entry_min_copies[static_cast<size_t>(i)] = in.entry_min_copies[static_cast<size_t>(cp.row_perm[static_cast<size_t>(i)])];
    }
    if (!in.entry_max_copies.empty()) {
        out.entry_max_copies.resize(static_cast<size_t>(R));
        for (int i = 0; i < R; ++i) out.entry_max_copies[static_cast<size_t>(i)] = in.entry_max_copies[static_cast<size_t>(cp.row_perm[static_cast<size_t>(i)])];
    }
    if (!in.exit_min_copies.empty()) {
        out.exit_min_copies.resize(static_cast<size_t>(K));
        for (int j = 0; j < K; ++j) out.exit_min_copies[static_cast<size_t>(j)] = in.exit_min_copies[static_cast<size_t>(cp.col_perm[static_cast<size_t>(j)])];
    }
    if (!in.exit_max_copies.empty()) {
        out.exit_max_copies.resize(static_cast<size_t>(K));
        for (int j = 0; j < K; ++j) out.exit_max_copies[static_cast<size_t>(j)] = in.exit_max_copies[static_cast<size_t>(cp.col_perm[static_cast<size_t>(j)])];
    }

    std::vector<std::pair<BodyPair, int>> remapped_bodies;
    remapped_bodies.reserve(in.bodies.size());
    for (int b = 0; b < static_cast<int>(in.bodies.size()); ++b) {
        const BodyPair& bp = in.bodies[static_cast<size_t>(b)];
        remapped_bodies.push_back({
            BodyPair{cp.inv_row_perm[static_cast<size_t>(bp.entry)],
                     cp.inv_col_perm[static_cast<size_t>(bp.exit)]},
            b});
    }
    ::steady::sort(remapped_bodies.begin(), remapped_bodies.end(), [](const auto& a, const auto& b) {
        return a.first.entry != b.first.entry ? a.first.entry < b.first.entry : a.first.exit < b.first.exit;
    });
    out.bodies.reserve(remapped_bodies.size());
    for (int b = 0; b < static_cast<int>(remapped_bodies.size()); ++b) {
        out.bodies.push_back(remapped_bodies[static_cast<size_t>(b)].first);
        if (remapped_bodies[static_cast<size_t>(b)].second == orig_qbody) cp.queried_body_idx = b;
    }

    if (kind == QueryKind::Core) {
        out.target_entry = cp.inv_row_perm[static_cast<size_t>(in.target_entry)];
        out.target_exit = cp.inv_col_perm[static_cast<size_t>(in.target_exit)];
        cp.forced_cells.push_back({out.target_entry, out.target_exit});
    } else if (kind == QueryKind::Joint) {
        for (const auto& cell : orig_forced) {
            cp.forced_cells.push_back({cp.inv_row_perm[static_cast<size_t>(cell.first)],
                                       cp.inv_col_perm[static_cast<size_t>(cell.second)]});
        }
        ::steady::sort(cp.forced_cells.begin(), cp.forced_cells.end());
        cp.forced_cells.erase(std::unique(cp.forced_cells.begin(), cp.forced_cells.end()),
                              cp.forced_cells.end());
    }

    out.channels.reserve(in.channels.size());
    for (const Channel& src : in.channels) {
        Channel dst = src;
        dst.counts.resize(static_cast<size_t>(R) * static_cast<size_t>(K));
        dst.opportunity.resize(static_cast<size_t>(R) * static_cast<size_t>(K));
        dst.observed.resize(static_cast<size_t>(R) * static_cast<size_t>(K));
        for (int i = 0; i < R; ++i) {
            const int oi = cp.row_perm[static_cast<size_t>(i)];
            for (int j = 0; j < K; ++j) {
                const int oj = cp.col_perm[static_cast<size_t>(j)];
                const size_t d_idx = static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j);
                const size_t s_idx = static_cast<size_t>(oi) * static_cast<size_t>(K) + static_cast<size_t>(oj);
                dst.counts[d_idx] = src.counts[s_idx];
                dst.opportunity[d_idx] = src.opportunity[s_idx];
                dst.observed[d_idx] = src.observed[s_idx];
            }
        }
        out.channels.push_back(std::move(dst));
    }
    return cp;
}

}  // namespace
// FILE repeat_wiring.cpp PART 3/6 LINES 539-830
namespace {

struct MaskGroup {
    std::vector<uint8_t> mask;  // size R * K
    std::vector<int> row_obs;   // observed cell count in each row
    std::vector<int> prefix_obs;  // observed cell count in rows < i (size R + 1)
    int total_obs = 0;
};

struct CopyGroup {
    std::vector<uint8_t> mask;  // size R * K
    std::vector<int> row_cap;   // whether row i has any cell in mask (0/1)
    std::vector<int> col_has;   // whether col j has any cell in mask (0/1)
    int max_cells = 0;
};

struct ConstCopyTerm {
    double opp = 0.0;
    bool by_row = true;
    std::vector<int> indices;  // complete rows or complete cols
};

struct ChannelExposure {
    double mean = 1.0;
    double rho = 20.0;
    double eta = 0.02;
    double beta = 20.0;
    int obs_count = 0;
    double m_total = 0.0;
    double lgamma_sum = 0.0;
    double other_count = 0.0;
    double other_opportunity = 0.0;
    int mask_group = -1;
    std::vector<ConstCopyTerm> const_terms;
    std::vector<std::pair<int, double>> copy_terms;  // (CopyGroup index, opp)
};

struct ExposureSchema {
    int R = 0;
    int K = 0;
    std::vector<MaskGroup> mask_groups;
    std::vector<CopyGroup> copy_groups;
    std::vector<ChannelExposure> channels;
};

ExposureSchema buildExposureSchema(const Region& region) {
    ExposureSchema sch;
    sch.R = region.numEntries();
    sch.K = region.numExits();
    const size_t rk = static_cast<size_t>(sch.R) * static_cast<size_t>(sch.K);
    sch.channels.reserve(region.channels.size());

    auto findOrAddMask = [&](const std::vector<uint8_t>& m) -> int {
        for (size_t g = 0; g < sch.mask_groups.size(); ++g) {
            if (sch.mask_groups[g].mask == m) return static_cast<int>(g);
        }
        MaskGroup mg;
        mg.mask = m;
        mg.row_obs.assign(static_cast<size_t>(sch.R), 0);
        mg.prefix_obs.assign(static_cast<size_t>(sch.R + 1), 0);
        for (int i = 0; i < sch.R; ++i) {
            int cnt = 0;
            for (int j = 0; j < sch.K; ++j) {
                if (m[static_cast<size_t>(i) * static_cast<size_t>(sch.K) + static_cast<size_t>(j)] != 0) ++cnt;
            }
            mg.row_obs[static_cast<size_t>(i)] = cnt;
            mg.prefix_obs[static_cast<size_t>(i + 1)] = mg.prefix_obs[static_cast<size_t>(i)] + cnt;
        }
        mg.total_obs = mg.prefix_obs[static_cast<size_t>(sch.R)];
        sch.mask_groups.push_back(std::move(mg));
        return static_cast<int>(sch.mask_groups.size()) - 1;
    };

    auto findOrAddCopyGroup = [&](const std::vector<uint8_t>& m) -> int {
        for (size_t u = 0; u < sch.copy_groups.size(); ++u) {
            if (sch.copy_groups[u].mask == m) return static_cast<int>(u);
        }
        CopyGroup cg;
        cg.mask = m;
        cg.row_cap.assign(static_cast<size_t>(sch.R), 0);
        cg.col_has.assign(static_cast<size_t>(sch.K), 0);
        for (int i = 0; i < sch.R; ++i) {
            for (int j = 0; j < sch.K; ++j) {
                if (m[static_cast<size_t>(i) * static_cast<size_t>(sch.K) + static_cast<size_t>(j)] != 0) {
                    cg.row_cap[static_cast<size_t>(i)] = 1;
                    cg.col_has[static_cast<size_t>(j)] = 1;
                    ++cg.max_cells;
                }
            }
        }
        sch.copy_groups.push_back(std::move(cg));
        return static_cast<int>(sch.copy_groups.size()) - 1;
    };

    for (const Channel& ch : region.channels) {
        ChannelExposure ce;
        ce.mean = ch.mean.value();
        ce.rho = ch.rho.value();
        ce.eta = ch.eta.value();
        ce.beta = ce.rho / ce.mean;
        ce.other_count = ch.other_count;
        ce.other_opportunity = ch.other_opportunity;

        std::vector<uint8_t> norm_mask(rk, 0);
        std::vector<uint64_t> opp_bits;
        std::vector<double> opp_vals;
        for (size_t idx = 0; idx < rk; ++idx) {
            if (ch.observed[idx] == 0) continue;
            norm_mask[idx] = 1;
            ++ce.obs_count;
            ce.m_total += ch.counts[idx];
            ce.lgamma_sum += std::lgamma(ch.counts[idx] + 1.0);
            const uint64_t bits = canonicalDoubleBits(ch.opportunity[idx]);
            if (std::find(opp_bits.begin(), opp_bits.end(), bits) == opp_bits.end()) {
                opp_bits.push_back(bits);
                opp_vals.push_back(ch.opportunity[idx]);
            }
        }
        if (ce.obs_count > 0) {
            ce.mask_group = findOrAddMask(norm_mask);
            for (size_t oi = 0; oi < opp_bits.size(); ++oi) {
                std::vector<uint8_t> sub(rk, 0);
                for (size_t idx = 0; idx < rk; ++idx) {
                    if (norm_mask[idx] != 0 && canonicalDoubleBits(ch.opportunity[idx]) == opp_bits[oi]) {
                        sub[idx] = 1;
                    }
                }
                // Check if sub is a union of complete rows or complete columns (copy sum fixed by r or c).
                bool all_rows_complete = true;
                std::vector<int> full_rows;
                for (int i = 0; i < sch.R; ++i) {
                    int cnt = 0;
                    for (int j = 0; j < sch.K; ++j) {
                        cnt += sub[static_cast<size_t>(i) * static_cast<size_t>(sch.K) + static_cast<size_t>(j)];
                    }
                    if (cnt == sch.K) full_rows.push_back(i);
                    else if (cnt != 0) all_rows_complete = false;
                }
                if (all_rows_complete) {
                    ce.const_terms.push_back(ConstCopyTerm{opp_vals[oi], true, std::move(full_rows)});
                    continue;
                }
                bool all_cols_complete = true;
                std::vector<int> full_cols;
                for (int j = 0; j < sch.K; ++j) {
                    int cnt = 0;
                    for (int i = 0; i < sch.R; ++i) {
                        cnt += sub[static_cast<size_t>(i) * static_cast<size_t>(sch.K) + static_cast<size_t>(j)];
                    }
                    if (cnt == sch.R) full_cols.push_back(j);
                    else if (cnt != 0) all_cols_complete = false;
                }
                if (all_cols_complete) {
                    ce.const_terms.push_back(ConstCopyTerm{opp_vals[oi], false, std::move(full_cols)});
                    continue;
                }
                const int cg_idx = findOrAddCopyGroup(sub);
                ce.copy_terms.push_back({cg_idx, opp_vals[oi]});
            }
        }
        sch.channels.push_back(std::move(ce));
    }
    return sch;
}

// Exact count of compositions of `row_sum` into `K` non-negative parts bounded by `col_caps`.
uint64_t countRowCompositions(int row_sum, const std::vector<int>& col_caps, bool& overflow) {
    if (row_sum < 0) return 0;
    std::vector<uint64_t> dp(static_cast<size_t>(row_sum) + 1, 0);
    std::vector<uint64_t> nxt(static_cast<size_t>(row_sum) + 1, 0);
    dp[0] = 1;
    for (int cap : col_caps) {
        std::fill(nxt.begin(), nxt.end(), 0);
        const int lim = std::min(cap, row_sum);
        for (int s = 0; s <= row_sum; ++s) {
            const uint64_t cur = dp[static_cast<size_t>(s)];
            if (cur == 0) continue;
            const int hi = std::min(lim, row_sum - s);
            for (int v = 0; v <= hi; ++v) {
                nxt[static_cast<size_t>(s + v)] = satAdd(nxt[static_cast<size_t>(s + v)], cur, overflow);
            }
        }
        dp.swap(nxt);
    }
    return dp[static_cast<size_t>(row_sum)];
}

// Zero-allocation bounded exact count of R x K contingency tables with row sums `r` and col sums `c`.
// Stops as soon as `count` exceeds `limit`.
void countTablesBounded(const std::vector<int>& r, const std::vector<int>& c, uint64_t limit,
                        uint64_t& count) {
    const int R = static_cast<int>(r.size());
    const int K = static_cast<int>(c.size());
    if (R == 0 || K == 0 || count > limit) return;
    std::vector<int> rem_c = c;

    auto dfs = [&](auto& self, int row, int col, int rem_r) -> void {
        if (count > limit) return;
        if (row == R - 1) {
            ++count;  // last row is uniquely fixed to remaining column capacities
            return;
        }
        if (col == K - 1) {
            if (rem_r <= rem_c[static_cast<size_t>(col)]) {
                rem_c[static_cast<size_t>(col)] -= rem_r;
                self(self, row + 1, 0, r[static_cast<size_t>(row + 1)]);
                rem_c[static_cast<size_t>(col)] += rem_r;
            }
            return;
        }
        int rest = 0;
        for (int j = col + 1; j < K; ++j) rest += rem_c[static_cast<size_t>(j)];
        const int lo = std::max(0, rem_r - rest);
        const int hi = std::min(rem_r, rem_c[static_cast<size_t>(col)]);
        for (int val = lo; val <= hi && count <= limit; ++val) {
            rem_c[static_cast<size_t>(col)] -= val;
            self(self, row, col + 1, rem_r - val);
            rem_c[static_cast<size_t>(col)] += val;
        }
    };
    dfs(dfs, 0, 0, r[0]);
}

// Visits every valid (C, r, c) state in deterministic order; callback returns false to stop early.
template <typename Fn>
void visitCopyStates(const Region& region, const BranchBounds& bb, Fn&& fn) {
    const int R = region.numEntries();
    const int K = region.numExits();
    std::vector<int> r(static_cast<size_t>(R), 0);
    std::vector<int> c(static_cast<size_t>(K), 0);
    std::vector<int> r_suf_min(static_cast<size_t>(R) + 1, 0);
    std::vector<int> r_suf_max(static_cast<size_t>(R) + 1, 0);
    for (int i = R - 1; i >= 0; --i) {
        r_suf_min[static_cast<size_t>(i)] = r_suf_min[static_cast<size_t>(i + 1)] + bb.r_min[static_cast<size_t>(i)];
        r_suf_max[static_cast<size_t>(i)] = r_suf_max[static_cast<size_t>(i + 1)] + bb.r_max[static_cast<size_t>(i)];
    }

    std::vector<int> c_lo_eff(static_cast<size_t>(K), 0);
    std::vector<int> c_hi_eff(static_cast<size_t>(K), 0);
    std::vector<int> c_suf_min(static_cast<size_t>(K) + 1, 0);
    std::vector<int> c_suf_max(static_cast<size_t>(K) + 1, 0);
    bool keep_going = true;

    auto genCols = [&](auto& self_c, int j, int rem, int total_c) -> void {
        if (!keep_going) return;
        if (j == K) {
            if (rem == 0) keep_going = fn(total_c, r, c);
            return;
        }
        const int lo = std::max(c_lo_eff[static_cast<size_t>(j)], rem - c_suf_max[static_cast<size_t>(j + 1)]);
        const int hi = std::min(c_hi_eff[static_cast<size_t>(j)], rem - c_suf_min[static_cast<size_t>(j + 1)]);
        for (int v = lo; v <= hi && keep_going; ++v) {
            c[static_cast<size_t>(j)] = v;
            self_c(self_c, j + 1, rem - v, total_c);
        }
    };

    auto genRows = [&](auto& self_r, int i, int rem, int total_c) -> void {
        if (!keep_going) return;
        if (i == R) {
            if (rem != 0) return;
            for (int j = 0; j < K; ++j) {
                const size_t ju = static_cast<size_t>(j);
                const int b = bb.c_body[ju];
                if (b >= 0) {
                    const int bval = r[static_cast<size_t>(region.bodies[static_cast<size_t>(b)].entry)];
                    c_lo_eff[ju] = bval;
                    c_hi_eff[ju] = bval;
                } else {
                    c_lo_eff[ju] = bb.c_min[ju];
                    c_hi_eff[ju] = bb.c_max[ju];
                }
            }
            c_suf_min[static_cast<size_t>(K)] = 0;
            c_suf_max[static_cast<size_t>(K)] = 0;
            for (int j = K - 1; j >= 0; --j) {
                c_suf_min[static_cast<size_t>(j)] = c_suf_min[static_cast<size_t>(j + 1)] + c_lo_eff[static_cast<size_t>(j)];
                c_suf_max[static_cast<size_t>(j)] = c_suf_max[static_cast<size_t>(j + 1)] + c_hi_eff[static_cast<size_t>(j)];
            }
            if (total_c >= c_suf_min[0] && total_c <= c_suf_max[0]) {
                genCols(genCols, 0, total_c, total_c);
            }
            return;
        }
        const int lo = std::max(bb.r_min[static_cast<size_t>(i)], rem - r_suf_max[static_cast<size_t>(i + 1)]);
        const int hi = std::min(bb.r_max[static_cast<size_t>(i)], rem - r_suf_min[static_cast<size_t>(i + 1)]);
        for (int v = lo; v <= hi && keep_going; ++v) {
            r[static_cast<size_t>(i)] = v;
            self_r(self_r, i + 1, rem - v, total_c);
        }
    };

    for (int total_c = bb.c_lo; total_c <= bb.c_hi && keep_going; ++total_c) {
        if (total_c < r_suf_min[0] || total_c > r_suf_max[0]) continue;
        genRows(genRows, 0, total_c, total_c);
    }
}

uint64_t powSat(uint64_t base, int exp, bool& overflow) noexcept {
    uint64_t res = 1;
    for (int i = 0; i < exp; ++i) res = satMul(res, base, overflow);
    return res;
}

SizeEstimate estimateSizeInternal(const Region& region, const BranchBounds& bb,
                                  const ExposureSchema& sch, const Settings& settings) {
    SizeEstimate est;
    const int R = region.numEntries();
    const int K = region.numExits();
    const uint64_t enum_limit = settings.max_enumerated_tables;
    bool dp_overflow = false;
    bool enum_overflow = false;

    visitCopyStates(region, bb, [&](int total_c, const std::vector<int>& r, const std::vector<int>& c) -> bool {
        // Count active bodies and their positions in row order.
        int active_bodies = 0;
        std::vector<uint8_t> row_is_active_body(static_cast<size_t>(R), 0);
        for (const BodyPair& bp : region.bodies) {
            if (c[static_cast<size_t>(bp.exit)] > 0) {
                ++active_bodies;
                row_is_active_body[static_cast<size_t>(bp.entry)] = 1;
            }
        }

        // Exact DP state and step upper bounds row by row (including exposure & matrix-tree frontier).
        int used_before = 0;
        int bodies_before = 0;
        for (int i = 0; i < R; ++i) {
            uint64_t col_cap_states = 1;
            if (i > 0 && K > 1) {
                const int rem_total = total_c - used_before;
                for (int j = 0; j < K - 1; ++j) {
                    const int cj = c[static_cast<size_t>(j)];
                    const int lo = std::max(0, cj - used_before);
                    const int hi = std::min(cj, rem_total);
                    const uint64_t span = hi >= lo ? static_cast<uint64_t>(hi - lo + 1) : 1ULL;
                    col_cap_states = satMul(col_cap_states, span, dp_overflow);
                }
            }
            uint64_t exp_states = 1;
            if (i > 0) {
                for (const MaskGroup& mg : sch.mask_groups) {
                    exp_states = satMul(exp_states, static_cast<uint64_t>(mg.prefix_obs[static_cast<size_t>(i)] + 1),
                                        dp_overflow);
                }
                for (const CopyGroup& cg : sch.copy_groups) {
                    int max_u = 0;
                    for (int j = 0; j < K; ++j) {
                        if (cg.col_has[static_cast<size_t>(j)] != 0) max_u += c[static_cast<size_t>(j)];
                    }
                    int max_r = 0;
                    for (int t = 0; t < i; ++t) {
                        if (cg.row_cap[static_cast<size_t>(t)] != 0) max_r += r[static_cast<size_t>(t)];
                    }
                    const int bound = std::min(used_before, std::min(max_u, max_r));
                    exp_states = satMul(exp_states, static_cast<uint64_t>(bound + 1), dp_overflow);
                }
            }
            const uint64_t conn_states =
                (active_bodies > 0 && bodies_before > 0)
                    ? powSat(static_cast<uint64_t>(active_bodies - bodies_before + 1), bodies_before, dp_overflow)
                    : 1ULL;
            const uint64_t row_states = satMul(satMul(col_cap_states, exp_states, dp_overflow), conn_states, dp_overflow);
            if (row_states > est.col_states) est.col_states = row_states;

            const uint64_t row_ways = countRowCompositions(r[static_cast<size_t>(i)], c, dp_overflow);
            const uint64_t b_mult = row_is_active_body[static_cast<size_t>(i)] != 0
                                        ? static_cast<uint64_t>(active_bodies)
                                        : 1ULL;
            const uint64_t step_i = satMul(satMul(row_states, row_ways, dp_overflow), b_mult, dp_overflow);
            est.dp_steps = satAdd(est.dp_steps, step_i, dp_overflow);

            used_before += r[static_cast<size_t>(i)];
            if (row_is_active_body[static_cast<size_t>(i)] != 0) ++bodies_before;
        }
        // Terminal state count after all R rows (remaining col caps = 0, conn = 1).
        uint64_t term_states = 1;
        for (const MaskGroup& mg : sch.mask_groups) {
            term_states = satMul(term_states, static_cast<uint64_t>(mg.total_obs + 1), dp_overflow);
        }
        for (const CopyGroup& cg : sch.copy_groups) {
            int max_u = 0;
            for (int j = 0; j < K; ++j) {
                if (cg.col_has[static_cast<size_t>(j)] != 0) max_u += c[static_cast<size_t>(j)];
            }
            int max_r = 0;
            for (int i = 0; i < R; ++i) {
                if (cg.row_cap[static_cast<size_t>(i)] != 0) max_r += r[static_cast<size_t>(i)];
            }
            const int bound = std::min(total_c, std::min(max_u, max_r));
            term_states = satMul(term_states, static_cast<uint64_t>(bound + 1), dp_overflow);
        }
        if (term_states > est.col_states) est.col_states = term_states;

        if (est.enumerated_tables <= enum_limit) {
            uint64_t state_tables = 0;
            const uint64_t rem_allow = enum_limit - est.enumerated_tables;
            countTablesBounded(r, c, rem_allow, state_tables);
            est.enumerated_tables = satAdd(est.enumerated_tables, state_tables, enum_overflow);
        }

        const bool dp_bad = dp_overflow || est.col_states > settings.max_col_states ||
                            est.dp_steps > settings.max_dp_steps;
        const bool enum_bad = enum_overflow || est.enumerated_tables > settings.max_enumerated_tables;
        if (settings.solver_mode == SolverMode::ForceDP && dp_bad) return false;
        if (settings.solver_mode == SolverMode::ForceEnum && enum_bad) return false;
        if (settings.solver_mode == SolverMode::Auto && dp_bad && enum_bad) return false;
        return true;
    });

    est.overflow = dp_overflow || enum_overflow;
    const bool dp_bad = dp_overflow || est.col_states > settings.max_col_states ||
                        est.dp_steps > settings.max_dp_steps;
    const bool enum_bad = enum_overflow || est.enumerated_tables > settings.max_enumerated_tables;
    if (settings.solver_mode == SolverMode::ForceDP) est.over_cap = dp_bad;
    else if (settings.solver_mode == SolverMode::ForceEnum) est.over_cap = enum_bad;
    else est.over_cap = dp_bad && enum_bad;
    return est;
}

}  // namespace

SizeEstimate estimateSize(const Region& region, const Settings& settings) {
    SizeEstimate est;
    const char* dummy_reason = nullptr;
    const Status st = validateInputs(region, settings, QueryKind::Core, {}, dummy_reason);
    if (st == Status::BadInput || st == Status::RefusedSize) {
        est.over_cap = true;  // never reads as "small enough"
        return est;
    }
    const QueryKind kind = region.bodies.empty() ? QueryKind::Core : QueryKind::Tandem;
    const CanonicalProblem cp = canonicalizeProblem(region, settings, kind, {});
    if (cp.truncated) {
        est.over_cap = true;
        return est;
    }
    const BranchBounds bb = buildBranchBounds(cp.region, settings, kind, cp.queried_body_idx);
    const ExposureSchema sch = buildExposureSchema(cp.region);
    return estimateSizeInternal(cp.region, bb, sch, settings);
}

// FILE repeat_wiring.cpp PART 4/6 LINES 1-294

// Q4: Prior, likelihood, and forced-cell totals share one forward DP pass per state (4 log slots).
// Including the optional backward marginal pass and the eps_circ plain pass (when active bodies > 0)
// gives at most 4 passes over the state graph per (C, r, c) state. Multiply dp_steps by this cap.
constexpr uint64_t kMaxDpPassesPerState = 4;

// Q6: Merging identical branches is NOT exact under eta > 0 (splitting a merged cell changes both
// empty-cell counts and 1/a_ij! factors), and reusing DP suffixes across (C, r, c) states cannot
// eliminate the terminal -(rho_h + M_h) log(beta_h + S_h) coupling between prefix and suffix
// exposures without multiplying boundary states; both are intentionally omitted to keep results exact.

namespace {

struct StateEval {
    bool valid = false;
    double log_z_prior = -kInf;        // log sum_A P0(A) * w_trail(A) over ALL tables in (C, r, c)
    double log_prior_forced = -kInf;   // log P_prior(forced | C, r, c), normalised by unforced Z
    double log_l_good_all = -kInf;     // log sum_A P_norm(A) * L_good(A)
    double log_l_good_forced = -kInf;  // log sum_{A in forced} P_norm(A) * L_good(A)
    double log_l_bad = -kInf;          // log L_bad(C, r, c) using exact E_prior[S_h]
    std::vector<double> prior_mean_s;  // exact prior mean E_prior[S_h] per channel
    std::vector<double> edge_expected;
    std::vector<double> edge_present;
    std::vector<double> edge_exclusive;
    std::vector<int> map_table;
    double map_log_score = -kInf;
};

struct StatePrep {
    int R = 0;
    int K = 0;
    int H = 0;
    double log_margin_const = 0.0;
    double sum_chan_const = 0.0;
    std::vector<double> chan_const;
    std::vector<double> base_s;
    std::vector<int> row_suf;          // row_suf[i] = sum_{t >= i} r[t]
    std::vector<BodyPair> active_bodies;
    std::vector<int> row_body_idx;     // active body index for row i, or -1
    std::vector<int> col_body_idx;     // active body index for col j, or -1
    double log_body_denom = 0.0;
    bool forced_ok = true;
    std::vector<int> forced_row_col;   // forced column for row i, or -1
};

StatePrep prepareState(const Region& region, const ExposureSchema& sch, int total_c,
                       const std::vector<int>& r, const std::vector<int>& c,
                       const std::vector<std::pair<int, int>>& forced_cells) {
    StatePrep sp;
    sp.R = region.numEntries();
    sp.K = region.numExits();
    sp.H = static_cast<int>(region.channels.size());
    sp.log_margin_const = -logFact(total_c);
    for (int i = 0; i < sp.R; ++i) sp.log_margin_const += logFact(r[static_cast<size_t>(i)]);
    for (int j = 0; j < sp.K; ++j) sp.log_margin_const += logFact(c[static_cast<size_t>(j)]);

    sp.row_suf.assign(static_cast<size_t>(sp.R) + 1, 0);
    for (int i = sp.R - 1; i >= 0; --i) {
        sp.row_suf[static_cast<size_t>(i)] = sp.row_suf[static_cast<size_t>(i + 1)] + r[static_cast<size_t>(i)];
    }

    sp.chan_const.assign(static_cast<size_t>(sp.H), 0.0);
    sp.base_s.assign(static_cast<size_t>(sp.H), 0.0);
    for (int h = 0; h < sp.H; ++h) {
        const ChannelExposure& ce = sch.channels[static_cast<size_t>(h)];
        if (ce.obs_count <= 0) continue;
        const double cc = -ce.lgamma_sum + ce.rho * std::log(ce.beta) +
                          std::lgamma(ce.rho + ce.m_total) - std::lgamma(ce.rho);
        sp.chan_const[static_cast<size_t>(h)] = cc;
        sp.sum_chan_const += cc;
        double bs = 0.0;
        for (const ConstCopyTerm& ct : ce.const_terms) {
            int s = 0;
            for (int idx : ct.indices) s += ct.by_row ? r[static_cast<size_t>(idx)] : c[static_cast<size_t>(idx)];
            bs += ct.opp * static_cast<double>(s);
        }
        sp.base_s[static_cast<size_t>(h)] = bs;
    }

    sp.row_body_idx.assign(static_cast<size_t>(sp.R), -1);
    sp.col_body_idx.assign(static_cast<size_t>(sp.K), -1);
    for (const BodyPair& bp : region.bodies) {
        if (c[static_cast<size_t>(bp.exit)] > 0) sp.active_bodies.push_back(bp);
    }
    ::steady::sort(sp.active_bodies.begin(), sp.active_bodies.end(),
              [](const BodyPair& a, const BodyPair& b) { return a.entry < b.entry; });
    for (int u = 0; u < static_cast<int>(sp.active_bodies.size()); ++u) {
        const BodyPair& bp = sp.active_bodies[static_cast<size_t>(u)];
        sp.row_body_idx[static_cast<size_t>(bp.entry)] = u;
        sp.col_body_idx[static_cast<size_t>(bp.exit)] = u;
        sp.log_body_denom += std::log(static_cast<double>(c[static_cast<size_t>(bp.exit)]));
    }

    sp.forced_row_col.assign(static_cast<size_t>(sp.R), -1);
    std::vector<uint8_t> col_used(static_cast<size_t>(sp.K), 0);
    for (const auto& cell : forced_cells) {
        const size_t ri = static_cast<size_t>(cell.first);
        const size_t cj = static_cast<size_t>(cell.second);
        if (r[ri] <= 0 || r[ri] != c[cj]) { sp.forced_ok = false; break; }
        if (sp.forced_row_col[ri] >= 0 && sp.forced_row_col[ri] != cell.second) { sp.forced_ok = false; break; }
        if (col_used[cj] != 0 && sp.forced_row_col[ri] != cell.second) { sp.forced_ok = false; break; }
        sp.forced_row_col[ri] = cell.second;
        col_used[cj] = 1;
    }
    return sp;
}

void finalizeStateEval(StateEval& ev, const StatePrep& sp, const ExposureSchema& sch, double w,
                       double log_z_prior, double log_z_frc, double log_lg_all, double log_lg_frc,
                       const std::vector<double>& log_num_s, bool want_marginals,
                       const std::vector<double>& log_exp_p, const std::vector<double>& log_exp_l,
                       const std::vector<double>& log_pres_p, const std::vector<double>& log_pres_l,
                       const std::vector<double>& log_excl_p, const std::vector<double>& log_excl_l) {
    if (log_z_prior == -kInf) return;
    ev.valid = true;
    // Q2: Normalise EVERY quantity by the unforced state normaliser log_z_prior (sum over ALL tables
    // of P0(A) * [(1 - eps_circ) * share(A) + eps_circ * (1 - share(A))]), never by forced tables.
    ev.log_z_prior = log_z_prior;
    ev.log_prior_forced = (log_z_frc > -kInf) ? (log_z_frc - log_z_prior) : -kInf;
    ev.log_l_good_all = (log_lg_all > -kInf) ? (log_lg_all - log_z_prior) : -kInf;
    ev.log_l_good_forced = (log_lg_frc > -kInf) ? (log_lg_frc - log_z_prior) : -kInf;

    ev.prior_mean_s.assign(static_cast<size_t>(sp.H), 0.0);
    ev.log_l_bad = 0.0;
    for (int h = 0; h < sp.H; ++h) {
        const size_t hu = static_cast<size_t>(h);
        const ChannelExposure& ce = sch.channels[hu];
        if (ce.obs_count <= 0) continue;
        const double s_bar = std::exp(log_num_s[hu] - log_z_prior);
        ev.prior_mean_s[hu] = s_bar;
        ev.log_l_bad += ce.m_total * std::log(s_bar / static_cast<double>(ce.obs_count)) +
                        sp.chan_const[hu] - (ce.rho + ce.m_total) * std::log(ce.beta + s_bar);
    }

    if (!want_marginals) return;
    const size_t rk = static_cast<size_t>(sp.R) * static_cast<size_t>(sp.K);
    ev.edge_expected.assign(rk, 0.0);
    ev.edge_present.assign(rk, 0.0);
    ev.edge_exclusive.assign(rk, 0.0);
    const double lg_term = (w < 1.0 && ev.log_l_good_all > -kInf) ? (std::log1p(-w) + ev.log_l_good_all) : -kInf;
    const double lb_term = (w > 0.0) ? (std::log(w) + ev.log_l_bad) : -kInf;
    const double l_den = logAddExp(lg_term, lb_term);
    const double wg = (lg_term > -kInf) ? std::exp(lg_term - l_den) : 0.0;
    const double wb = (lb_term > -kInf) ? std::exp(lb_term - l_den) : 0.0;
    auto mixStat = [&](double lp, double ll) {
        const double vp = (lp > -kInf) ? std::exp(lp - log_z_prior) : 0.0;
        const double vl = (ll > -kInf && log_lg_all > -kInf) ? std::exp(ll - log_lg_all) : 0.0;
        return wg * vl + wb * vp;
    };
    for (size_t idx = 0; idx < rk; ++idx) {
        ev.edge_expected[idx] = mixStat(log_exp_p[idx], log_exp_l[idx]);
        ev.edge_present[idx] = mixStat(log_pres_p[idx], log_pres_l[idx]);
        ev.edge_exclusive[idx] = mixStat(log_excl_p[idx], log_excl_l[idx]);
    }
}

StateEval evalStateEnum(const Region& region, const ExposureSchema& sch, int total_c,
                        const std::vector<int>& r, const std::vector<int>& c,
                        const std::vector<std::pair<int, int>>& forced_cells,
                        double eps_circ, double w, bool want_marginals, bool want_map) {
    StateEval ev;
    const StatePrep sp = prepareState(region, sch, total_c, r, c, forced_cells);
    const size_t rk = static_cast<size_t>(sp.R) * static_cast<size_t>(sp.K);
    const bool has_bodies = !sp.active_bodies.empty();

    double log_z_prior = -kInf, log_z_frc = -kInf, log_lg_all = -kInf, log_lg_frc = -kInf;
    std::vector<double> log_num_s(static_cast<size_t>(sp.H), -kInf);
    std::vector<double> log_exp_p(want_marginals ? rk : 0, -kInf);
    std::vector<double> log_exp_l(want_marginals ? rk : 0, -kInf);
    std::vector<double> log_pres_p(want_marginals ? rk : 0, -kInf);
    std::vector<double> log_pres_l(want_marginals ? rk : 0, -kInf);
    std::vector<double> log_excl_p(want_marginals ? rk : 0, -kInf);
    std::vector<double> log_excl_l(want_marginals ? rk : 0, -kInf);

    std::vector<int> tbl(rk, 0);
    std::vector<int> rem_c = c;
    std::vector<double> s_buf(static_cast<size_t>(sp.H), 0.0);

    auto visitTable = [&]() {
        double log_p0 = sp.log_margin_const;
        for (size_t idx = 0; idx < rk; ++idx) log_p0 -= logFact(tbl[idx]);
        double log_wt = 0.0;
        if (has_bodies) {
            // Q2: Combine share and eps_circ before summing to form the in-state normaliser Z.
            const double share = singleTrailShare(sp.R, sp.K, r, c, tbl, sp.active_bodies);
            const double wt = (1.0 - eps_circ) * share + eps_circ * (1.0 - share);
            if (!(wt > 0.0)) return;
            log_wt = std::log(wt);
        }
        const double log_u = log_p0 + log_wt;
        double log_lg = 0.0;
        for (int h = 0; h < sp.H; ++h) {
            const size_t hu = static_cast<size_t>(h);
            const ChannelExposure& ce = sch.channels[hu];
            if (ce.obs_count <= 0) continue;
            const Channel& ch = region.channels[hu];
            double s_h = 0.0, sum_mloge = 0.0;
            for (size_t idx = 0; idx < rk; ++idx) {
                if (ch.observed[idx] == 0) continue;
                const int aij = tbl[idx];
                const double eij = (aij > 0) ? (static_cast<double>(aij) * ch.opportunity[idx]) : ce.eta;
                s_h += eij;
                if (ch.counts[idx] > 0.0) sum_mloge += ch.counts[idx] * std::log(eij);
            }
            s_buf[hu] = s_h;
            log_lg += sum_mloge + sp.chan_const[hu] - (ce.rho + ce.m_total) * std::log(ce.beta + s_h);
        }
        const double log_ul = log_u + log_lg;
        log_z_prior = logAddExp(log_z_prior, log_u);
        log_lg_all = logAddExp(log_lg_all, log_ul);
        for (int h = 0; h < sp.H; ++h) {
            const size_t hu = static_cast<size_t>(h);
            if (sch.channels[hu].obs_count > 0) log_num_s[hu] = logAddExp(log_num_s[hu], log_u + std::log(s_buf[hu]));
        }
        bool is_forced = sp.forced_ok;
        for (int i = 0; i < sp.R && is_forced; ++i) {
            const int fc = sp.forced_row_col[static_cast<size_t>(i)];
            if (fc >= 0 && tbl[static_cast<size_t>(i) * static_cast<size_t>(sp.K) + static_cast<size_t>(fc)] !=
                               r[static_cast<size_t>(i)]) {
                is_forced = false;
            }
        }
        if (is_forced) {
            log_z_frc = logAddExp(log_z_frc, log_u);
            log_lg_frc = logAddExp(log_lg_frc, log_ul);
        }
        if (want_marginals) {
            for (int i = 0; i < sp.R; ++i) {
                const int ri = r[static_cast<size_t>(i)];
                for (int j = 0; j < sp.K; ++j) {
                    const size_t idx = static_cast<size_t>(i) * static_cast<size_t>(sp.K) + static_cast<size_t>(j);
                    const int aij = tbl[idx];
                    if (aij <= 0) continue;
                    const double la = std::log(static_cast<double>(aij));
                    log_exp_p[idx] = logAddExp(log_exp_p[idx], log_u + la);
                    log_exp_l[idx] = logAddExp(log_exp_l[idx], log_ul + la);
                    log_pres_p[idx] = logAddExp(log_pres_p[idx], log_u);
                    log_pres_l[idx] = logAddExp(log_pres_l[idx], log_ul);
                    if (aij == ri && ri == c[static_cast<size_t>(j)]) {
                        log_excl_p[idx] = logAddExp(log_excl_p[idx], log_u);
                        log_excl_l[idx] = logAddExp(log_excl_l[idx], log_ul);
                    }
                }
            }
        }
        if (want_map && log_ul > ev.map_log_score) {
            ev.map_log_score = log_ul;
            ev.map_table = tbl;
        }
    };

    // Q1: Pass cols_from_here (sum_{q >= col} rem_c[q]) by value in each recursion frame rather than
    // sharing a mutable suffix-sum array across rows, so deeper frames can never clobber outer bounds.
    auto dfs = [&](auto& self, int row, int col, int rem_r, int cols_from_here) -> void {
        if (row == sp.R - 1) {
            for (int j = 0; j < sp.K; ++j) {
                tbl[static_cast<size_t>(row) * static_cast<size_t>(sp.K) + static_cast<size_t>(j)] =
                    rem_c[static_cast<size_t>(j)];
            }
            visitTable();
            return;
        }
        const size_t cell_idx = static_cast<size_t>(row) * static_cast<size_t>(sp.K) + static_cast<size_t>(col);
        if (col == sp.K - 1) {
            if (rem_r <= rem_c[static_cast<size_t>(col)]) {
                tbl[cell_idx] = rem_r;
                rem_c[static_cast<size_t>(col)] -= rem_r;
                self(self, row + 1, 0, r[static_cast<size_t>(row + 1)], sp.row_suf[static_cast<size_t>(row + 1)]);
                rem_c[static_cast<size_t>(col)] += rem_r;
            }
            return;
        }
        const int rest = cols_from_here - rem_c[static_cast<size_t>(col)];
        const int lo = std::max(0, rem_r - rest);
        const int hi = std::min(rem_r, rem_c[static_cast<size_t>(col)]);
        for (int val = lo; val <= hi; ++val) {
            tbl[cell_idx] = val;
            rem_c[static_cast<size_t>(col)] -= val;
            self(self, row, col + 1, rem_r - val, rest);
            rem_c[static_cast<size_t>(col)] += val;
        }
    };
    dfs(dfs, 0, 0, r[0], sp.row_suf[0]);

    finalizeStateEval(ev, sp, sch, w, log_z_prior, log_z_frc, log_lg_all, log_lg_frc, log_num_s,
                      want_marginals, log_exp_p, log_exp_l, log_pres_p, log_pres_l, log_excl_p, log_excl_l);
    return ev;
}

struct DpVal {
    double lp_all = -kInf;
    double ll_all = -kInf;
    double lp_frc = -kInf;
    double ll_frc = -kInf;
};

struct DpLayer {
    size_t stride = 0;
    std::vector<uint16_t> keys;
    std::vector<DpVal> vals;
    std::vector<uint32_t> buckets;

    static uint64_t hashKey(const uint16_t* k, size_t n) noexcept {
        uint64_t h = 14695981039346656037ULL;
        for (size_t i = 0; i < n; ++i) {
            h ^= static_cast<uint64_t>(k[i]);
            h *= 1099511628211ULL;
        }
        return h ^ (h >> 33);
    }
    bool equalKey(size_t idx, const uint16_t* k) const noexcept {
        return stride == 0 || std::memcmp(&keys[idx * stride], k, stride * sizeof(uint16_t)) == 0;
    }
    void rehash(size_t cap) {
        buckets.assign(cap, 0);
        const size_t mask = cap - 1;
        for (size_t i = 0; i < vals.size(); ++i) {
            size_t slot = static_cast<size_t>(hashKey(&keys[i * stride], stride)) & mask;
            while (buckets[slot] != 0) slot = (slot + 1) & mask;
            buckets[slot] = static_cast<uint32_t>(i + 1);
        }
    }
    size_t find(const uint16_t* k) const noexcept {
        constexpr size_t kNpos = std::numeric_limits<size_t>::max();
        if (stride == 0) return vals.empty() ? kNpos : 0;
        if (buckets.empty()) return kNpos;
        const size_t mask = buckets.size() - 1;
        size_t slot = static_cast<size_t>(hashKey(k, stride)) & mask;
        while (buckets[slot] != 0) {
            const size_t idx = static_cast<size_t>(buckets[slot] - 1);
            if (equalKey(idx, k)) return idx;
            slot = (slot + 1) & mask;
        }
        return kNpos;
    }
    size_t findOrInsert(const uint16_t* k) {
        if (stride == 0) {
            if (vals.empty()) vals.push_back(DpVal{});
            return 0;
        }
        if (buckets.empty()) buckets.assign(16, 0);
        else if ((vals.size() + 1) * 2 >= buckets.size()) rehash(buckets.size() * 2);
        const size_t mask = buckets.size() - 1;
        size_t slot = static_cast<size_t>(hashKey(k, stride)) & mask;
        while (buckets[slot] != 0) {
            const size_t idx = static_cast<size_t>(buckets[slot] - 1);
            if (equalKey(idx, k)) return idx;
            slot = (slot + 1) & mask;
        }
        const size_t idx = vals.size();
        keys.insert(keys.end(), k, k + stride);
        vals.push_back(DpVal{});
        buckets[slot] = static_cast<uint32_t>(idx + 1);
        return idx;
    }
};

}  // namespace
// FILE repeat_wiring.cpp PART 5/6 LINES 1-298
namespace {

// Exact upper tail P(X >= c) of Gamma-Poisson (negative binomial) with gamma shape r and mean m.
double countUpperTail(double c, double r, double m) noexcept {
    if (!(m > 0.0) || !(r > 0.0) || !std::isfinite(c)) return 1.0;
    const long n = std::max(0L, std::lround(c));
    if (n <= 0L) return 1.0;
    const double q = m / (r + m);
    const double nd = static_cast<double>(n);
    if (nd <= m) {  // the tail is not small here, so the complement is accurate
        double logp = -r * std::log1p(m / r), below = 0.0;
        for (long k = 0; k < n; ++k) {
            below += std::exp(logp);
            logp += std::log((static_cast<double>(k) + r) / (static_cast<double>(k) + 1.0)) + std::log(q);
        }
        return std::min(1.0, std::max(0.0, 1.0 - below));
    }
    // Above the mean the terms fall: sum the tail itself, so that very small values stay correct.
    const double log_first = std::lgamma(nd + r) - std::lgamma(r) - std::lgamma(nd + 1.0) - r * std::log1p(m / r) + nd * std::log(q);
    double term = 1.0, sum = 1.0;
    for (double k = nd; ; k += 1.0) {
        const double ratio = (k + r) / (k + 1.0) * q;
        term *= ratio;
        sum += term;
        if (term <= sum * 1e-17 * (1.0 - std::max(ratio, q))) break;
    }
    return std::min(1.0, std::exp(log_first + std::log(sum)));
}

double scoreTableExact(const Region& region, const ExposureSchema& sch, const StatePrep& sp,
                       const std::vector<int>& r, const std::vector<int>& c,
                       const std::vector<int>& tbl, double eps_circ) {
    const size_t rk = static_cast<size_t>(sp.R) * static_cast<size_t>(sp.K);
    double log_u = sp.log_margin_const;
    for (size_t idx = 0; idx < rk; ++idx) log_u -= logFact(tbl[idx]);
    if (!sp.active_bodies.empty()) {
        const double share = singleTrailShare(sp.R, sp.K, r, c, tbl, sp.active_bodies);
        const double wt = (1.0 - eps_circ) * share + eps_circ * (1.0 - share);
        if (!(wt > 0.0)) return -kInf;
        log_u += std::log(wt);
    }
    double log_lg = 0.0;
    for (int h = 0; h < sp.H; ++h) {
        const size_t hu = static_cast<size_t>(h);
        const ChannelExposure& ce = sch.channels[hu];
        if (ce.obs_count <= 0) continue;
        const Channel& ch = region.channels[hu];
        double s_h = 0.0, sum_mloge = 0.0;
        for (size_t idx = 0; idx < rk; ++idx) {
            if (ch.observed[idx] == 0) continue;
            const int aij = tbl[idx];
            const double eij = (aij > 0) ? (static_cast<double>(aij) * ch.opportunity[idx]) : ce.eta;
            s_h += eij;
            if (ch.counts[idx] > 0.0) sum_mloge += ch.counts[idx] * std::log(eij);
        }
        log_lg += sum_mloge + sp.chan_const[hu] - (ce.rho + ce.m_total) * std::log(ce.beta + s_h);
    }
    return log_u + log_lg;
}

struct DpPassOut {
    double log_z_prior = -kInf, log_z_frc = -kInf, log_lg_all = -kInf, log_lg_frc = -kInf;
    std::vector<double> log_num_s;
    std::vector<double> log_exp_p, log_exp_l, log_pres_p, log_pres_l, log_excl_p, log_excl_l;
    std::vector<int> map_table;
};

// Q3: Carries exact empty-cell counts per MaskGroup and exact copy counts per CopyGroup to the
// terminal layer so S_h is known exactly at termination (zero quadrature); E_prior[S_h] for L_bad
// is read directly from the terminal layer's prior weights in the same pass.
DpPassOut runSingleDpPass(const Region& region, const ExposureSchema& sch, const StatePrep& sp,
                          const std::vector<int>& r, const std::vector<int>& c, bool use_tree,
                          bool want_marginals, bool want_map) {
    DpPassOut out;
    const int R = sp.R, K = sp.K, H = sp.H;
    const int B = static_cast<int>(sp.active_bodies.size());
    const int M = static_cast<int>(sch.mask_groups.size());
    const int U = static_cast<int>(sch.copy_groups.size());
    const size_t rk = static_cast<size_t>(R) * static_cast<size_t>(K);
    out.log_num_s.assign(static_cast<size_t>(H), -kInf);
    if (want_marginals) {
        out.log_exp_p.assign(rk, -kInf);
        out.log_exp_l.assign(rk, -kInf);
        out.log_pres_p.assign(rk, -kInf);
        out.log_pres_l.assign(rk, -kInf);
        out.log_excl_p.assign(rk, -kInf);
        out.log_excl_l.assign(rk, -kInf);
    }

    std::vector<int> bodies_before(static_cast<size_t>(R) + 1, 0);
    for (int i = 0; i < R; ++i) {
        bodies_before[static_cast<size_t>(i + 1)] =
            bodies_before[static_cast<size_t>(i)] + (sp.row_body_idx[static_cast<size_t>(i)] >= 0 ? 1 : 0);
    }

    std::vector<std::vector<double>> cell_ll(rk);
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < K; ++j) {
            const size_t idx = static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j);
            const int cap = std::min(r[static_cast<size_t>(i)], c[static_cast<size_t>(j)]);
            cell_ll[idx].assign(static_cast<size_t>(cap) + 1, 0.0);
            for (int v = 0; v <= cap; ++v) {
                double ll = 0.0;
                for (int h = 0; h < H; ++h) {
                    const Channel& ch = region.channels[static_cast<size_t>(h)];
                    if (ch.observed[idx] != 0 && ch.counts[idx] > 0.0) {
                        const double eij =
                            (v > 0) ? (static_cast<double>(v) * ch.opportunity[idx]) : sch.channels[static_cast<size_t>(h)].eta;
                        ll += ch.counts[idx] * std::log(eij);
                    }
                }
                cell_ll[idx][static_cast<size_t>(v)] = ll;
            }
        }
    }

    auto layerStride = [&](int i) -> size_t {
        const int col_len = (i == 0 || i == R) ? 0 : std::max(0, K - 1);
        const int mask_len = (i == 0) ? 0 : M;
        const int copy_len = (i == 0) ? 0 : U;
        const int kb = bodies_before[static_cast<size_t>(i)];
        const int conn_len = (use_tree && kb > 0 && kb < B) ? kb : 0;
        return static_cast<size_t>(col_len + mask_len + copy_len + conn_len);
    };

    std::vector<DpLayer> layers(static_cast<size_t>(R) + 1);
    for (int i = 0; i <= R; ++i) layers[static_cast<size_t>(i)].stride = layerStride(i);
    const double init_lp = sp.log_margin_const - (use_tree ? sp.log_body_denom : 0.0);
    layers[0].vals.push_back(DpVal{init_lp, init_lp, sp.forced_ok ? init_lp : -kInf, sp.forced_ok ? init_lp : -kInf});

    std::vector<int> rem_c(static_cast<size_t>(K), 0);
    std::vector<int> a_row(static_cast<size_t>(K), 0);
    std::vector<uint16_t> empty_cnt(static_cast<size_t>(M), 0);
    std::vector<uint16_t> copy_cnt(static_cast<size_t>(U), 0);
    std::vector<uint16_t> dest(static_cast<size_t>(B), 0);
    std::vector<uint16_t> next_key;

    auto forEachTransition = [&](int i, size_t s_idx, auto&& emit) {
        const DpLayer& cur = layers[static_cast<size_t>(i)];
        const int kb = bodies_before[static_cast<size_t>(i)];
        if (i == 0) {
            rem_c = c;
            std::fill(empty_cnt.begin(), empty_cnt.end(), 0);
            std::fill(copy_cnt.begin(), copy_cnt.end(), 0);
        } else {
            const uint16_t* kp = cur.keys.data() + s_idx * cur.stride;
            size_t pos = 0;
            int sum_prev = 0;
            for (int j = 0; j < K - 1; ++j) {
                rem_c[static_cast<size_t>(j)] = static_cast<int>(kp[pos++]);
                sum_prev += rem_c[static_cast<size_t>(j)];
            }
            rem_c[static_cast<size_t>(K - 1)] = sp.row_suf[static_cast<size_t>(i)] - sum_prev;
            for (int m = 0; m < M; ++m) empty_cnt[static_cast<size_t>(m)] = kp[pos++];
            for (int u = 0; u < U; ++u) copy_cnt[static_cast<size_t>(u)] = kp[pos++];
            if (use_tree && kb > 0 && kb < B) {
                for (int u = 0; u < kb; ++u) dest[static_cast<size_t>(u)] = kp[pos++];
            }
        }
        const int next_i = i + 1;
        const size_t next_stride = layers[static_cast<size_t>(next_i)].stride;
        next_key.resize(next_stride);
        const int ri = r[static_cast<size_t>(i)];
        const int b = sp.row_body_idx[static_cast<size_t>(i)];
        const int fc = sp.forced_row_col[static_cast<size_t>(i)];

        auto dfs = [&](auto& self, int col, int rem_r, int cols_from_here) -> void {
            if (col == K - 1) {
                if (rem_r > rem_c[static_cast<size_t>(col)]) return;
                a_row[static_cast<size_t>(col)] = rem_r;
                double row_lp = 0.0, row_ll = 0.0;
                for (int j = 0; j < K; ++j) {
                    const int v = a_row[static_cast<size_t>(j)];
                    row_lp -= logFact(v);
                    row_ll += cell_ll[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)]
                                     [static_cast<size_t>(v)];
                }
                row_ll += row_lp;
                const bool row_frc = (fc < 0) || (a_row[static_cast<size_t>(fc)] == ri);
                size_t pos = 0;
                if (next_i < R) {
                    for (int j = 0; j < K - 1; ++j) {
                        next_key[pos++] = static_cast<uint16_t>(rem_c[static_cast<size_t>(j)] - a_row[static_cast<size_t>(j)]);
                    }
                }
                for (int m = 0; m < M; ++m) {
                    uint16_t add_e = 0;
                    const auto& mask = sch.mask_groups[static_cast<size_t>(m)].mask;
                    for (int j = 0; j < K; ++j) {
                        if (mask[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)] != 0 &&
                            a_row[static_cast<size_t>(j)] == 0) {
                            ++add_e;
                        }
                    }
                    next_key[pos++] = static_cast<uint16_t>(empty_cnt[static_cast<size_t>(m)] + add_e);
                }
                for (int u = 0; u < U; ++u) {
                    uint16_t add_c = 0;
                    const auto& mask = sch.copy_groups[static_cast<size_t>(u)].mask;
                    for (int j = 0; j < K; ++j) {
                        if (mask[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)] != 0) {
                            add_c = static_cast<uint16_t>(add_c + static_cast<uint16_t>(a_row[static_cast<size_t>(j)]));
                        }
                    }
                    next_key[pos++] = static_cast<uint16_t>(copy_cnt[static_cast<size_t>(u)] + add_c);
                }
                if (!use_tree || b < 0) {
                    if (use_tree && kb > 0 && kb < B) {
                        for (int u = 0; u < kb; ++u) next_key[pos++] = dest[static_cast<size_t>(u)];
                    }
                    emit(next_key.data(), a_row, row_lp, row_ll, row_frc);
                    return;
                }
                // Directed Matrix-Tree frontier transition for active body b == kb.
                int body_exit_sum = 0;
                for (int v = 0; v < B; ++v) {
                    body_exit_sum += a_row[static_cast<size_t>(sp.active_bodies[static_cast<size_t>(v)].exit)];
                }
                for (int p = 0; p <= B; ++p) {
                    if (p == b) continue;
                    const int ew = (p < B)
                                       ? a_row[static_cast<size_t>(sp.active_bodies[static_cast<size_t>(p)].exit)]
                                       : (ri - body_exit_sum);
                    if (ew <= 0) continue;
                    if (p < b && static_cast<int>(dest[static_cast<size_t>(p)]) == b) continue;  // directed cycle
                    const uint16_t td = (p < b) ? dest[static_cast<size_t>(p)] : static_cast<uint16_t>(p);
                    if (b + 1 < B) {
                        size_t cpos = pos;
                        for (int u = 0; u < b; ++u) {
                            next_key[cpos++] = (static_cast<int>(dest[static_cast<size_t>(u)]) == b) ? td : dest[static_cast<size_t>(u)];
                        }
                        next_key[cpos] = td;
                    }
                    const double lew = std::log(static_cast<double>(ew));
                    emit(next_key.data(), a_row, row_lp + lew, row_ll + lew, row_frc);
                }
                return;
            }
            const int rest = cols_from_here - rem_c[static_cast<size_t>(col)];
            const int lo = std::max(0, rem_r - rest);
            const int hi = std::min(rem_r, rem_c[static_cast<size_t>(col)]);
            for (int v = lo; v <= hi; ++v) {
                a_row[static_cast<size_t>(col)] = v;
                self(self, col + 1, rem_r - v, rest);
            }
        };
        dfs(dfs, 0, ri, sp.row_suf[static_cast<size_t>(i)]);
    };

    for (int i = 0; i < R; ++i) {
        DpLayer& nxt = layers[static_cast<size_t>(i + 1)];
        const size_t n_cur = layers[static_cast<size_t>(i)].vals.size();
        for (size_t s_idx = 0; s_idx < n_cur; ++s_idx) {
            const DpVal sv = layers[static_cast<size_t>(i)].vals[s_idx];
            forEachTransition(i, s_idx, [&](const uint16_t* nkey, const std::vector<int>&, double wp, double wl, bool rfrc) {
                const size_t t_idx = nxt.findOrInsert(nkey);
                DpVal& tv = nxt.vals[t_idx];
                tv.lp_all = logAddExp(tv.lp_all, sv.lp_all + wp);
                tv.ll_all = logAddExp(tv.ll_all, sv.ll_all + wl);
                if (rfrc && sv.lp_frc > -kInf) {
                    tv.lp_frc = logAddExp(tv.lp_frc, sv.lp_frc + wp);
                    tv.ll_frc = logAddExp(tv.ll_frc, sv.ll_frc + wl);
                }
            });
        }
    }

    const DpLayer& term = layers[static_cast<size_t>(R)];
    const size_t n_term = term.vals.size();
    std::vector<double> bwd_p(want_marginals ? n_term : 0, 0.0);
    std::vector<double> bwd_l((want_marginals || want_map) ? n_term : 0, -kInf);
    std::vector<std::vector<double>> bwd_max(want_map ? static_cast<size_t>(R) + 1 : 0);
    if (want_map) bwd_max[static_cast<size_t>(R)].assign(n_term, -kInf);

    for (size_t t = 0; t < n_term; ++t) {
        const uint16_t* kp = term.stride > 0 ? &term.keys[t * term.stride] : nullptr;
        double term_ll = 0.0;
        for (int h = 0; h < H; ++h) {
            const size_t hu = static_cast<size_t>(h);
            const ChannelExposure& ce = sch.channels[hu];
            if (ce.obs_count <= 0) continue;
            double s_h = sp.base_s[hu] + ce.eta * static_cast<double>(kp[ce.mask_group]);
            for (const auto& ct : ce.copy_terms) {
                s_h += ct.second * static_cast<double>(kp[M + ct.first]);
            }
            term_ll += sp.chan_const[hu] - (ce.rho + ce.m_total) * std::log(ce.beta + s_h);
            out.log_num_s[hu] = logAddExp(out.log_num_s[hu], term.vals[t].lp_all + std::log(s_h));
        }
        out.log_z_prior = logAddExp(out.log_z_prior, term.vals[t].lp_all);
        out.log_z_frc = logAddExp(out.log_z_frc, term.vals[t].lp_frc);
        out.log_lg_all = logAddExp(out.log_lg_all, term.vals[t].ll_all + term_ll);
        out.log_lg_frc = logAddExp(out.log_lg_frc, term.vals[t].ll_frc + term_ll);
        if (want_marginals) bwd_l[t] = term_ll;
        if (want_map) bwd_max[static_cast<size_t>(R)][t] = term_ll;
    }

    if (want_marginals || want_map) {
        for (int i = R - 1; i >= 0; --i) {
            const size_t n_cur = layers[static_cast<size_t>(i)].vals.size();
            const DpLayer& nxt = layers[static_cast<size_t>(i + 1)];
            std::vector<double> prev_bp(want_marginals ? n_cur : 0, -kInf);
            std::vector<double> prev_bl(want_marginals ? n_cur : 0, -kInf);
            if (want_map) bwd_max[static_cast<size_t>(i)].assign(n_cur, -kInf);
            for (size_t s_idx = 0; s_idx < n_cur; ++s_idx) {
                const DpVal sv = layers[static_cast<size_t>(i)].vals[s_idx];
                forEachTransition(i, s_idx, [&](const uint16_t* nkey, const std::vector<int>& av, double wp, double wl, bool) {
                    const size_t t_idx = nxt.find(nkey);
                    if (t_idx == std::numeric_limits<size_t>::max()) return;
                    if (want_marginals) {
                        const double step_p = wp + bwd_p[t_idx];
                        const double step_l = wl + bwd_l[t_idx];
                        prev_bp[s_idx] = logAddExp(prev_bp[s_idx], step_p);
                        prev_bl[s_idx] = logAddExp(prev_bl[s_idx], step_l);
                        const double path_p = sv.lp_all + step_p;
                        const double path_l = sv.ll_all + step_l;
                        const int ri = r[static_cast<size_t>(i)];
                        for (int j = 0; j < K; ++j) {
                            const int aij = av[static_cast<size_t>(j)];
                            if (aij <= 0) continue;
                            const size_t idx = static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j);
                            const double la = std::log(static_cast<double>(aij));
                            out.log_exp_p[idx] = logAddExp(out.log_exp_p[idx], path_p + la);
                            out.log_exp_l[idx] = logAddExp(out.log_exp_l[idx], path_l + la);
                            out.log_pres_p[idx] = logAddExp(out.log_pres_p[idx], path_p);
                            out.log_pres_l[idx] = logAddExp(out.log_pres_l[idx], path_l);
                            if (aij == ri && ri == c[static_cast<size_t>(j)]) {
                                out.log_excl_p[idx] = logAddExp(out.log_excl_p[idx], path_p);
                                out.log_excl_l[idx] = logAddExp(out.log_excl_l[idx], path_l);
                            }
                        }
                    }
                    if (want_map) {
                        const double cand = wl + bwd_max[static_cast<size_t>(i + 1)][t_idx];
                        if (cand > bwd_max[static_cast<size_t>(i)][s_idx]) bwd_max[static_cast<size_t>(i)][s_idx] = cand;
                    }
                });
            }
            if (want_marginals) {
                bwd_p.swap(prev_bp);
                bwd_l.swap(prev_bl);
            }
        }
        if (want_map && !bwd_max[0].empty() && bwd_max[0][0] > -kInf) {
            out.map_table.assign(rk, 0);
            size_t s_idx = 0;
            for (int i = 0; i < R; ++i) {
                const DpLayer& nxt = layers[static_cast<size_t>(i + 1)];
                double best_v = -kInf;
                size_t best_t = 0;
                std::vector<int> best_row(static_cast<size_t>(K), 0);
                forEachTransition(i, s_idx, [&](const uint16_t* nkey, const std::vector<int>& av, double, double wl, bool) {
                    const size_t t_idx = nxt.find(nkey);
                    if (t_idx == std::numeric_limits<size_t>::max()) return;
                    const double cand = wl + bwd_max[static_cast<size_t>(i + 1)][t_idx];
                    if (cand > best_v) {
                        best_v = cand;
                        best_t = t_idx;
                        best_row = av;
                    }
                });
                for (int j = 0; j < K; ++j) {
                    out.map_table[static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j)] =
                        best_row[static_cast<size_t>(j)];
                }
                s_idx = best_t;
            }
        }
    }
    return out;
}

StateEval evalStateDP(const Region& region, const ExposureSchema& sch, int total_c,
                      const std::vector<int>& r, const std::vector<int>& c,
                      const std::vector<std::pair<int, int>>& forced_cells, double eps_circ,
                      double w, bool want_marginals, bool want_map) {
    StateEval ev;
    const StatePrep sp = prepareState(region, sch, total_c, r, c, forced_cells);
    const bool has_bodies = !sp.active_bodies.empty();
    // Q2: w_trail(A) = (1 - 2*eps_circ)*share(A) + eps_circ; both weights are non-negative (eps_circ < 0.5).
    const double w_tree = has_bodies ? (1.0 - 2.0 * eps_circ) : 0.0;
    const double w_plain = has_bodies ? eps_circ : 1.0;
    DpPassOut pt, pp;
    if (w_tree > 0.0) pt = runSingleDpPass(region, sch, sp, r, c, true, want_marginals, want_map);
    if (w_plain > 0.0) pp = runSingleDpPass(region, sch, sp, r, c, false, want_marginals, want_map);

    auto comb = [&](double a, double b) noexcept {
        const double ta = (w_tree > 0.0 && a > -kInf) ? (std::log(w_tree) + a) : -kInf;
        const double tb = (w_plain > 0.0 && b > -kInf) ? (std::log(w_plain) + b) : -kInf;
        return logAddExp(ta, tb);
    };
    const size_t rk = static_cast<size_t>(sp.R) * static_cast<size_t>(sp.K);
    std::vector<double> log_num_s(static_cast<size_t>(sp.H), -kInf);
    for (int h = 0; h < sp.H; ++h) {
        const size_t hu = static_cast<size_t>(h);
        log_num_s[hu] = comb(w_tree > 0.0 ? pt.log_num_s[hu] : -kInf, w_plain > 0.0 ? pp.log_num_s[hu] : -kInf);
    }
    std::vector<double> exp_p, exp_l, pres_p, pres_l, excl_p, excl_l;
    if (want_marginals) {
        exp_p.resize(rk); exp_l.resize(rk); pres_p.resize(rk);
        pres_l.resize(rk); excl_p.resize(rk); excl_l.resize(rk);
        for (size_t idx = 0; idx < rk; ++idx) {
            exp_p[idx] = comb(w_tree > 0.0 ? pt.log_exp_p[idx] : -kInf, w_plain > 0.0 ? pp.log_exp_p[idx] : -kInf);
            exp_l[idx] = comb(w_tree > 0.0 ? pt.log_exp_l[idx] : -kInf, w_plain > 0.0 ? pp.log_exp_l[idx] : -kInf);
            pres_p[idx] = comb(w_tree > 0.0 ? pt.log_pres_p[idx] : -kInf, w_plain > 0.0 ? pp.log_pres_p[idx] : -kInf);
            pres_l[idx] = comb(w_tree > 0.0 ? pt.log_pres_l[idx] : -kInf, w_plain > 0.0 ? pp.log_pres_l[idx] : -kInf);
            excl_p[idx] = comb(w_tree > 0.0 ? pt.log_excl_p[idx] : -kInf, w_plain > 0.0 ? pp.log_excl_p[idx] : -kInf);
            excl_l[idx] = comb(w_tree > 0.0 ? pt.log_excl_l[idx] : -kInf, w_plain > 0.0 ? pp.log_excl_l[idx] : -kInf);
        }
    }
    if (want_map) {
        for (const std::vector<int>* cand : {&pt.map_table, &pp.map_table}) {
            if (cand->size() != rk) continue;
            const double sc = scoreTableExact(region, sch, sp, r, c, *cand, eps_circ);
            if (sc > ev.map_log_score) {
                ev.map_log_score = sc;
                ev.map_table = *cand;
            }
        }
    }
    finalizeStateEval(ev, sp, sch, w, comb(pt.log_z_prior, pp.log_z_prior), comb(pt.log_z_frc, pp.log_z_frc),
                      comb(pt.log_lg_all, pp.log_lg_all), comb(pt.log_lg_frc, pp.log_lg_frc), log_num_s,
                      want_marginals, exp_p, exp_l, pres_p, pres_l, excl_p, excl_l);
    return ev;
}

}  // namespace
// FILE repeat_wiring.cpp PART 6/6 LINES 1-298
namespace {

struct EvalEntry {
    int total_c = 0;
    std::vector<int> r;
    std::vector<int> c;
    StateEval ev;
    double log_base_prior = 0.0;
    double log_depth_raw = 0.0;
    double log_other_ll = 0.0;
    int hidden_copies = 0;
    int body_n = -1;
};

double depthLogPriorForState(const Region& region, const BranchBounds& bb, int total_c,
                             const std::vector<int>& r, const std::vector<int>& c,
                             QueryKind kind, int body_n, double sigma) noexcept {
    if ((kind == QueryKind::Tandem || kind == QueryKind::LoopRival) && region.depth_ratio.present) {
        const double obs = std::log(region.depth_ratio.ratio) - region.depth_ratio.center;
        const double sd = region.depth_ratio.sd;
        if (body_n == 0) return obs > 0.0 ? -0.5 * (obs / sd) * (obs / sd) : 0.0;
        const double exp_r = std::log(2.0 * static_cast<double>(body_n) / static_cast<double>(body_n + 1));
        const double z = (obs - exp_r) / sd;
        return -0.5 * z * z;
    }
    auto term = [&](double d, int copies) noexcept -> double {
        if (!(d > 0.0)) return 0.0;
        const double ref = copies > 0 ? static_cast<double>(copies) : 0.1;
        const double z = (std::log(d) - std::log(ref)) / sigma;
        return -0.5 * z * z;
    };
    double ld = term(region.core_depth, total_c);
    for (int i = 0; i < region.numEntries(); ++i) {
        const size_t iu = static_cast<size_t>(i);
        if (bb.r_sink[iu] == 0 && bb.r_body[iu] < 0) ld += term(region.entry_depths[iu], r[iu]);
    }
    for (int j = 0; j < region.numExits(); ++j) {
        const size_t ju = static_cast<size_t>(j);
        if (bb.c_sink[ju] == 0 && bb.c_body[ju] < 0) ld += term(region.exit_depths[ju], c[ju]);
    }
    for (const BodyPair& bp : region.bodies) {
        const double de = region.entry_depths[static_cast<size_t>(bp.entry)];
        const double dx = region.exit_depths[static_cast<size_t>(bp.exit)];
        const double db = (de > 0.0 && dx > 0.0) ? std::sqrt(de * dx) : std::max(de, dx);
        ld += term(db, c[static_cast<size_t>(bp.exit)]);
    }
    return ld;
}

void computeNextEvidence(const Region& region, const ExposureSchema& sch, const Settings& settings,
                         const std::vector<EvalEntry>& states, int best_idx, int second_idx,
                         double p_cur, Result& res) {
    const int H = static_cast<int>(region.channels.size());
    res.channel_expected_loss_reduction.assign(static_cast<size_t>(H), 0.0);
    if (H == 0 || best_idx < 0) return;
    const size_t rk = static_cast<size_t>(region.numEntries()) * static_cast<size_t>(region.numExits());
    const StateEval& b_ev = states[static_cast<size_t>(best_idx)].ev;
    if (b_ev.map_table.size() != rk) return;
    std::vector<double> a1(rk, 0.0), a2(rk, 0.0);
    for (size_t idx = 0; idx < rk; ++idx) a1[idx] = static_cast<double>(b_ev.map_table[idx]);
    double q1 = std::min(1.0 - 1e-9, std::max(1e-9, p_cur));
    double q2 = 1.0 - q1;
    if (second_idx >= 0 && states[static_cast<size_t>(second_idx)].ev.map_table.size() == rk) {
        for (size_t idx = 0; idx < rk; ++idx) {
            a2[idx] = static_cast<double>(states[static_cast<size_t>(second_idx)].ev.map_table[idx]);
        }
    } else if (b_ev.edge_expected.size() == rk) {
        a2 = b_ev.edge_expected;
    } else {
        return;
    }
    static constexpr std::array<double, 7> kGhX = {-2.6519613568, -1.6735516288, -0.8162878829, 0.0,
                                                   0.8162878829,  1.6735516288,  2.6519613568};
    static constexpr std::array<double, 7> kGhW = {0.0005482689, 0.0307571240, 0.2401231786, 0.4571428571,
                                                   0.2401231786, 0.0307571240, 0.0005482689};
    const double base_loss = std::min(1.0, settings.lambda * std::min(q1, q2));
    const double logit_p = std::log(q1 / q2);
    double best_score = 0.0;
    for (int h = 0; h < H; ++h) {
        const size_t hu = static_cast<size_t>(h);
        const ChannelExposure& ce = sch.channels[hu];
        if (ce.obs_count <= 0) continue;
        const Channel& ch = region.channels[hu];
        double mu1 = 0.0, var1 = 0.0, mu2 = 0.0, var2 = 0.0;
        for (size_t idx = 0; idx < rk; ++idx) {
            if (ch.observed[idx] == 0) continue;
            const double e1 = a1[idx] > 0.0 ? a1[idx] * ch.opportunity[idx] : ce.eta;
            const double e2 = a2[idx] > 0.0 ? a2[idx] * ch.opportunity[idx] : ce.eta;
            const double lr = std::log(e1 / e2);
            mu1 += ce.mean * (e1 * lr - (e1 - e2));
            var1 += ce.mean * e1 * lr * lr;
            mu2 += ce.mean * (e2 * (-lr) - (e2 - e1));
            var2 += ce.mean * e2 * lr * lr;
        }
        const double sd1 = std::sqrt(std::max(0.0, var1));
        const double sd2 = std::sqrt(std::max(0.0, var2));
        double exp_loss = 0.0;
        for (size_t q = 0; q < kGhX.size(); ++q) {
            const double z = kGhX[q] * 1.4142135623730950488;
            const double lp1 = logit_p + mu1 + sd1 * z;
            const double lp2 = logit_p - mu2 + sd2 * z;
            const double p1 = 1.0 / (1.0 + std::exp(-std::max(-500.0, std::min(500.0, lp1))));
            const double p2 = 1.0 / (1.0 + std::exp(-std::max(-500.0, std::min(500.0, lp2))));
            exp_loss += kGhW[q] * (q1 * std::min(1.0, settings.lambda * std::min(p1, 1.0 - p1)) +
                                   q2 * std::min(1.0, settings.lambda * std::min(p2, 1.0 - p2)));
        }
        const double kl_tie = 1e-9 * std::max(0.0, q1 * mu1 + q2 * mu2);
        const double gain = (std::max(0.0, base_loss - exp_loss) + kl_tie) / ch.cost;
        res.channel_expected_loss_reduction[hu] = gain;
        if (gain > best_score) {
            best_score = gain;
            res.recommended_channel = h;
        }
    }
}

Result solveEngine(const Region& region, const Settings& settings, QueryKind kind,
                   const std::vector<std::pair<int, int>>& joint_cells) {
    Result res;
    const Status vstat = validateInputs(region, settings, kind, joint_cells, res.reason);
    if (vstat != Status::Commit) {
        res.status = vstat;
        return res;
    }
    const CanonicalProblem cp = canonicalizeProblem(region, settings, kind, joint_cells);
    if (cp.truncated) {
        res.status = Status::RefusedSize;
        res.reason = "canonical_search_truncated";
        return res;
    }
    const Region& creg = cp.region;
    const int R = creg.numEntries(), K = creg.numExits(), H = static_cast<int>(creg.channels.size());
    const size_t rk = static_cast<size_t>(R) * static_cast<size_t>(K);
    const BranchBounds bb = buildBranchBounds(creg, settings, kind, cp.queried_body_idx);
    const ExposureSchema sch = buildExposureSchema(creg);
    const SizeEstimate est = estimateSizeInternal(creg, bb, sch, settings);
    // Q5: If any copy state pushes totals over a cap or overflows, the whole region is refused.
    if (est.over_cap) {
        res.status = Status::RefusedSize;
        res.reason = "size_cap_exceeded";
        return res;
    }
    const bool dp_ok = !est.overflow && est.col_states <= settings.max_col_states && est.dp_steps <= settings.max_dp_steps;
    const bool use_dp = (settings.solver_mode == SolverMode::ForceDP) || (settings.solver_mode == SolverMode::Auto && dp_ok);
    const double w = settings.w.value(), sigma = settings.sigma.value(), eps_circ = settings.eps_circ.value();
    const bool want_details = (kind != QueryKind::Joint);

    std::vector<EvalEntry> states;
    visitCopyStates(creg, bb, [&](int total_c, const std::vector<int>& r, const std::vector<int>& c) -> bool {
        EvalEntry ent;
        ent.total_c = total_c;
        ent.r = r;
        ent.c = c;
        ent.body_n = cp.queried_body_idx >= 0 ? c[static_cast<size_t>(creg.bodies[static_cast<size_t>(cp.queried_body_idx)].exit)] : -1;
        ent.ev = use_dp ? evalStateDP(creg, sch, total_c, r, c, cp.forced_cells, eps_circ, w, want_details, want_details)
                        : evalStateEnum(creg, sch, total_c, r, c, cp.forced_cells, eps_circ, w, want_details, want_details);
        if (!ent.ev.valid) return true;
        ent.log_depth_raw = depthLogPriorForState(creg, bb, total_c, r, c, kind, ent.body_n, sigma);
        // Q7: Hidden copy of R shows up jointly via sink copies (r[sink_row]/c[sink_col]), core_depth
        // pushing total_c upward, and other_count favouring hidden_copies > 0 via Gamma-Poisson LL.
        const int sr = bb.sink_row >= 0 ? r[static_cast<size_t>(bb.sink_row)] : 0;
        const int sc = bb.sink_col >= 0 ? c[static_cast<size_t>(bb.sink_col)] : 0;
        ent.hidden_copies = std::max(sr, sc);
        for (int h = 0; h < H; ++h) {
            const ChannelExposure& ce = sch.channels[static_cast<size_t>(h)];
            if (!(ce.other_opportunity > 0.0)) continue;
            const double eo = ent.hidden_copies > 0 ? static_cast<double>(ent.hidden_copies) * ce.other_opportunity : ce.eta;
            ent.log_other_ll += (ce.other_count > 0.0 ? ce.other_count * std::log(eo) : 0.0) -
                                std::lgamma(ce.other_count + 1.0) + ce.rho * std::log(ce.beta) +
                                std::lgamma(ce.rho + ce.other_count) - std::lgamma(ce.rho) -
                                (ce.rho + ce.other_count) * std::log(ce.beta + eo);
        }
        states.push_back(std::move(ent));
        return true;
    });
    if (states.empty()) {
        res.status = Status::BadInput;
        res.reason = "no_valid_states";
        return res;
    }

    const int n_max = std::max(0, settings.max_tandem_n);
    if (kind == QueryKind::Tandem || kind == QueryKind::LoopRival) {
        std::vector<int> n_cnt(static_cast<size_t>(n_max) + 1, 0);
        for (const EvalEntry& st : states) {
            if (st.body_n >= 0 && st.body_n <= n_max) ++n_cnt[static_cast<size_t>(st.body_n)];
        }
        for (EvalEntry& st : states) {
            if (st.body_n >= 0 && st.body_n <= n_max && n_cnt[static_cast<size_t>(st.body_n)] > 1) {
                st.log_base_prior = -std::log(static_cast<double>(n_cnt[static_cast<size_t>(st.body_n)]));
            }
        }
    }

    double top_depth = -kInf;
    for (const EvalEntry& st : states) top_depth = std::max(top_depth, st.log_depth_raw);
    const double depth_floor = top_depth - std::log(settings.depth_odds_cap);

    const size_t ns = states.size();
    std::vector<double> lw_full(ns, -kInf), lw_read(ns, -kInf), lf_full(ns, -kInf), lf_read(ns, -kInf);
    double lz_full = -kInf, lz_read = -kInf, lzf_full = -kInf, lzf_read = -kInf;
    for (size_t s = 0; s < ns; ++s) {
        const EvalEntry& st = states[s];
        const double l_all = logAddExp(w < 1.0 && st.ev.log_l_good_all > -kInf ? std::log1p(-w) + st.ev.log_l_good_all : -kInf,
                                       w > 0.0 ? std::log(w) + st.ev.log_l_bad : -kInf) + st.log_other_ll;
        double l_frc = -kInf;
        if (kind == QueryKind::Core || kind == QueryKind::Joint) {
            l_frc = logAddExp(w < 1.0 && st.ev.log_l_good_forced > -kInf ? std::log1p(-w) + st.ev.log_l_good_forced : -kInf,
                              w > 0.0 && st.ev.log_prior_forced > -kInf ? std::log(w) + st.ev.log_prior_forced + st.ev.log_l_bad : -kInf) +
                    st.log_other_ll;
        } else if (kind == QueryKind::LoopRival) {
            l_frc = (st.body_n == 0) ? l_all : -kInf;
        }
        const double ld = std::max(st.log_depth_raw, depth_floor);
        lw_full[s] = st.log_base_prior + ld + l_all;
        lw_read[s] = st.log_base_prior + l_all;
        lz_full = logAddExp(lz_full, lw_full[s]);
        lz_read = logAddExp(lz_read, lw_read[s]);
        if (l_frc > -kInf) {
            lf_full[s] = st.log_base_prior + ld + l_frc;
            lf_read[s] = st.log_base_prior + l_frc;
            lzf_full = logAddExp(lzf_full, lf_full[s]);
            lzf_read = logAddExp(lzf_read, lf_read[s]);
        }
    }

    double var_scale_full = 1.0, var_scale_read = 1.0;
    const double p_var = settings.variant_prior.value();
    if (creg.near_match.present && creg.near_match.exact_reads > 0.0 && p_var > 0.0) {
        const double ex = creg.near_match.exact_reads, nk = creg.near_match.near_reads;
        const double mu0 = std::max(1e-12, creg.near_match.near_rate.value() * ex);
        const double lp0 = (nk > 0.0 ? nk * std::log(mu0) : 0.0) - mu0 - std::lgamma(nk + 1.0);
        double lzv_f = -kInf, lzv_r = -kInf;
        for (size_t s = 0; s < ns; ++s) {
            const double mu1 = mu0 + ex / static_cast<double>(std::max(1, states[s].total_c));
            const double lp1 = (nk > 0.0 ? nk * std::log(mu1) : 0.0) - mu1 - std::lgamma(nk + 1.0);
            lzv_f = logAddExp(lzv_f, std::log(p_var) + lw_full[s] + lp1);
            lzv_r = logAddExp(lzv_r, std::log(p_var) + lw_read[s] + lp1);
        }
        const double lzh0_f = std::log1p(-p_var) + lz_full + lp0;
        const double lzh0_r = std::log1p(-p_var) + lz_read + lp0;
        res.posterior_variant = std::exp(lzv_f - logAddExp(lzh0_f, lzv_f));
        var_scale_full = 1.0 - res.posterior_variant;
        var_scale_read = 1.0 - std::exp(lzv_r - logAddExp(lzh0_r, lzv_r));
    }

    if (kind == QueryKind::Joint) {
        res.status = Status::Undecided;
        res.posterior_j = (lzf_full > -kInf) ? std::min(1.0, std::max(0.0, var_scale_full * std::exp(lzf_full - lz_full))) : 0.0;
        return res;
    }

    int best_idx = -1, second_idx = -1;
    double best_p = -1.0, second_p = -1.0;
    res.edge_expected.assign(rk, 0.0);
    res.edge_present_prob.assign(rk, 0.0);
    res.edge_exclusive_prob.assign(rk, 0.0);
    if (kind == QueryKind::Tandem || kind == QueryKind::LoopRival) {
        res.posterior_n.assign(static_cast<size_t>(n_max) + 1, 0.0);
    }
    std::vector<double> post_n_read((kind == QueryKind::Tandem || kind == QueryKind::LoopRival) ? static_cast<size_t>(n_max) + 1 : 0, 0.0);

    for (size_t s = 0; s < ns; ++s) {
        const double ps = var_scale_full * std::exp(lw_full[s] - lz_full);
        const double pr = var_scale_read * std::exp(lw_read[s] - lz_read);
        if (states[s].hidden_copies > 0) res.posterior_hidden_copy += ps;
        if (ps > best_p) { second_p = best_p; second_idx = best_idx; best_p = ps; best_idx = static_cast<int>(s); }
        else if (ps > second_p) { second_p = ps; second_idx = static_cast<int>(s); }
        if (states[s].body_n >= 0 && states[s].body_n <= n_max && !res.posterior_n.empty()) {
            res.posterior_n[static_cast<size_t>(states[s].body_n)] += ps;
            post_n_read[static_cast<size_t>(states[s].body_n)] += pr;
        }
        const StateEval& ev = states[s].ev;
        for (int ci = 0; ci < R; ++ci) {
            const int oi = cp.row_perm[static_cast<size_t>(ci)];
            for (int cj = 0; cj < K; ++cj) {
                const int oj = cp.col_perm[static_cast<size_t>(cj)];
                const size_t cidx = static_cast<size_t>(ci) * static_cast<size_t>(K) + static_cast<size_t>(cj);
                const size_t oidx = static_cast<size_t>(oi) * static_cast<size_t>(K) + static_cast<size_t>(oj);
                res.edge_expected[oidx] += ps * ev.edge_expected[cidx];
                res.edge_present_prob[oidx] += ps * ev.edge_present[cidx];
                res.edge_exclusive_prob[oidx] += ps * ev.edge_exclusive[cidx];
            }
        }
    }

    auto fillSummary = [&](int idx, double p_val, StateSummary& dst) {
        if (idx < 0) return;
        const EvalEntry& st = states[static_cast<size_t>(idx)];
        dst.total_copies = st.total_c;
        dst.posterior = p_val;
        dst.tandem_n = st.body_n;
        dst.row_copies.assign(static_cast<size_t>(R), 0);
        dst.col_copies.assign(static_cast<size_t>(K), 0);
        dst.map_table.assign(rk, 0);
        for (int ci = 0; ci < R; ++ci) dst.row_copies[static_cast<size_t>(cp.row_perm[static_cast<size_t>(ci)])] = st.r[static_cast<size_t>(ci)];
        for (int cj = 0; cj < K; ++cj) dst.col_copies[static_cast<size_t>(cp.col_perm[static_cast<size_t>(cj)])] = st.c[static_cast<size_t>(cj)];
        if (st.ev.map_table.size() == rk) {
            for (int ci = 0; ci < R; ++ci) {
                const int oi = cp.row_perm[static_cast<size_t>(ci)];
                for (int cj = 0; cj < K; ++cj) {
                    dst.map_table[static_cast<size_t>(oi) * static_cast<size_t>(K) + static_cast<size_t>(cp.col_perm[static_cast<size_t>(cj)])] =
                        st.ev.map_table[static_cast<size_t>(ci) * static_cast<size_t>(K) + static_cast<size_t>(cj)];
                }
            }
        }
    };
    fillSummary(best_idx, best_p, res.best_state);
    fillSummary(second_idx, second_p, res.second_state);

    if (kind == QueryKind::Tandem) {
        double top_pn = -1.0;
        for (int n = 0; n <= n_max; ++n) {
            if (res.posterior_n[static_cast<size_t>(n)] > top_pn) {
                top_pn = res.posterior_n[static_cast<size_t>(n)];
                res.best_n = n;
            }
        }
        res.posterior_j = top_pn;
        res.posterior_reads_only = res.best_n >= 0 ? post_n_read[static_cast<size_t>(res.best_n)] : 0.0;
    } else {
        res.posterior_j = (lzf_full > -kInf) ? std::min(1.0, std::max(0.0, var_scale_full * std::exp(lzf_full - lz_full))) : 0.0;
        res.posterior_reads_only = (lzf_read > -kInf) ? std::min(1.0, std::max(0.0, var_scale_read * std::exp(lzf_read - lz_read))) : 0.0;
        if (kind == QueryKind::LoopRival) res.best_n = res.best_state.tandem_n;
    }

    // Fit checks under the winning state and its MAP table.
    const EvalEntry& bst = states[static_cast<size_t>(best_idx)];
    const std::vector<int>& mt = bst.ev.map_table;
    std::vector<double> f_pvals;
    bool fit_ok = (mt.size() == rk);
    for (int h = 0; h < H && fit_ok; ++h) {
        const size_t hu = static_cast<size_t>(h);
        const ChannelExposure& ce = sch.channels[hu];
        const Channel& ch = creg.channels[hu];
        if (ce.obs_count > 0) {
            double s_map = 0.0;
            for (size_t idx = 0; idx < rk; ++idx) {
                if (ch.observed[idx] != 0) s_map += mt[idx] > 0 ? static_cast<double>(mt[idx]) * ch.opportunity[idx] : ce.eta;
            }
            const double pc = countTwoSided(ce.m_total, ce.rho, ce.mean * s_map);
            res.fit.channel_total_p.push_back(pc);
            f_pvals.push_back(pc);
            if (pc < settings.fit_p_threshold) fit_ok = false;
        }
        // Q7: Even without sinks, excess other_count beyond noise rate blocks COMMIT.
        if (bst.hidden_copies == 0 && ce.other_count > 0.0) {
            const double po = countUpperTail(ce.other_count, ce.rho, ce.mean * ce.eta * (ce.other_opportunity > 0.0 ? ce.other_opportunity : 1.0));
            f_pvals.push_back(po);
            if (po < settings.fit_p_threshold) fit_ok = false;
        }
    }
    if (creg.entry_side_support >= 0.0 && creg.exit_side_support >= 0.0) {
        res.fit.attaching_entry_side = creg.entry_side_support;
        res.fit.attaching_exit_side = creg.exit_side_support;
        res.fit.attaching_total = creg.entry_side_support + creg.exit_side_support;
        res.fit.balance_p = splitTwoSided(res.fit.attaching_entry_side, res.fit.attaching_exit_side);
        f_pvals.push_back(res.fit.balance_p);
    } else if (kind == QueryKind::Core) {
        const size_t tidx = static_cast<size_t>(creg.target_entry) * static_cast<size_t>(K) + static_cast<size_t>(creg.target_exit);
        double dir = 0.0;
        for (const Channel& ch : creg.channels) if (ch.observed[tidx] != 0) dir += ch.counts[tidx];
        res.fit.attaching_total = dir;
        res.fit.attaching_entry_side = dir;
        res.fit.attaching_exit_side = dir;
    } else {
        const BodyPair& qbp = creg.bodies[static_cast<size_t>(cp.queried_body_idx)];
        const int eval_n = (kind == QueryKind::LoopRival) ? 0 : res.best_n;
        double in_b = 0.0, out_b = 0.0, self_b = 0.0, non_b = 0.0;
        for (const Channel& ch : creg.channels) {
            for (int i = 0; i < R; ++i) {
                for (int j = 0; j < K; ++j) {
                    const size_t idx = static_cast<size_t>(i) * static_cast<size_t>(K) + static_cast<size_t>(j);
                    if (ch.observed[idx] == 0) continue;
                    if (i == qbp.entry && j == qbp.exit) self_b += ch.counts[idx];
                    else if (j == qbp.exit) in_b += ch.counts[idx];
                    else if (i == qbp.entry) out_b += ch.counts[idx];
                    else if (mt.size() == rk && mt[idx] > 0) non_b += ch.counts[idx];
                }
            }
        }
        if (eval_n == 0) {
            res.fit.attaching_total = res.fit.attaching_entry_side = res.fit.attaching_exit_side = non_b;
        } else {
            res.fit.attaching_entry_side = in_b;
            res.fit.attaching_exit_side = out_b;
            res.fit.attaching_total = in_b + out_b + (eval_n >= 2 ? self_b : 0.0);
            res.fit.balance_p = splitTwoSided(in_b, out_b);
            f_pvals.push_back(res.fit.balance_p);
            if (eval_n >= 2 && self_b < 1.0) fit_ok = false;
        }
    }
    if (res.fit.balance_p < settings.fit_p_threshold) fit_ok = false;
    if (creg.depth_ratio.present && !creg.depth_ratio.control_devs.empty()) {
        const double obs = std::log(creg.depth_ratio.ratio) - creg.depth_ratio.center;
        const int rn = (kind == QueryKind::LoopRival) ? 0 : res.best_n;
        size_t beyond = 0;
        if (rn >= 1) {
            const double dev = std::fabs(obs - std::log(2.0 * static_cast<double>(rn) / static_cast<double>(rn + 1)));
            for (double x : creg.depth_ratio.control_devs) if (std::fabs(x) >= dev) ++beyond;
            res.fit.ratio_p = (1.0 + static_cast<double>(beyond)) / (1.0 + static_cast<double>(creg.depth_ratio.control_devs.size()));
            f_pvals.push_back(res.fit.ratio_p);
            if (res.fit.ratio_p < settings.fit_p_threshold) fit_ok = false;
        } else {
            for (double x : creg.depth_ratio.control_devs) if (x <= obs) ++beyond;
            res.fit.ratio_p = (1.0 + static_cast<double>(beyond)) / (1.0 + static_cast<double>(creg.depth_ratio.control_devs.size()));
            if (!(res.fit.ratio_p < settings.fit_p_threshold)) fit_ok = false;
        }
    } else if (creg.core_depth > 0.0) {
        const double z = (std::log(creg.core_depth) - std::log(static_cast<double>(bst.total_c))) / sigma;
        res.fit.core_depth_p = normalTwoSided(z);
        f_pvals.push_back(res.fit.core_depth_p);
        if (res.fit.core_depth_p < settings.fit_p_threshold) fit_ok = false;
    }
    if (creg.near_match.present) {
        res.fit.near_p = creg.near_match.empirical_p < 1.0
                             ? creg.near_match.empirical_p
                             : poissonUpperTail(creg.near_match.near_reads, creg.near_match.near_rate.value() * creg.near_match.exact_reads);
        f_pvals.push_back(res.fit.near_p);
        if (creg.near_match.near_reads >= 2.0 && res.fit.near_p < settings.fit_p_threshold) fit_ok = false;
    }
    res.fit.fisher_p = fisherCombine(f_pvals);
    if (res.fit.fisher_p < settings.fit_p_threshold) fit_ok = false;
    if (res.fit.attaching_total < settings.min_attach_total ||
        res.fit.attaching_entry_side < settings.min_attach_side ||
        res.fit.attaching_exit_side < settings.min_attach_side) {
        fit_ok = false;
    }
    res.fit.passed = fit_ok;

    const double thr = 1.0 / (1.0 + settings.lambda);
    if (1.0 - res.posterior_j <= thr) {
        if (kind == QueryKind::Tandem && res.best_n >= n_max) {
            res.status = Status::Undecided;
            res.reason = "copy_number_at_bound";
        } else if (res.posterior_reads_only < settings.reads_only_floor) {
            res.status = Status::Undecided;
            res.reason = "depth_carried";
        } else if (!res.fit.passed) {
            res.status = Status::Undecided;
            res.reason = "fit_check_failed";
        } else {
            res.status = Status::Commit;
            res.reason = "commit";
        }
    } else if (kind != QueryKind::Tandem && res.posterior_j <= thr) {
        res.status = Status::Contradict;
        res.reason = "contradict";
    } else {
        res.status = Status::Undecided;
        res.reason = "posterior_undecided";
    }
    if (res.status == Status::Undecided) computeNextEvidence(creg, sch, settings, states, best_idx, second_idx, res.posterior_j, res);
    return res;
}

}  // namespace

Result solveCore(const Region& region, const Settings& settings) { return solveEngine(region, settings, QueryKind::Core, {}); }
Result solveTandem(const Region& region, const Settings& settings) { return solveEngine(region, settings, QueryKind::Tandem, {}); }
Result solveLoopRival(const Region& region, const Settings& settings) { return solveEngine(region, settings, QueryKind::LoopRival, {}); }

double jointEvent(const Region& region, const std::vector<std::pair<int, int>>& cells, const Settings& settings) {
    const Result r = solveEngine(region, settings, QueryKind::Joint, cells);
    return (r.status == Status::BadInput || r.status == Status::NotCalibrated || r.status == Status::RefusedSize) ? -1.0 : r.posterior_j;
}

RateCalibration calibrateChannelRate(const std::vector<double>& window_counts, const Calibrated& prior_mean,
                                     const Calibrated& prior_rho, const std::vector<double>& window_depths) {
    RateCalibration out{prior_mean, prior_rho, 0};
    std::vector<double> vals;
    vals.reserve(window_counts.size());
    for (size_t i = 0; i < window_counts.size(); ++i) {
        if (!isFiniteNonNeg(window_counts[i])) continue;
        const double d = (i < window_depths.size() && isFinitePos(window_depths[i])) ? window_depths[i] : 1.0;
        vals.push_back(window_counts[i] / d);
    }
    if (vals.empty()) return out;
    out.windows = static_cast<int>(vals.size());
    double mean = 0.0;
    for (double x : vals) mean += x;
    mean /= static_cast<double>(vals.size());
    out.mean.estimate = mean;
    out.mean.n = static_cast<double>(vals.size());
    if (vals.size() >= 2) {
        double var = 0.0;
        for (double x : vals) var += (x - mean) * (x - mean);
        var /= static_cast<double>(vals.size() - 1);
        const double rho_raw = (var > mean && mean > 0.0) ? (mean * mean / (var - mean)) : prior_rho.max_val;
        out.rho.estimate = std::min(prior_rho.max_val, std::max(prior_rho.min_val, rho_raw));
        out.rho.n = static_cast<double>(vals.size());
    }
    return out;
}

Calibrated calibrateNoiseEta(const std::vector<std::pair<double, double>>& stray_and_carried, const Calibrated& prior_eta) {
    Calibrated out = prior_eta;
    double stray = 0.0, carried = 0.0;
    for (const auto& p : stray_and_carried) {
        if (isFiniteNonNeg(p.first) && isFinitePos(p.second)) { stray += p.first; carried += p.second; }
    }
    if (!(carried > 0.0)) return out;
    out.estimate = stray / carried;
    out.n = carried;
    return out;
}

Calibrated calibrateContaminationW(const std::vector<KnownWiringControl>& controls, const Settings& settings, const Calibrated& prior_w) {
    Calibrated out = prior_w;
    std::vector<std::pair<double, double>> ll;
    for (const KnownWiringControl& ctrl : controls) {
        const char* rsn = nullptr;
        if (validateInputs(ctrl.region, settings, QueryKind::Core, {}, rsn) != Status::Commit) continue;
        const int R = ctrl.region.numEntries(), K = ctrl.region.numExits();
        if (static_cast<int>(ctrl.row_copies.size()) != R || static_cast<int>(ctrl.col_copies.size()) != K ||
            ctrl.table.size() != static_cast<size_t>(R) * static_cast<size_t>(K)) continue;
        int total_c = 0;
        for (int v : ctrl.row_copies) total_c += v;
        const ExposureSchema sch = buildExposureSchema(ctrl.region);
        const StatePrep sp = prepareState(ctrl.region, sch, total_c, ctrl.row_copies, ctrl.col_copies, {});
        const StateEval ev = evalStateDP(ctrl.region, sch, total_c, ctrl.row_copies, ctrl.col_copies, {}, settings.eps_circ.value(), 0.5, false, false);
        if (!ev.valid) continue;
        double lg = 0.0;
        for (int h = 0; h < sp.H; ++h) {
            const size_t hu = static_cast<size_t>(h);
            const ChannelExposure& ce = sch.channels[hu];
            if (ce.obs_count <= 0) continue;
            const Channel& ch = ctrl.region.channels[hu];
            double sh = 0.0, ml = 0.0;
            for (size_t idx = 0; idx < ctrl.table.size(); ++idx) {
                if (ch.observed[idx] == 0) continue;
                const double eij = ctrl.table[idx] > 0 ? static_cast<double>(ctrl.table[idx]) * ch.opportunity[idx] : ce.eta;
                sh += eij;
                if (ch.counts[idx] > 0.0) ml += ch.counts[idx] * std::log(eij);
            }
            lg += ml + sp.chan_const[hu] - (ce.rho + ce.m_total) * std::log(ce.beta + sh);
        }
        ll.push_back({lg, ev.log_l_bad});
    }
    if (ll.empty()) return out;
    double wk = std::min(0.95, std::max(1e-4, prior_w.prior));
    for (int it = 0; it < 60; ++it) {
        double sum_g = 0.0;
        for (const auto& pr : ll) {
            const double a = std::log1p(-wk) + pr.first, b = std::log(wk) + pr.second;
            sum_g += std::exp(b - logAddExp(a, b));
        }
        wk = std::min(0.99, std::max(1e-6, sum_g / static_cast<double>(ll.size())));
    }
    out.estimate = wk;
    out.n = static_cast<double>(ll.size());
    return out;
}

Calibrated calibrateDepthSigma(const std::vector<double>& control_depths, const Calibrated& prior_sigma) {
    Calibrated out = prior_sigma;
    std::vector<double> logs;
    for (double d : control_depths) if (isFinitePos(d)) logs.push_back(std::log(d));
    if (logs.size() < 2) return out;
    ::steady::sort(logs.begin(), logs.end());
    const size_t n = logs.size(), h = n / 2;
    const double med = (n % 2 != 0) ? logs[h] : 0.5 * (logs[h - 1] + logs[h]);
    std::vector<double> devs(n);
    for (size_t i = 0; i < n; ++i) devs[i] = std::fabs(logs[i] - med);
    ::steady::sort(devs.begin(), devs.end());
    const double mad = (n % 2 != 0) ? devs[h] : 0.5 * (devs[h - 1] + devs[h]);
    out.estimate = mad > 0.0 ? 1.482602218505602 * mad : (logs[(3 * n) / 4] - logs[n / 4]) / 1.3489795003921634;
    out.n = static_cast<double>(n);
    return out;
}

Calibrated calibrateEpsCirc(int total_controls, int circle_controls, const Calibrated& prior_eps) {
    Calibrated out = prior_eps;
    if (total_controls <= 0 || circle_controls < 0) return out;
    out.estimate = std::min(1.0, static_cast<double>(circle_controls) / static_cast<double>(total_controls));
    out.n = static_cast<double>(total_controls);
    return out;
}

#ifdef TS_WIRING_WITH_TANDEM
tandem::Verdict decideWired(const tandem::Evidence& e, const tandem::Params& p) {
    tandem::Verdict v;
    const int N = std::max(2, p.maxCopies);
    v.posterior.assign(static_cast<size_t>(N) + 1, 0.0);
    if (e.threadWindows < p.minWindows || !(e.lambda > 0.0)) { v.reason = "no_calibration"; return v; }
    Region reg;
    reg.entry_depths = {0.0, 0.0};
    reg.exit_depths = {0.0, 0.0};
    reg.entry_min_copies = {1, 0};
    reg.entry_max_copies = {1, N};
    reg.exit_min_copies = {0, 1};
    reg.exit_max_copies = {N, 1};
    reg.bodies = {BodyPair{1, 0}};
    Channel ch;
    ch.rows = 2; ch.cols = 2;
    ch.counts = {e.ab, e.ae, e.bb, e.be};
    ch.opportunity = {1.0, 1.0, 1.0, 1.0};
    ch.observed = {1, 1, 1, 1};
    const double eta = std::min(0.5, std::max(1e-6, e.noise > 0.0 ? e.noise : p.noise));
    const double scale = e.scale > 0.0 ? e.scale : 1.0;
    ch.mean = Calibrated{scale * e.lambda, 0.0, scale * e.lambda, static_cast<double>(e.threadWindows), ShrinkDirection::Both, 1e-12, 1e12};
    ch.rho = Calibrated{e.rateShape, 0.0, e.rateShape, static_cast<double>(e.threadWindows), ShrinkDirection::Both, tandem::kMinRateShape, tandem::kMaxRateShape};
    ch.eta = Calibrated{eta, 0.0, eta, static_cast<double>(e.threadWindows), ShrinkDirection::UpOnly, 1e-6, 0.5};
    ch.control_windows = e.threadWindows;
    reg.channels.push_back(std::move(ch));
    const bool ratio_ok = e.haveRatio && e.ratio > 0.0 && e.ratioSd > 0.0 && static_cast<int>(e.ratioDev.size()) >= p.minWindows;
    if (ratio_ok) reg.depth_ratio = DepthRatioData{true, e.ratio, e.ratioCenter, e.ratioSd, e.ratioDev};
    if (e.haveNear) {
        reg.near_match = NearMatchData{true, e.exactReads, e.nearReads,
                                       Calibrated{std::max(1e-9, e.nearRate), 0.0, std::max(1e-9, e.nearRate), static_cast<double>(e.nearWindows), ShrinkDirection::Both, 1e-9, 0.5},
                                       e.nearWindows, e.nearP};
    }
    Settings st;
    st.lambda = (1.0 - p.alpha) / std::max(1e-12, p.alpha);
    st.max_tandem_n = N;
    st.c_max = N + 1;
    st.min_control_windows = p.minWindows;
    st.depth_odds_cap = tandem::kDepthOddsCap;
    st.reads_only_floor = tandem::kThreadFloor;
    st.fit_p_threshold = tandem::kFitP;
    st.min_attach_total = static_cast<double>(tandem::kMinAttach);
    st.min_attach_side = static_cast<double>(tandem::kMinAttachSide);
    const Result r = solveTandem(reg, st);
    if (r.status == Status::NotCalibrated) { v.reason = "no_calibration"; return v; }
    if (r.status == Status::BadInput || r.status == Status::RefusedSize || r.posterior_n.size() != v.posterior.size()) { v.reason = r.reason; return v; }
    v.posterior = r.posterior_n;
    for (int n = 0; n <= N; ++n) {
        const double x = v.posterior[static_cast<size_t>(n)];
        if (v.best < 0 || x > v.pBest) { v.runnerUp = v.best; v.pRunnerUp = v.pBest; v.best = n; v.pBest = x; }
        else if (v.runnerUp < 0 || x > v.pRunnerUp) { v.runnerUp = n; v.pRunnerUp = x; }
    }
    v.pThreads = r.posterior_reads_only;
    v.ratioP = r.fit.ratio_p;
    v.totalP = r.fit.channel_total_p.empty() ? 1.0 : r.fit.channel_total_p[0];
    v.balanceP = r.fit.balance_p;
    v.fitP = r.fit.fisher_p;
    const double m0 = std::max(e.nearRate, 0.0) * e.exactReads;
    const double m1 = m0 + e.exactReads / static_cast<double>(v.best + 1);
    v.nearLimit = (m0 > 0.0 && m1 > m0) ? (m1 - m0) / std::log(m1 / m0) : 0.0;
    const double tot = e.ab + e.be + e.bb + e.ae;
    const double contrary = v.best == 0 ? (e.ab + e.be + e.bb) : (v.best == 1 ? (e.bb + e.ae) : e.ae);
    const bool attached = v.best == 0 ? (e.ae >= tandem::kMinAttach)
                                      : (e.ab >= tandem::kMinAttachSide && e.be >= tandem::kMinAttachSide &&
                                         e.ab + e.be >= tandem::kMinAttach && (v.best < 2 || e.bb >= 1.0));
    if (!e.flanksSingleCopy) { v.reason = "flank_not_single_copy"; return v; }
    if (!(v.pBest >= 1.0 - p.alpha)) { v.reason = "posterior_not_decisive"; return v; }
    if (v.best >= N) { v.reason = "copy_number_at_bound"; return v; }
    if (v.best > p.maxCertified) { v.reason = "copies_above_limit"; return v; }
    if (!(v.pThreads >= tandem::kThreadFloor)) { v.reason = "depth_carried"; return v; }
    if (contrary > std::min(static_cast<double>(tandem::kMaxContrary), std::floor(eta * tot))) { v.reason = "contrary_reads"; return v; }
    if (!attached) { v.reason = "thin_evidence"; return v; }
    if (!ratio_ok) { v.reason = "no_depth_calibration"; return v; }
    if (!e.haveNear || e.nearWindows < p.minWindows) { v.reason = "no_variant_calibration"; return v; }
    if (v.best >= 1 ? (v.ratioP < tandem::kFitP) : !(v.ratioP < tandem::kFitP)) { v.reason = "depth_ratio_misfit"; return v; }
    if (v.totalP < tandem::kFitP) { v.reason = "thread_total_misfit"; return v; }
    if (v.balanceP < tandem::kFitP) { v.reason = "thread_balance_misfit"; return v; }
    if (e.nearReads >= tandem::kMinNear && (e.nearP < tandem::kFitP || e.nearReads > v.nearLimit)) { v.reason = "variant_units"; return v; }
    if (v.fitP < tandem::kFitP) { v.reason = "model_misfit"; return v; }
    v.copies = v.best;
    v.reason = "certified";
    return v;
}
#endif

}  // namespace wiring
}  // namespace ts
