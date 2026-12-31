#include "decision_matrix.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <set>
#include <sstream>

#include "ledger.h"
#include "v18_flags.h"

namespace ts {
namespace dm {

// ------------------------------------------------------------------ names

namespace {

const char* const kClassNames[kClassCount] = {"TIP", "BULGE", "CON", "ISO", "REP", "JOIN", "GAP"};
const char* const kClassFlags[kClassCount] = {"tip", "bulge", "con", "iso", "rep", "join", "gap"};

struct FeatureDef { const char* name; double Features::*ptr; };
#define F(n) {#n, &Features::n}
const FeatureDef kFeatures[] = {
    F(len_k), F(len_bp), F(topo), F(n_sib), F(r), F(r_lo), F(r_hi), F(rl_lo), F(rl_hi), F(r_b), F(ctx),
    F(depth), F(depth_ro), F(sibling_depth), F(s_exp), F(d_rel), F(s_model), F(dead_end_delta), F(edits),
    F(identity), F(homopolymer), F(nb_ratio), F(circular), F(final_rung), F(in_deg), F(out_deg),
    F(strand_bal), F(thr), F(strand_n), F(strand_bf), F(strand_kept), F(subtree_ok), F(peak_ratio), F(n_entries), F(n_exits), F(entry_min_frac),
    F(arm_sum_ratio), F(both_branch), F(len_le_reach), F(src), F(core), F(from_core), F(L), F(PP), F(PA),
    F(AP), F(pair_exp), F(pair_expect), F(support), F(best), F(second), F(n_cand), F(trunc),
    F(reach_ratio), F(same_dest), F(direct_repeat), F(chain_ok), F(mutual), F(route_unique), F(gap_kind),
    F(end_repeat), F(votes), F(comp_ratio), F(fill_depth), F(fill_depth_rel), F(alt_ratio), F(len_ok),
    F(flank_d_min), F(flank_d_max), F(accept_ok), F(pa_ap_sum), F(pa_ap_min), F(pa_ap_max),
    F(pp_veto_bound), F(pp_rival3), F(best_over_second),
};
#undef F
constexpr int kFeatureCount = static_cast<int>(sizeof(kFeatures) / sizeof(kFeatures[0]));

struct BoundDef { const char* name; double Bounds::*ptr; };
#define B(n) {#n, &Bounds::n}
const BoundDef kBounds[] = {B(L_tip_s), B(L_tip_l), B(L_ec), B(L_bulge), B(L_iso), B(r), B(i50), B(i95),
                            B(i95_62), B(r_62), B(two_k), B(two_K), B(tie), B(link_bar), B(scaf_bar), B(identity_min)};
#undef B
constexpr int kBoundCount = static_cast<int>(sizeof(kBounds) / sizeof(kBounds[0]));

struct ConstDef { const char* name; double value; };
const ConstDef kConsts[] = {
    {"t_tip", 1}, {"t_deadend", 2}, {"t_bulge", 3}, {"t_superbubble", 4}, {"t_connector", 5},
    {"t_branch", 6}, {"t_through", 7}, {"t_isolated", 8}, {"t_core", 9}, {"t_weak", 10},
    {"sm_gc", 1}, {"sm_nb", 2}, {"sm_peak", 3},
    {"src_pair", 1}, {"src_thread", 2}, {"src_lone", 3}, {"src_scaffold", 4},
    {"gap_overlap", 1}, {"gap_fill", 2}, {"gap_bridge", 3},
};

int featureIndex(const std::string& s) {
    for (int i = 0; i < kFeatureCount; ++i) if (s == kFeatures[i].name) return i;
    return -1;
}
int boundIndex(const std::string& s) {
    for (int i = 0; i < kBoundCount; ++i) if (s == kBounds[i].name) return i;
    return -1;
}

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

const char* opText(Op o) {
    switch (o) {
        case Op::Lt: return "<";
        case Op::Le: return "<=";
        case Op::Ge: return ">=";
        case Op::Gt: return ">";
        case Op::Eq: return "=";
        case Op::Ne: return "!=";
    }
    return "?";
}

bool parseNumber(const std::string& s, double& v) {
    if (s.empty()) return false;
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end && *end == '\0' && std::isfinite(v);
}

bool parseInt(const std::string& s, long long& v) {
    if (s.empty()) return false;
    char* end = nullptr;
    v = std::strtoll(s.c_str(), &end, 10);
    return end && *end == '\0';
}

std::string fmt(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.6g", x);
    return buf;
}

// One clause "feature op value".
bool parseClause(const std::string& raw, Clause& c, std::string& err) {
    const std::string s = trim(raw);
    size_t pos = std::string::npos;
    Op op = Op::Lt;
    size_t oplen = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const char ch = s[i];
        const char nx = i + 1 < s.size() ? s[i + 1] : '\0';
        if (ch == '<') { pos = i; op = nx == '=' ? Op::Le : Op::Lt; oplen = nx == '=' ? 2 : 1; break; }
        if (ch == '>') { pos = i; op = nx == '=' ? Op::Ge : Op::Gt; oplen = nx == '=' ? 2 : 1; break; }
        if (ch == '!' && nx == '=') { pos = i; op = Op::Ne; oplen = 2; break; }
        if (ch == '=') { pos = i; op = Op::Eq; oplen = nx == '=' ? 2 : 1; break; }
    }
    if (pos == std::string::npos) { err = "clause '" + s + "' has no operator"; return false; }
    const std::string lhs = trim(s.substr(0, pos));
    const std::string rhs = trim(s.substr(pos + oplen));
    c.feature = featureIndex(lhs);
    if (c.feature < 0) { err = "unknown feature '" + lhs + "'"; return false; }
    c.op = op;
    if (rhs.empty()) { err = "clause '" + s + "' has no value"; return false; }
    double v;
    if (parseNumber(rhs, v)) {
        c.rhsKind = Clause::Rhs::Number;
        c.number = v;
    } else {
        bool done = false;
        for (const ConstDef& k : kConsts)
            if (rhs == k.name) { c.rhsKind = Clause::Rhs::Number; c.number = k.value; done = true; break; }
        if (!done) {
            const int bi = boundIndex(rhs);
            if (bi >= 0 && featureIndex(rhs) >= 0) { err = "value '" + rhs + "' is both a bound and a feature; it cannot be used on the right-hand side"; return false; }
            if (bi >= 0) { c.rhsKind = Clause::Rhs::Bound; c.rhsIndex = bi; done = true; }
        }
        if (!done) {
            const int fi = featureIndex(rhs);
            if (fi >= 0) { c.rhsKind = Clause::Rhs::Feature; c.rhsIndex = fi; done = true; }
        }
        if (!done) { err = "unknown value '" + rhs + "'"; return false; }
    }
    c.text = lhs + opText(op) + rhs;
    return true;
}

bool holds(const Clause& c, const Features& f, const Bounds& b) {
    const double l = f.*(kFeatures[c.feature].ptr);
    double r;
    switch (c.rhsKind) {
        case Clause::Rhs::Number: r = c.number; break;
        case Clause::Rhs::Bound: r = b.*(kBounds[c.rhsIndex].ptr); break;
        default: r = f.*(kFeatures[c.rhsIndex].ptr); break;
    }
    if (std::isnan(l) || std::isnan(r)) return false;
    switch (c.op) {
        case Op::Lt: return l < r;
        case Op::Le: return l <= r;
        case Op::Ge: return l >= r;
        case Op::Gt: return l > r;
        case Op::Eq: return l == r;
        case Op::Ne: return l != r;
    }
    return false;
}

// label -> verdict, and which labels each class may use.
bool labelVerdict(const std::string& l, Verdict& v) {
    if (l == "REMOVE" || l == "ACCEPT" || l == "UNIQUE") { v = Verdict::Act; return true; }
    if (l == "KEEP" || l == "REFUSE" || l == "REPEAT" || l == "CORE") { v = Verdict::Protect; return true; }
    if (l == "DEFER" || l == "UNSURE") { v = Verdict::Defer; return true; }
    return false;
}

bool labelAllowed(Class c, const std::string& l) {
    switch (c) {
        case Class::TIP: case Class::BULGE: case Class::CON: case Class::ISO:
            return l == "REMOVE" || l == "KEEP" || l == "DEFER";
        case Class::REP:
            return l == "UNIQUE" || l == "REPEAT" || l == "CORE" || l == "UNSURE";
        case Class::JOIN: case Class::GAP:
            return l == "ACCEPT" || l == "REFUSE" || l == "DEFER";
    }
    return false;
}

// Regularized incomplete beta function I_x(a, b) (continued fraction, Numerical Recipes 6.4).
double betacf(double a, double b, double x) {
    const double tiny = 1e-300;
    double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0, d = 1.0 - qab * x / qap;
    if (std::fabs(d) < tiny) d = tiny;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 10000; ++m) {
        const int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < 1e-15) break;
    }
    return h;
}

double betai(double a, double b, double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const double bt = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) +
                               b * std::log1p(-x));
    if (x < (a + 1.0) / (a + b + 2.0)) return bt * betacf(a, b, x) / a;
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b;
}

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

}  // namespace

const char* className(Class c) { return kClassNames[static_cast<int>(c)]; }

bool parseClass(const std::string& s, Class& out) {
    for (int i = 0; i < kClassCount; ++i)
        if (s == kClassNames[i]) { out = static_cast<Class>(i); return true; }
    return false;
}

bool parseClassFlag(const std::string& s, Class& out) {
    for (int i = 0; i < kClassCount; ++i)
        if (s == kClassFlags[i]) { out = static_cast<Class>(i); return true; }
    return false;
}

const char* verdictName(Verdict v) {
    switch (v) {
        case Verdict::Act: return "act";
        case Verdict::Protect: return "protect";
        case Verdict::Defer: return "defer";
    }
    return "?";
}

std::vector<std::string> featureNames() {
    std::vector<std::string> v;
    for (const FeatureDef& f : kFeatures) v.push_back(f.name);
    return v;
}
std::vector<std::string> boundNames() {
    std::vector<std::string> v;
    for (const BoundDef& b : kBounds) v.push_back(b.name);
    return v;
}

double clopperPearsonUpper(long long n, long long bad, double confidence) {
    if (n <= 0 || bad >= n) return 1.0;
    if (bad < 0) bad = 0;
    // P(X <= bad | n, p) = I_{1-p}(n - bad, bad + 1); find p where it equals 1 - confidence.
    const double target = 1.0 - confidence;
    double lo = 0.0, hi = 1.0;
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;   // no number lies between them: every further step gives the same two
        const double cdf = betai(static_cast<double>(n - bad), static_cast<double>(bad + 1), 1.0 - mid);
        if (cdf > target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// ------------------------------------------------------------------ features and bounds

void Features::derive() {
    if (!std::isnan(PA) && !std::isnan(AP)) {
        if (std::isnan(pa_ap_sum)) pa_ap_sum = PA + AP;
        if (std::isnan(pa_ap_min)) pa_ap_min = std::min(PA, AP);
        if (std::isnan(pa_ap_max)) pa_ap_max = std::max(PA, AP);
        if (std::isnan(pp_veto_bound)) pp_veto_bound = std::max(1.0, 0.12 * (PA + AP));
        if (std::isnan(pp_rival3)) pp_rival3 = 3.0 * std::max(PA, AP);
    }
    if (std::isnan(best_over_second) && !std::isnan(best) && !std::isnan(second)) {
        if (second > 0) best_over_second = best / second;
        else if (best > 0) best_over_second = std::numeric_limits<double>::infinity();
    }
    if (std::isnan(d_rel) && !std::isnan(depth) && !std::isnan(s_exp) && s_exp > 0) d_rel = depth / s_exp;
}

Bounds Bounds::spades(int rl, int k) {
    Bounds b;
    const double K = k - 1;
    const double m = std::min(K, rl / 2.0);
    b.L_tip_s = std::max(std::round(3.5 * m), static_cast<double>(rl));
    b.L_tip_l = std::max(std::round(10.0 * m), static_cast<double>(rl));
    b.L_ec = 2.0 * std::max(std::round(5.0 * m), static_cast<double>(rl)) - 1.0;
    b.L_bulge = std::max(std::round(3.0 * K), K + 100.0);
    b.L_iso = std::max(static_cast<double>(rl), 150.0);
    b.r = rl;
    b.r_62 = rl - 62.0;
    b.two_k = 2.0 * k;
    b.two_K = 2.0 * K;
    return b;
}

Bounds Bounds::tesseract(int rl, int k, int i50, int i95, double tie, double linkBar, double scafBar) {
    Bounds b;
    b.tie = tie;
    b.link_bar = linkBar;
    b.scaf_bar = scafBar;
    const double m = std::min<double>(k, rl / 2.0);
    const double shift = k - 1.0;   // bp bound -> k-mers: len_k = bp - k + 1
    const double tipS = std::floor(std::max(3.5 * m, static_cast<double>(rl)));
    const double tipL = std::floor(std::max(10.0 * m, static_cast<double>(rl)));
    const double ec = std::floor(2.0 * std::max(5.0 * m, static_cast<double>(rl)) - 1.0);
    const double bulge = std::max(3.0 * k, 2.0 * rl);
    b.L_tip_s = tipS - shift;
    b.L_tip_l = tipL - shift;
    b.L_ec = ec - shift;
    b.L_bulge = bulge - shift;
    b.L_iso = tipS - shift;
    b.r = rl;
    b.r_62 = rl - 62.0;
    b.i50 = i50;
    b.i95 = i95;
    b.i95_62 = i95 - 62.0;
    b.two_k = 2.0 * k;
    b.two_K = 2.0 * (k - 1);
    return b;
}

// ------------------------------------------------------------------ the compiled-in table

namespace {

struct DefaultRow {
    const char* cls; const char* cell; int prio; const char* label; const char* status;
    const char* predicate; long long n; long long bad; const char* source;
};

// DECISION_MATRIX.md section 4. Counts n = error-like + in-ref of the pooled E. coli library 1 and 2 final-rung
// graphs (the in-ref proxy label of 4.4); 0 where the document gives none. `fixed` rows are the
// present 1.7 rules (never demoted); everything else needs n >= min_n and upper <= tau to act.
const DefaultRow kDefaultRows[] = {
    // 4.2 TIP
    {"TIP", "TIP.0", 10, "KEEP", "act", "n_sib<=0", 0, 0, "4.2: no alternative continuation, a contig end"},
    {"TIP", "TIP.1", 20, "REMOVE", "fixed", "len_k<=L_tip_s;r<1.0", 0, 0, "4.2: present value graph.cpp:578 without the single-link restriction"},
    {"TIP", "TIP.3", 30, "REMOVE", "act", "len_k>L_tip_s;len_k<=L_tip_l;r<0.2;d_rel<0.25", 0, 0, "4.2: long-tip cut against s(u); not measured"},
    {"TIP", "TIP.L", 40, "REMOVE", "fixed", "len_k<=L_tip_l;d_rel<0.12", 0, 0, "4.2: present absolute branch graph.cpp:581 against s(u)"},
    {"TIP", "TIP.Lf", 45, "REMOVE", "fixed", "len_k<=L_tip_l;depth_ro<3", 0, 0, "4.2: the 3-read floor of TIP.L"},
    {"TIP", "TIP.2", 50, "DEFER", "act", "len_k<=L_tip_s;r>=1.0;r<2.0;d_rel<0.5", 0, 0, "4.2: SPAdes rctc 2.0; not measured"},
    {"TIP", "TIP.9", 90, "KEEP", "act", "", 0, 0, "4.2: default"},
    // 4.3 BULGE
    {"BULGE", "BUL.0", 10, "KEEP", "act", "ctx>=1.3;r_b>=0.3", 0, 0, "4.3: difference between repeat copies (R7)"},
    {"BULGE", "BUL.1", 20, "REMOVE", "act", "len_k<=L_bulge;r_b<0.2;dead_end_delta<=0", 471, 7, "4.3: superbubble rule 287/3 + 177/4 (two libraries)"},
    {"BULGE", "BUL.2a", 30, "REMOVE", "act", "len_k<=L_bulge;r_b>=0.2;r_b<0.3;d_rel<0.5;edits<=2;s_model<=sm_nb;dead_end_delta<=0", 53, 3, "4.3: 0.2-0.3 band, 50/3"},
    {"BULGE", "BUL.2b", 31, "REMOVE", "act", "len_k<=L_bulge;r_b>=0.2;r_b<0.3;d_rel<0.5;homopolymer=1;s_model<=sm_nb;dead_end_delta<=0", 53, 3, "4.3: 0.2-0.3 band, homopolymer indel (shares the 50/3)"},
    {"BULGE", "BUL.L", 40, "REMOVE", "fixed", "d_rel<0.35;identity>=identity_min;dead_end_delta<=0;len_k<=L_bulge", 0, 0, "4.3: present absolute cap graph.cpp:675 against s(u); I3 and the length cap added"},
    {"BULGE", "BUL.3", 50, "DEFER", "act", "r_b>=0.2;r_b<0.3", 0, 0, "4.3: second look (6.2)"},
    {"BULGE", "BUL.9", 90, "KEEP", "act", "", 0, 0, "4.3: r_b >= 0.3 and everything else; both arms recorded"},
    // 4.4 CONNECTOR and BRANCH
    {"CON", "CON.0a", 10, "KEEP", "act", "len_k>L_ec", 0, 0, "4.4: no long connector is worth cutting"},
    {"CON", "CON.0b", 11, "KEEP", "act", "dead_end_delta>0", 0, 0, "4.4: I3 guard over all links"},
    {"CON", "CON.0c", 12, "KEEP", "act", "d_rel>=0.75", 0, 0, "4.4: r_lo>=0.5 and d_rel>=0.75 is 38/553"},
    {"CON", "CON.1", 20, "REMOVE", "fixed", "r_hi<0.1", 3, 0, "4.4: present rule TESSERACT_EC_RELATIVE, residue 3/0"},
    {"CON", "CON.L", 21, "REMOVE", "fixed", "d_rel<0.12", 0, 0, "4.4: present absolute cut graph.cpp:1398 against s(u)"},
    {"CON", "CON.Lf", 22, "REMOVE", "fixed", "depth_ro<3", 0, 0, "4.4: the 3-read floor of CON.L"},
    {"CON", "CON.2", 30, "REMOVE", "act", "len_k<=L_ec;dead_end_delta<=0;r_lo<0.1;d_rel<0.25", 196, 3, "work3/pooled_cells.md"},
    {"CON", "CON.3", 40, "REMOVE", "act", "len_k<=L_ec;dead_end_delta<=0;r_lo>=0.1;r_lo<0.2;d_rel<0.25", 139, 8, "work3/pooled_cells.md; candidate until the ledger label puts its bound under tau"},
    {"CON", "BR.1", 50, "REMOVE", "act", "topo=t_branch;r<0.2;d_rel<0.25;subtree_ok=1;dead_end_delta<=0", 109, 1, "4.4: 108/1 without the subtree condition"},
    {"CON", "BR.2", 55, "DEFER", "act", "topo=t_branch;r<0.2;d_rel>=0.25;d_rel<0.5", 48, 4, "4.4: 44/4"},
    {"CON", "CON.4", 60, "DEFER", "act", "len_k<=L_ec;dead_end_delta<=0;r_lo<0.2;d_rel>=0.25;d_rel<0.5", 142, 14, "work3/pooled_cells.md"},
    {"CON", "CON.5", 70, "DEFER", "act", "r_lo<0.2;d_rel>=0.5;d_rel<0.75", 45, 14, "4.4: 31/14"},
    {"CON", "CON.6", 80, "DEFER", "act", "r_lo>=0.2;d_rel<0.25", 144, 31, "4.4: 113/31"},
    {"CON", "CON.9", 90, "KEEP", "act", "", 0, 0, "4.4: default"},
    // 4.5 ISOLATED / WEAK
    {"ISO", "ISO.0a", 10, "KEEP", "act", "circular=1", 0, 0, "4.5: small plasmids are isolated"},
    {"ISO", "ISO.0b", 11, "KEEP", "act", "d_rel>=0.75", 0, 0, "4.5"},
    {"ISO", "ISO.1", 20, "REMOVE", "fixed", "topo=t_isolated;len_k<=L_tip_s;d_rel<0.25", 0, 0, "4.5: present rule graph.cpp:1419 with s(u) for the mean"},
    {"ISO", "ISO.2", 30, "REMOVE", "act", "topo=t_isolated;len_k<=L_iso;final_rung=1", 17, 0, "4.5: SPAdes isolated-edge remover, residue 9/0 and 8/0"},
    {"ISO", "WEAK.1", 40, "REMOVE", "fixed", "topo=t_weak;nb_ratio<0.10;d_rel<0.25;len_k<=L_ec;dead_end_delta<=0", 0, 0, "4.5: present rule graph.cpp:1430 with a length cap and I3"},
    {"ISO", "WEAK.2", 50, "DEFER", "act", "topo=t_weak;nb_ratio<0.10;d_rel<0.25", 0, 0, "4.5: longer, or creating a dead end"},
    {"ISO", "ISO.9", 90, "KEEP", "act", "", 0, 0, "4.5: default"},
    // 4.6 REPEAT label
    {"REP", "REP.1", 5, "CORE", "act", "n_entries>=2;n_exits>=2;entry_min_frac>=0.25;arm_sum_ratio>=0.6;arm_sum_ratio<=1.4", 0, 0, "4.6: arm-sum form of R1; theta independent, so it precedes REP.0 (an unconverged fit must not turn a core into an anchor)"},
    {"REP", "REP.0a", 10, "UNIQUE", "act", "s_model=sm_peak;peak_ratio>=0.6;peak_ratio<=1.4;len_bp>=two_k", 0, 0, "4.6: unconverged fit may not decide (R1); length >= 2k added"},
    {"REP", "REP.0b", 11, "UNSURE", "act", "s_model=sm_peak", 0, 0, "4.6: otherwise UNSURE"},
    {"REP", "REP.2", 30, "CORE", "act", "len_le_reach=1;both_branch=1;d_rel>1.3", 0, 0, "4.6: present rule resolve.cpp:1358"},
    {"REP", "REP.3", 40, "REPEAT", "act", "d_rel>1.6", 0, 0, "4.6: present value resolve.cpp:48, do not lower it"},
    {"REP", "REP.4", 50, "UNIQUE", "fixed", "len_bp>=two_k;d_rel<=1.6", 0, 0, "4.6: present anchor rule resolve.cpp:959"},
    {"REP", "REP.9", 90, "UNSURE", "act", "", 0, 0, "4.6: default"},
    // 4.7 JOIN
    {"JOIN", "JOIN.0", 10, "REFUSE", "act", "PP<=pp_veto_bound;pa_ap_min>=3", 0, 0, "4.7: veto, rival entry and rival exit linked; NODE_140/151/181/160"},
    {"JOIN", "JOIN.1", 20, "REFUSE", "act", "direct_repeat=1", 0, 0, "4.7: direct-repeat guard (SPAdes NODE_12)"},
    {"JOIN", "JOIN.6", 30, "REFUSE", "act", "pair_exp<=0.10;pair_expect>=11", 0, 0, "4.7: real short-core misjoins give 0-0.05"},
    {"JOIN", "JOIN.0b", 11, "REFUSE", "act", "core=1;L>i50;L<=i95_62;PP<=1;pa_ap_sum>=3", 0, 0, "misassembly_patterns.md 11 R2 row 3: upper insert band, rival linkage and at most one own pair"},
    {"JOIN", "JOIN.8", 35, "DEFER", "act", "trunc=1;pair_exp<0.35", 0, 0, "4.7: lone candidate after truncation (the rival set is incomplete); before every ACCEPT row"},
    {"JOIN", "JOIN.2", 40, "ACCEPT", "act", "core=1;L<=i50;PP>=3;PP>=pp_rival3", 0, 0, "4.7: single reads or pairs span"},
    {"JOIN", "JOIN.3", 50, "ACCEPT", "act", "core=1;L>i50;L<=i95_62;PP>=2;pa_ap_sum<=0", 0, 0, "4.7: upper insert tail only"},
    {"JOIN", "JOIN.7", 55, "DEFER", "act", "pair_exp>0.10;pair_exp<0.35", 0, 0, "4.7: band not calibrated on core-spanning true adjacencies; ACCEPT only through JOIN.2 or JOIN.3, so before JOIN.4a/9a/10a"},
    {"JOIN", "JOIN.4a", 60, "ACCEPT", "act", "L>i95_62;chain_ok=1", 0, 0, "4.7: chain of copy-distinguishing sites"},
    {"JOIN", "JOIN.4b", 61, "DEFER", "act", "L>i95_62", 0, 0, "4.7: end the contig at the core"},
    {"JOIN", "JOIN.9a", 70, "ACCEPT", "act", "same_dest=1;PP>=3;PP>=pp_rival3", 0, 0, "4.7: route by entry-to-arm linkage"},
    {"JOIN", "JOIN.9b", 71, "DEFER", "act", "same_dest=1", 0, 0, "4.7: interior left UNPHASED"},
    {"JOIN", "JOIN.10a", 80, "ACCEPT", "act", "src=src_thread;route_unique=1;support>=link_bar;from_core=0;reach_ratio<=2", 0, 0, "4.7: read-thread nomination"},
    {"JOIN", "JOIN.10b", 81, "DEFER", "act", "src=src_thread", 0, 0, "4.7"},
    {"JOIN", "JOIN.11a", 90, "ACCEPT", "fixed", "src=src_scaffold;support>=scaf_bar;mutual=1;pair_exp>=0.35;best_over_second>=tie", 0, 0, "4.7: scaffold join, present bar resolve.cpp:2309"},
    {"JOIN", "JOIN.11b", 91, "DEFER", "act", "src=src_scaffold", 0, 0, "4.7"},
    {"JOIN", "JOIN.5", 100, "ACCEPT", "fixed", "core=0;pair_exp>=0.35;best_over_second>=tie;support>=link_bar", 0, 0, "4.7: point junctions, true adjacencies >= 0.5 of control (455 tests)"},
    {"JOIN", "JOIN.99", 990, "DEFER", "act", "", 0, 0, "default"},
    // 4.8 GAP
    {"GAP", "GAP.0", 10, "DEFER", "act", "end_repeat=1", 0, 0, "4.8: never close onto a repeat end"},
    {"GAP", "GAP.1", 20, "ACCEPT", "act", "gap_kind=gap_overlap;votes>=2;comp_ratio<0.3", 0, 0, "4.8: competitor ratio is a start value"},
    {"GAP", "GAP.2", 30, "DEFER", "act", "gap_kind=gap_overlap;votes>=2", 0, 0, "4.8"},
    {"GAP", "GAP.3", 40, "ACCEPT", "act", "gap_kind=gap_fill;fill_depth>=2;fill_depth_rel>=0.12;alt_ratio<0.3;len_ok=1", 0, 0, "4.8: floor of gapfill.cpp:862 against the local depth"},
    {"GAP", "GAP.4", 50, "ACCEPT", "act", "gap_kind=gap_bridge;flank_d_min>=0.4;flank_d_max<=1.6;len_bp>=two_K;accept_ok=1", 0, 0, "4.8: eligibility of dropout_bridge.cpp:185 against s(u)"},
    {"GAP", "GAP.9", 90, "DEFER", "act", "", 0, 0, "default"},
};

}  // namespace

Matrix Matrix::defaults() {
    std::string text = "#dm_version=1\n#tau_remove=0.05  #tau_join=0.01  #min_n=50\n";
    for (const DefaultRow& r : kDefaultRows) {
        text += std::string(r.cls) + '\t' + r.cell + '\t' + std::to_string(r.prio) + '\t' + r.label + '\t' +
                r.status + '\t' + r.predicate + '\t' + std::to_string(r.n) + '\t' + std::to_string(r.bad) +
                "\t.\t" + r.source + '\n';
    }
    Matrix m;
    std::string err;
    if (!m.parse(text, "<compiled-in decision matrix>", err)) {
        std::fprintf(stderr, "internal error: %s\n", err.c_str());
        std::abort();
    }
    return m;
}

// ------------------------------------------------------------------ matrix

void Matrix::sortRows() {
    std::stable_sort(rows_.begin(), rows_.end(), [](const Row& a, const Row& b) {
        if (a.cls != b.cls) return static_cast<int>(a.cls) < static_cast<int>(b.cls);
        if (a.prio != b.prio) return a.prio < b.prio;
        return a.order < b.order;
    });
}

bool Matrix::parse(const std::string& text, const std::string& name, std::string& err) {
    Matrix m;
    std::istringstream in(text);
    std::string line;
    int lineNo = 0, order = 0;
    std::set<std::string> seen;
    auto fail = [&](const std::string& why) {
        err = name + ":" + std::to_string(lineNo) + ": " + why;
        return false;
    };
    while (std::getline(in, line)) {
        ++lineNo;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (trim(line).empty()) continue;
        if (line[0] == '#') {
            std::istringstream ts(line);
            std::string tok;
            while (ts >> tok) {
                if (tok == "#") {
                    // "# key=value": the space makes it a comment, which silently keeps the default
                    std::string nx;
                    const std::streampos here = ts.tellg();
                    if (ts >> nx) {
                        const size_t e2 = nx.find('=');
                        if (e2 != std::string::npos) {
                            const std::string k2 = nx.substr(0, e2);
                            if (k2 == "dm_version" || k2 == "tau_remove" || k2 == "tau_join" || k2 == "min_n")
                                return fail("'# " + nx + "' has a space after '#', so it would be ignored; write '#" + nx + "'");
                        }
                    }
                    ts.clear();
                    ts.seekg(here);
                    continue;
                }
                if (tok.size() < 2 || tok[0] != '#') continue;
                const size_t eq = tok.find('=');
                if (eq == std::string::npos) continue;
                const std::string key = tok.substr(1, eq - 1), val = tok.substr(eq + 1);
                double v;
                if (key != "dm_version" && key != "tau_remove" && key != "tau_join" && key != "min_n")
                    return fail("unknown header key '#" + key + "' (expected #dm_version, #tau_remove, #tau_join, #min_n)");
                if (key == "dm_version") {
                    if (!parseNumber(val, v) || v < 0 || v > 1e6) return fail("bad #dm_version");
                    m.version = static_cast<int>(v);
                } else if (key == "tau_remove") {
                    if (!parseNumber(val, v) || v < 0 || v > 1) return fail("bad #tau_remove");
                    m.tauRemove = v;
                } else if (key == "tau_join") {
                    if (!parseNumber(val, v) || v < 0 || v > 1) return fail("bad #tau_join");
                    m.tauJoin = v;
                } else if (key == "min_n") {
                    if (!parseNumber(val, v) || v < 0 || v > 1e9 || v != std::floor(v)) return fail("bad #min_n");
                    m.minN = static_cast<int>(v);
                }
            }
            continue;
        }
        std::vector<std::string> col;
        {
            size_t a = 0;
            for (;;) {
                const size_t b = line.find('\t', a);
                col.push_back(trim(line.substr(a, b == std::string::npos ? std::string::npos : b - a)));
                if (b == std::string::npos) break;
                a = b + 1;
            }
        }
        if (col[0] == "class") continue;   // the column header
        if (col.size() > 10) return fail("more than 10 columns (class cell prio verdict status predicate n bad upper source)");
        if (col.size() < 6) return fail("expected at least 6 tab-separated columns (class cell prio verdict status predicate)");
        Row r;
        if (!parseClass(col[0], r.cls)) return fail("unknown class '" + col[0] + "'");
        r.cell = col[1];
        if (r.cell.empty()) return fail("empty cell id");
        for (char ch : r.cell)
            if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '.' || ch == '_'))
                return fail("cell id '" + r.cell + "' may only contain letters, digits, '.' and '_'");
        if (!seen.insert(r.cell).second) return fail("duplicate cell id '" + r.cell + "'");
        long long p;
        if (!parseInt(col[2], p) || p < -1000000000LL || p > 1000000000LL) return fail("bad priority '" + col[2] + "'");
        r.prio = static_cast<int>(p);
        r.label = col[3];
        if (!labelVerdict(r.label, r.verdict)) return fail("unknown verdict '" + r.label + "'");
        if (!labelAllowed(r.cls, r.label))
            return fail("verdict " + r.label + " is not allowed in class " + col[0]);
        r.status = col[4];
        if (r.status != "act" && r.status != "audit" && r.status != "fixed")
            return fail("status must be act, audit or fixed, got '" + col[4] + "'");
        if (!col[5].empty()) {
            std::string pred;
            size_t a = 0;
            for (;;) {
                const size_t b = col[5].find(';', a);
                const std::string part = col[5].substr(a, b == std::string::npos ? std::string::npos : b - a);
                if (!trim(part).empty()) {
                    Clause c;
                    std::string why;
                    if (!parseClause(part, c, why)) return fail(r.cell + ": " + why);
                    if (!pred.empty()) pred += ';';
                    pred += c.text;
                    r.clauses.push_back(c);
                }
                if (b == std::string::npos) break;
                a = b + 1;
            }
            r.predicate = pred;
        }
        if (col.size() > 6 && !col[6].empty() && col[6] != ".") {
            if (!parseInt(col[6], r.n) || r.n < 0) return fail("bad n '" + col[6] + "'");
        }
        if (col.size() > 7 && !col[7].empty() && col[7] != ".") {
            if (!parseInt(col[7], r.bad) || r.bad < 0 || r.bad > r.n) return fail("bad count '" + col[7] + "' (must be 0..n)");
        }
        if (col.size() > 8 && !col[8].empty() && col[8] != ".") {
            double u;
            if (!parseNumber(col[8], u) || u < 0 || u > 1) return fail("bad upper '" + col[8] + "'");
            if (r.n > 0 && u < clopperPearsonUpper(r.n, r.bad) * 0.999 - 1e-9)
                return fail("upper " + col[8] + " is below the Clopper-Pearson bound of " + std::to_string(r.bad) + "/" +
                            std::to_string(r.n) + " (" + fmt(clopperPearsonUpper(r.n, r.bad)) + "); leave it '.' to recompute");
            r.upper = u;
        } else if (r.n > 0) {
            r.upper = clopperPearsonUpper(r.n, r.bad);
        }
        if (col.size() > 9) r.source = col[9];
        r.order = order++;
        m.rows_.push_back(std::move(r));
    }
    m.sortRows();
    *this = std::move(m);
    return true;
}

bool Matrix::load(const std::string& path, std::string& err) {
    std::ifstream in(path, std::ios::binary);
    if (!in) { err = "cannot open " + path; return false; }
    std::stringstream ss;
    ss << in.rdbuf();
    return parse(ss.str(), path, err);
}

std::string Matrix::toTsv() const {
    std::string o = "#dm_version=" + std::to_string(version) + "\n#tau_remove=" + fmt(tauRemove) +
                    "  #tau_join=" + fmt(tauJoin) + "  #min_n=" + std::to_string(minN) + "\n";
    o += "class\tcell\tprio\tverdict\tstatus\tpredicate\tn\tbad\tupper\tsource\n";
    for (const Row& r : rows_) {
        o += std::string(className(r.cls)) + '\t' + r.cell + '\t' + std::to_string(r.prio) + '\t' + r.label + '\t' +
             r.status + '\t' + r.predicate + '\t' + std::to_string(r.n) + '\t' + std::to_string(r.bad) + '\t' +
             (r.upper < 0 ? std::string(".") : fmt(r.upper)) + '\t' + r.source + '\n';
    }
    return o;
}

std::vector<const Row*> Matrix::rowsOf(Class c) const {
    std::vector<const Row*> v;
    for (const Row& r : rows_) if (r.cls == c) v.push_back(&r);
    return v;
}

const Row* Matrix::find(const std::string& cell) const {
    for (const Row& r : rows_) if (r.cell == cell) return &r;
    return nullptr;
}

std::string Matrix::demotion(const Row& row) const {
    if (row.verdict != Verdict::Act) return "";
    if (row.status == "audit") return "status=audit";   // also UNIQUE: an audited anchoring rule must not anchor
    if (row.label != "REMOVE" && row.label != "ACCEPT") return "";   // UNIQUE is a label, not an action: no n / upper gate
    if (row.status == "fixed") return "";
    if (row.n < minN) return "n<min_n";
    const double u = row.upper < 0 ? 1.0 : row.upper;
    if (u > tauFor(row.cls)) return "upper>tau";
    return "";
}

Decision Matrix::evaluate(Class c, const Features& fin, const Bounds& b) const {
    Features f = fin;
    f.derive();
    Decision d;
    d.ran = true;
    auto isNan = [&](const Clause& cl) {
        if (std::isnan(f.*(kFeatures[cl.feature].ptr))) return true;
        if (cl.rhsKind == Clause::Rhs::Feature) return std::isnan(f.*(kFeatures[cl.rhsIndex].ptr));
        return false;
    };
    // Fail closed: a guard (protect) row of a graph class that cannot be judged because a feature is
    // missing (no clause definitely false, some clause NaN) blocks the REMOVE rows after it.
    const bool graphClass = c == Class::TIP || c == Class::BULGE || c == Class::CON || c == Class::ISO;
    std::string guardOpen;
    for (const Row& r : rows_) {
        if (r.cls != c) continue;
        bool ok = true, anyFalse = false, anyNan = false;
        std::string nanFeature;
        for (const Clause& cl : r.clauses)
            if (!holds(cl, f, b)) {
                ok = false;
                if (isNan(cl)) { anyNan = true; if (nanFeature.empty()) nanFeature = kFeatures[cl.feature].name; }
                else anyFalse = true;
            }
        if (!ok && graphClass && r.verdict == Verdict::Protect && anyNan && !anyFalse) {
            if (!guardOpen.empty()) guardOpen += ',';
            guardOpen += r.cell + ":" + nanFeature;
        }
        if (!ok) {
            // A protect / refuse / defer row that could not be judged because a feature is missing
            // is skipped silently otherwise: record it (review finding 3).
            if (r.verdict != Verdict::Act || r.label == "REFUSE")
                for (const Clause& cl : r.clauses)
                    if (isNan(cl)) {
                        if (!d.unknown.empty()) d.unknown += ',';
                        d.unknown += r.cell + ":" + kFeatures[cl.feature].name;
                        break;
                    }
            continue;
        }
        std::string why = demotion(r);
        if (why.empty() && graphClass && !guardOpen.empty() && r.verdict == Verdict::Act && r.label == "REMOVE") {
            why = "guard-unknown";
            d.guardUnknown = guardOpen;
        }
        if (!why.empty() && d.matched == false) {
            // First demoted row: remember it, keep looking for a `fixed` row (the present 1.7
            // behaviour) that the demoted act row would otherwise shadow.
            d.matched = true;
            d.row = &r;
            d.cell = r.cell;
            d.nominal = r.verdict;
            d.nominalLabel = r.label;
            d.demoted = true;
            d.why = why;
            d.effective = Verdict::Defer;
            d.label = c == Class::REP ? "UNSURE" : "DEFER";
            continue;
        }
        if (d.matched) {
            // searching past a demoted row: only a fixed row may take over
            if (r.status != "fixed") continue;
            if (!guardOpen.empty() && r.verdict == Verdict::Act && r.label == "REMOVE") { d.guardUnknown = guardOpen; continue; }
            d.shadowed = d.cell;
            d.demoted = false;
            d.why.clear();
        }
        d.matched = true;
        d.row = &r;
        d.cell = r.cell;
        d.nominal = r.verdict;
        d.nominalLabel = r.label;
        d.effective = r.verdict;
        d.label = r.label;
        return d;
    }
    if (d.matched) return d;   // only the demoted row matched
    // No row fired: the class default (KEEP, or DEFER for JOIN, GAP and REP).
    d.cell = std::string(className(c)) + ".none";
    const bool deferClass = c == Class::JOIN || c == Class::GAP || c == Class::REP;
    d.nominal = d.effective = deferClass ? Verdict::Defer : Verdict::Protect;
    d.nominalLabel = d.label = c == Class::REP ? "UNSURE" : (deferClass ? "DEFER" : "KEEP");
    return d;
}

// ------------------------------------------------------------------ config and engine

bool Config::parseClasses(const std::string& text, unsigned& mask, std::string& err) {
    const unsigned all = (1u << kClassCount) - 1u;
    if (trim(text).empty()) { mask = all; return true; }
    unsigned m = 0;
    size_t a = 0;
    for (;;) {
        const size_t b = text.find(',', a);
        const std::string w = lower(trim(text.substr(a, b == std::string::npos ? std::string::npos : b - a)));
        Class c;
        if (!parseClassFlag(w, c)) {
            err = "unknown class '" + w + "' (expected a list of tip,bulge,con,iso,rep,join,gap)";
            return false;
        }
        m |= 1u << static_cast<int>(c);
        if (b == std::string::npos) break;
        a = b + 1;
    }
    mask = m;
    return true;
}

Config Config::fromEnv() {
    Config c;
    const v18::DmFlags f = v18::dmFlags();
    if (f.mode == "audit") c.mode = Mode::Audit;
    else if (f.mode == "act") c.mode = Mode::Act;
    if (c.mode == Mode::Off) return c;   // I1: mode 0 reads nothing else
    std::string err;
    if (!parseClasses(f.classes, c.classMask, err)) {
        std::fprintf(stderr, "error: TESSERACT_DM_CLASSES='%s' is not valid: %s\n", f.classes.c_str(), err.c_str());
        std::exit(2);
    }
    c.tablePath = f.table;
    if (f.ledger == "sample") c.ledger = LedgerMode::Sample;
    else if (f.ledger == "full") c.ledger = LedgerMode::Full;
    return c;
}

bool Engine::init(const Config& cfg, std::string& err) {
    cfg_ = cfg;
    counts_.clear();
    if (cfg.mode == Mode::Off) { m_ = Matrix(); return true; }
    if (cfg.tablePath.empty()) { m_ = Matrix::defaults(); return true; }
    Matrix m;
    if (!m.load(cfg.tablePath, err)) return false;
    if (m.rows().empty()) { err = cfg.tablePath + ": the table has no rows"; return false; }
    if (cfg.mode == Mode::Act)
        for (int i = 0; i < kClassCount; ++i)
            if (cfg.classActs(static_cast<Class>(i)) && m.rowsOf(static_cast<Class>(i)).empty()) {
                err = cfg.tablePath + ": no rows for the acting class " + kClassNames[i] +
                      " (list the classes that have rows in TESSERACT_DM_CLASSES, or add them)";
                return false;
            }
    m_ = std::move(m);
    return true;
}

bool Engine::init(const Config& cfg, Matrix m) {
    cfg_ = cfg;
    counts_.clear();
    m_ = cfg.mode == Mode::Off ? Matrix() : std::move(m);
    return true;
}

bool Engine::wantRow(Class c, const Decision& d, const Features& f, const Context& ctx) const {
    if (!ledger::enabled() || cfg_.ledger == LedgerMode::Off) return false;
    if (cfg_.ledger == LedgerMode::Full) return true;
    // sample (5.1): full rows for JOIN, GAP, REP, every DEFER, demotion, unknown feature and final-rung
    // decision; every other act (and keep) by a deterministic 1 % of the object key. (The earlier policy
    // also wrote every act with ratio >= 0.05 or none: 39 % of all decisions on a toy graph, about the
    // 440k of 2.16M rows that hit the graph-row cap on E. coli library 2.)
    if (d.effective == Verdict::Defer || d.demoted || !d.unknown.empty() || ctx.finalRung) return true;
    if (c == Class::JOIN || c == Class::GAP || c == Class::REP) return true;
    (void)f;
    return ctx.objKey != 0 && ctx.objKey % 100 == 0;   // an unset key (0) is never sampled in
}

Decision Engine::decide(Class c, Features f, const Bounds& b, const Context& ctx) const {
    if (cfg_.mode == Mode::Off) return Decision();
    f.derive();
    Decision d = m_.evaluate(c, f, b);
    d.binding = cfg_.mode == Mode::Act && cfg_.classActs(c);
    d.acted = d.binding && d.effective == Verdict::Act;
    {
        std::lock_guard<std::mutex> lk(mu_);
        CellCount& cc = counts_[d.cell];
        ++cc.fired;
        if (d.acted) ++cc.acted;
        if (d.demoted) ++cc.demoted;
    }
    const bool classIsJoin = c == Class::JOIN || c == Class::GAP;
    if (wantRow(c, d, f, ctx) && ledger::enabled()) {
        std::string reason = "cell=" + d.cell + ";mode=" + (cfg_.mode == Mode::Act ? "act" : "audit") +
                             ";binding=" + (d.binding ? "1" : "0") + ";acted=" + (d.acted ? "1" : "0") +
                             ";nominal=" + d.nominalLabel;
        if (d.demoted) reason += ";demoted=" + d.why;
        if (!d.shadowed.empty()) reason += ";shadowed=" + d.shadowed;
        if (!d.unknown.empty()) reason += ";unknown=" + d.unknown;
        if (!d.guardUnknown.empty()) reason += ";guard_unknown=" + d.guardUnknown;
        // The identity of the object for dm_fit: node ids are renumbered at every compaction, so the
        // caller's stable hash (not obj / len_bp) is what lets a re-decision be merged.
        reason += std::string(";class=") + className(c);
        if (ctx.objKey != 0) reason += ";obj_key=" + std::to_string(ctx.objKey);
        if (!ctx.actual.empty()) reason += ";actual=" + ctx.actual;
        if (classIsJoin) reason += ";from_end=" + std::to_string(ctx.fromEnd) + ";to_end=" + std::to_string(ctx.toEnd);
        if (cfg_.ledger == LedgerMode::Sample) reason += ";ledger=sample";
        reason += ";f:";
        bool first = true;
        for (const FeatureDef& fd : kFeatures) {
            const double v = f.*(fd.ptr);
            if (std::isnan(v)) continue;
            if (!first) reason += ',';
            first = false;
            reason += std::string(fd.name) + "=" + fmt(v);
        }
        const std::string rule = "dm:" + d.cell;
        // The executed vocabulary ('accept', 'remove') only for a decision that was executed: an
        // audit-mode or non-acting-class Act verdict is 'would_accept' etc., which the evaluation
        // does not read as a join that was made.
        const std::string decision = (d.effective == Verdict::Act && !d.acted) ? "would_" + lower(d.label) : lower(d.label);
        if (!classIsJoin) {
            const double ratio = !std::isnan(f.r) ? f.r : (!std::isnan(f.r_lo) ? f.r_lo : f.r_b);
            ledger::graph(ctx.k, ctx.round, rule, ctx.obj, ctx.lenBp, std::isnan(f.depth) ? ledger::kNA : f.depth,
                          std::isnan(f.sibling_depth) ? ledger::kNA : f.sibling_depth,
                          std::isnan(ratio) ? ledger::kNA : ratio, std::isnan(f.s_exp) ? ledger::kNA : f.s_exp,
                          std::isnan(f.in_deg) ? -1 : static_cast<int>(f.in_deg),
                          std::isnan(f.out_deg) ? -1 : static_cast<int>(f.out_deg), decision, reason, ctx.objKey);
        } else {
            const double rival = (!std::isnan(f.PA) && !std::isnan(f.AP)) ? std::max(f.PA, f.AP) : ledger::kNA;
            ledger::join(ctx.k, c == Class::JOIN ? "dm_join" : "dm_gap", ctx.obj, ctx.fromEnd, ctx.other, ctx.toEnd,
                         std::isnan(f.PP) ? ledger::kNA : f.PP, ledger::kNA, -1, rival,
                         std::isnan(f.thr) ? -1 : static_cast<long long>(f.thr), rule, decision, reason, ctx.objKey);
        }
    }
    return d;
}

std::map<std::string, Engine::CellCount> Engine::counts() const {
    std::lock_guard<std::mutex> lk(mu_);
    return counts_;
}

std::string Engine::summaryTsv() const {
    std::string o = "cell\tfired\tacted\tdemoted\n";
    for (const auto& kv : counts())
        o += kv.first + '\t' + std::to_string(kv.second.fired) + '\t' + std::to_string(kv.second.acted) + '\t' +
             std::to_string(kv.second.demoted) + '\n';
    return o;
}

}  // namespace dm
}  // namespace ts
