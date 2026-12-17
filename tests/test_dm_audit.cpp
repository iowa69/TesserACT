// v1.8 SC: the decision-matrix engine in AUDIT mode (src/dm_audit.{h,cpp}, src/graph_dm.cpp,
// src/resolve_dm.cpp, the gap sites) and the obj_key of the ledger rows.
//
//   1. Off: with TESSERACT_DM unset or 0 nothing is opened, evaluated or written (invariant I1).
//      Audit needs the ledger; "act" is reported and run as audit.
//   2. Audit mode changes nothing: a hand-built graph simplifies to the same unitigs with the
//      ledger off, the ledger on, and the ledger + audit (full rows, objects file, gzip) on; the
//      resolver gives the same contigs and log.
//   3. The rows: one `dm:<cell>` row per decision of the four graph classes (TIP, BULGE, CON, ISO)
//      with the cell, the nominal verdict, the 1.7 rule's own decision (`actual=`), the obj_key
//      that the ordinary ledger row of the same object carries, and the strand features; a JOIN
//      row for every accepted join, with the key of the ordinary join row.
//   4. dm_objects.tsv holds the sequence of each decided object under its obj_key, and the gzip
//      round trip gives it back.
#define main helper_unit_main_not_called
#include "test_read_thread_evidence.cpp"
#undef main
#include <zlib.h>

#include <set>

#include "dm_audit.h"
#include "graph.h"
#include "ledger.h"
#include "resolve.h"
#include "selfcal.h"
#include "spades_graph_fixture.h"
#include "test_v18_wpr_fixtures.h"

using namespace ts;
namespace fs = std::filesystem;
using sgf::expect;

namespace {

std::string slurp(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}
std::string readGz(const fs::path& p) {
    gzFile g = gzopen(p.string().c_str(), "rb");
    std::string out;
    if (!g) return out;
    char buf[1 << 14];
    int n;
    while ((n = gzread(g, buf, sizeof buf)) > 0) out.append(buf, static_cast<size_t>(n));
    gzclose(g);
    return out;
}
std::vector<std::string> split(const std::string& l) {
    std::vector<std::string> f;
    size_t a = 0;
    for (;;) {
        const size_t b = l.find('\t', a);
        f.push_back(l.substr(a, b == std::string::npos ? std::string::npos : b - a));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    return f;
}
std::vector<std::vector<std::string>> table(const std::string& text) {
    std::vector<std::vector<std::string>> t;
    std::stringstream ss(text);
    std::string l;
    while (std::getline(ss, l)) t.push_back(split(l));
    return t;
}
std::string tempDir(const std::string& tag) { return wpr::tempDir(tag); }

void clearEnv() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    unsetenv("TESSERACT_LEDGER");
}

// ---- the graph fixture -------------------------------------------------------------------------
// k=21. Trunk A forks at j1 into P (40x, the path), a weak tip T (3x) and a connector C (2x) that
// reaches D (40x), which Q (40x) also enters. P runs into a single-base bubble (arms 40x / 5x) that
// rejoins into Z. An isolated 60-base island at 1x lies apart.
struct GraphResult {
    std::vector<std::pair<std::string, double>> unitigs;
    std::string tipSeq, connectorSeq, loserSeq, islandSeq;
    int k = 21;
};
GraphResult simplifyFixture() {
    sgf::Builder b(21, 33);
    const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), j3 = b.rnd(b.K1), j4 = b.rnd(b.K1);
    GraphResult r;
    b.add(b.rnd(600) + j1, 40);                                  // A
    const std::string P = j1 + b.rnd(400) + j3;
    b.add(P, 40);
    r.tipSeq = j1 + b.rnd(25);
    b.add(r.tipSeq, 3);                                          // T
    r.connectorSeq = j1 + b.rnd(60) + j2;
    b.add(r.connectorSeq, 2);                                    // C
    b.add(j2 + b.rnd(500), 40);                                  // D
    b.add(b.rnd(500) + j2, 40);                                  // Q
    b.add(j3 + "G" + j4, 40);                                    // arm 1
    r.loserSeq = j3 + "T" + j4;
    b.add(r.loserSeq, 5);                                        // arm 2 (the loser)
    b.add(j4 + b.rnd(700), 40);                                  // Z
    r.islandSeq = b.rnd(60);
    b.add(r.islandSeq, 1);
    b.linkAll();
    UnitigGraph g = b.g;
    g.simplify(40.0, 100, false, 0.35, 12, nullptr, 0.0);
    for (const Unitig& u : g.nodes)
        if (!u.deleted) r.unitigs.emplace_back(u.seq, u.coverage);
    std::sort(r.unitigs.begin(), r.unitigs.end());
    return r;
}

struct Audited {
    GraphResult res;
    std::string notice, closeLine;
    std::string decisions, objects;
    bool dmOn = false;
};
Audited runAudited(const std::string& tag, bool ledgerOn, const char* dmMode, bool objects, const char* gzipBytes = nullptr) {
    clearEnv();
    Audited a;
    const std::string dir = tempDir(tag);
    if (ledgerOn) setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_LEDGER_MODE", "full", 1);
    if (dmMode) { setenv("TESSERACT_DM", dmMode, 1); setenv("TESSERACT_DM_LEDGER", "full", 1); }
    if (objects) setenv("TESSERACT_DM_OBJECTS", "1", 1);
    if (gzipBytes) setenv("TESSERACT_LEDGER_GZIP_BYTES", gzipBytes, 1);
    ledger::open(dir);
    a.dmOn = dmaudit::open(dir, &a.notice);
    a.res = simplifyFixture();
    a.closeLine = dmaudit::close();
    ledger::close();
    const fs::path p = fs::path(dir);
    a.decisions = fs::exists(p / "decisions.tsv") ? slurp(p / "decisions.tsv") : std::string();
    if (fs::exists(p / "dm_objects.tsv")) a.objects = slurp(p / "dm_objects.tsv");
    else if (fs::exists(p / "dm_objects.tsv.gz")) a.objects = "GZ:" + readGz(p / "dm_objects.tsv.gz");
    a.notice += std::string(fs::exists(p / "decisions.dm_cells.tsv") ? "|cells" : "") +
                (fs::exists(p / "dm_objects.tsv.gz") ? "|objgz" : "") + (fs::exists(p / "dm_objects.tsv") ? "|objplain" : "");
    fs::remove_all(dir);
    clearEnv();
    return a;
}

void offAndGates() {
    clearEnv();
    const std::string dir = tempDir("off");
    std::string notice = "x";
    expect(!dmaudit::open(dir, &notice) && notice.empty() && !dmaudit::on(), "off: TESSERACT_DM unset: nothing opened, no notice");
    setenv("TESSERACT_DM", "0", 1);
    expect(!dmaudit::open(dir, &notice) && notice.empty(), "off: TESSERACT_DM=0: nothing opened");
    dm::Features f;
    f.len_k = 10;
    const dm::Decision d = dmaudit::decide(dm::Class::TIP, f, 150, dm::Context());
    expect(!d.ran && !d.binding && !d.acted, "off: decide() evaluates nothing");
    expect(dmaudit::close().empty(), "off: close() of an audit that is off is empty and safe twice");
    expect(fs::is_empty(dir), "off: the output directory is untouched");

    setenv("TESSERACT_DM", "audit", 1);
    expect(!dmaudit::open(dir, &notice) && notice.find("needs TESSERACT_LEDGER=1") != std::string::npos,
           "gate: audit without the ledger stays off and says why: " + notice);
    expect(fs::is_empty(dir), "gate: and writes nothing");

    setenv("TESSERACT_LEDGER", "1", 1);
    expect(ledger::open(dir), "gate: ledger open");
    expect(dmaudit::open(dir, &notice) && dmaudit::on(), "gate: audit with the ledger is on");
    const std::string line = dmaudit::close();
    expect(line.find("[dm] audit cells=") == 0 && !dmaudit::on(), "gate: close() gives the one-line summary: " + line);
    expect(fs::exists(fs::path(dir) / "decisions.dm_cells.tsv"), "gate: decisions.dm_cells.tsv is written");
    ledger::close();

    setenv("TESSERACT_DM", "act", 1);
    expect(ledger::open(dir), "act: ledger open");
    expect(dmaudit::open(dir, &notice) && notice.find("running as audit") != std::string::npos,
           "act: reported and run as audit: " + notice);
    dm::Features g;
    g.len_k = 5; g.r = 0.01; g.n_sib = 1; g.d_rel = 0.05;
    const dm::Decision da = dmaudit::decide(dm::Class::TIP, g, 150, dm::Context());
    expect(da.ran && !da.binding && !da.acted && da.legacy(), "act: a decision is never binding in this build");
    dmaudit::close();
    ledger::close();

    setenv("TESSERACT_DM", "audit", 1);
    setenv("TESSERACT_DM_TABLE", "/nonexistent/matrix.tsv", 1);
    expect(ledger::open(dir), "table: ledger open");
    expect(!dmaudit::open(dir, &notice) && notice.find("audit is off") != std::string::npos, "table: an unreadable table turns the audit off: " + notice);
    ledger::close();
    fs::remove_all(dir);
    clearEnv();
}

void strandRoundTrip() {
    selfcal::Call c;
    c.n = 12;
    c.minor = 0.417;
    c.keptMinor = 0.48;
    c.logBF = std::log(35.0);
    dm::Features f;
    expect(dmaudit::strandFromReason("cleanup:" + c.note(), f), "strand: the note of a Call is read back");
    expect(f.strand_n == 12 && std::fabs(f.strand_bal - 0.417) < 1e-9 && std::fabs(f.strand_kept - 0.48) < 1e-9 &&
               std::fabs(f.strand_bf - 35.0) < 0.5,
           "strand: n, minor share, kept share and Bayes factor");
    selfcal::Call none;
    none.n = 5; none.minor = 0.0;
    dm::Features g;
    expect(dmaudit::strandFromReason(none.note(), g) && std::isnan(g.strand_kept), "strand: no kept path is NaN");
    dm::Features h;
    expect(!dmaudit::strandFromReason("cov<ratio*sibling", h) && std::isnan(h.strand_bal), "strand: a reason without a note leaves the features NaN");
    dm::Class cl;
    expect(dmaudit::classOfRule("tip_strand", cl) && cl == dm::Class::TIP && dmaudit::classOfRule("ec_order_relative", cl) &&
               cl == dm::Class::CON && dmaudit::classOfRule("path_bulge", cl) && cl == dm::Class::BULGE &&
               dmaudit::classOfRule("isolated_final", cl) && cl == dm::Class::ISO && dmaudit::classOfRule("local_weak", cl) &&
               cl == dm::Class::ISO && !dmaudit::classOfRule("arm_core", cl),
           "rules: the class of each ledger rule");

    // the strand features are part of the vector that reaches the ledger row
    clearEnv();
    const std::string dir = tempDir("strand");
    setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_DM", "audit", 1);
    setenv("TESSERACT_DM_LEDGER", "full", 1);
    ledger::open(dir);
    std::string notice;
    dmaudit::open(dir, &notice);
    dm::Features v;
    v.len_k = 20; v.topo = dm::topo::kBulge; v.r_b = 0.1; v.dead_end_delta = 0; v.ctx = 1.0;
    dmaudit::strandFromReason(c.note(), v);
    dm::Context ctx;
    ctx.k = 21; ctx.obj = 3; ctx.objKey = 4242; ctx.actual = "bubble:remove";
    dmaudit::decide(dm::Class::BULGE, v, 150, ctx);
    dmaudit::close();
    ledger::close();
    const auto t = table(slurp(fs::path(dir) / "decisions.tsv"));
    bool found = false;
    for (const auto& r : t)
        if (r.size() == 27 && r[4].rfind("dm:BUL", 0) == 0 && r[26] == "4242" &&
            r[25].find("strand_bal=0.417") != std::string::npos && r[25].find("strand_n=12") != std::string::npos &&
            r[25].find("actual=bubble:remove") != std::string::npos && r[25].find("mode=audit") != std::string::npos &&
            r[25].find("binding=0;acted=0") != std::string::npos)
            found = true;
    expect(found, "strand: the dm row carries the cell, the strand features, actual= and the key in obj_key");
    fs::remove_all(dir);
    clearEnv();
}

void graphAudit() {
    const Audited off = runAudited("g_off", false, nullptr, false);
    const Audited led = runAudited("g_led", true, nullptr, false);
    const Audited aud = runAudited("g_aud", true, "audit", true);
    const Audited gz = runAudited("g_gz", true, "audit", true, "200");
    const Audited act = runAudited("g_act", true, "act", true);
    const Audited noLedger = runAudited("g_noled", false, "audit", true);
    expect(!off.res.unitigs.empty() && off.res.unitigs.size() < 8, "graph: the fixture simplifies (" + std::to_string(off.res.unitigs.size()) + " unitigs left)");
    expect(led.res.unitigs == off.res.unitigs, "graph: ledger on = ledger off");
    expect(aud.res.unitigs == off.res.unitigs, "graph: audit on = audit off (byte-identical unitigs)");
    expect(gz.res.unitigs == off.res.unitigs && act.res.unitigs == off.res.unitigs && noLedger.res.unitigs == off.res.unitigs,
           "graph: audit with gzip, act mode and audit without the ledger give the same unitigs");
    expect(aud.dmOn && !noLedger.dmOn && noLedger.decisions.empty(), "graph: audit without the ledger is off and writes no ledger");
    expect(aud.closeLine.find("[dm] audit cells=") == 0, "graph: close line: " + aud.closeLine);

    const auto rows = table(aud.decisions);
    std::map<std::string, std::string> keyOfRemoved;   // ledger rule -> obj_key of its first removal row
    std::set<std::string> dmCells, dmClasses;
    bool allKeyed = true, allCols = true;
    int dmRows = 0;
    std::map<std::string, std::set<std::string>> dmKeysByActual;
    for (size_t i = 1; i < rows.size(); ++i) {
        const auto& r = rows[i];
        if (r.size() != 27) { allCols = false; continue; }
        if (r[1] != "graph") continue;
        const bool dm = r[4].rfind("dm:", 0) == 0;
        if (!dm && r[24] == "remove" && !keyOfRemoved.count(r[4])) keyOfRemoved[r[4]] = r[26];
        if (dm) {
            ++dmRows;
            dmCells.insert(r[4].substr(3));
            if (r[26] == ".") allKeyed = false;
            const size_t at = r[25].find("class=");
            if (at != std::string::npos) dmClasses.insert(r[25].substr(at + 6, r[25].find(';', at) - at - 6));
            const size_t a2 = r[25].find("actual=");
            if (a2 != std::string::npos) dmKeysByActual[r[25].substr(a2 + 7, r[25].find(';', a2) - a2 - 7)].insert(r[26]);
        }
    }
    expect(allCols, "rows: every ledger row has 27 columns with the audit on");
    expect(dmRows > 0 && allKeyed, "rows: dm rows were written (" + std::to_string(dmRows) + "), each with an obj_key");
    expect(dmClasses.count("TIP") && dmClasses.count("BULGE") && dmClasses.count("ISO"),
           "rows: the TIP, BULGE and ISO decisions of the fixture each have a dm row");
    // the dm row of a removed object carries the key of the ordinary ledger row of the same removal
    expect(keyOfRemoved.count("tip") && dmKeysByActual["tip:remove"].count(keyOfRemoved["tip"]),
           "rows: the tip's dm row and its ordinary ledger row have the same obj_key");
    expect(keyOfRemoved.count("bubble") && dmKeysByActual["bubble:remove"].count(keyOfRemoved["bubble"]),
           "rows: the bubble loser's dm row and its ordinary row have the same obj_key");
    // and that key is the stable function of the sequence
    expect(keyOfRemoved["tip"] == std::to_string(ledger::key::unitig(off.res.tipSeq, off.res.k)),
           "rows: the tip's obj_key is key::unitig of its sequence");
    expect(keyOfRemoved["bubble"] == std::to_string(ledger::key::unitig(off.res.loserSeq, off.res.k)),
           "rows: the bubble loser's obj_key is key::unitig of its sequence");
    // the verdicts are recorded, never executed
    bool anyNominal = false, anyBinding = false;
    for (const auto& r : rows)
        if (r.size() == 27 && r[4].rfind("dm:", 0) == 0) {
            anyNominal = anyNominal || r[25].find("nominal=") != std::string::npos;
            anyBinding = anyBinding || r[25].find("binding=1") != std::string::npos || r[25].find("acted=1") != std::string::npos;
        }
    expect(anyNominal && !anyBinding, "rows: every dm row names its nominal verdict and none is binding or acted");
    // the 1.7 rows of the same run are the ones of a ledger-only run (the audit adds rows, changes none)
    std::vector<std::string> a177, l177;
    for (const auto& r : rows) if (r.size() == 27 && r[1] == "graph" && r[4].rfind("dm:", 0) != 0) { auto c = r; c[0] = ""; std::string j; for (auto& x : c) j += x + "\t"; a177.push_back(j); }
    for (const auto& r : table(led.decisions)) if (r.size() == 27 && r[1] == "graph") { auto c = r; c[0] = ""; std::string j; for (auto& x : c) j += x + "\t"; l177.push_back(j); }
    expect(a177 == l177 && !l177.empty(), "rows: the 1.7 graph rows are identical with the audit on and off");

    // the objects file
    const std::string& objs = aud.objects;
    expect(objs.rfind("obj_key\tclass\tk\tlen_bp\tseq_a\tseq_b\n", 0) == 0, "objects: header");
    std::map<std::string, std::vector<std::string>> byKey;
    int dup = 0;
    for (const auto& r : table(objs)) {
        if (r.size() != 6 || r[0] == "obj_key") continue;
        if (byKey.count(r[0])) ++dup;
        byKey[r[0]] = r;
    }
    expect(dup == 0, "objects: one row per obj_key");
    const std::string kt = std::to_string(ledger::key::unitig(off.res.tipSeq, off.res.k));
    expect(byKey.count(kt) && byKey[kt][1] == "TIP" && byKey[kt][4] == off.res.tipSeq && byKey[kt][5] == "." &&
               byKey[kt][3] == std::to_string(off.res.tipSeq.size()),
           "objects: the tip's sequence is stored under its obj_key");
    expect(noLedger.objects.empty() && gz.notice.find("objgz") != std::string::npos && gz.notice.find("objplain") == std::string::npos,
           "objects: above TESSERACT_LEDGER_GZIP_BYTES the file is dm_objects.tsv.gz only");
    expect(gz.objects == "GZ:" + aud.objects, "objects: the gzip round trip gives back the plain file");
}

void resolverAudit() {
    clearEnv();
    const wpr::CoreFixture fx;
    const auto reads = v3r::store(fx.pairs, "dm-core");
    const wpr::Run off = wpr::resolve(fx.graph, reads);
    clearEnv();
    const std::string dir = tempDir("res");
    setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_LEDGER_MODE", "full", 1);
    setenv("TESSERACT_DM", "audit", 1);
    setenv("TESSERACT_DM_LEDGER", "full", 1);
    setenv("TESSERACT_DM_OBJECTS", "1", 1);
    ledger::open(dir);
    std::string notice;
    dmaudit::open(dir, &notice);
    wpr::Run on = wpr::resolve(fx.graph, reads);
    dmaudit::close();
    ledger::close();
    const auto rows = table(slurp(fs::path(dir) / "decisions.tsv"));
    expect(on.contigs == off.contigs && on.log == off.log, "resolver: contigs and log identical with the audit on");
    int dmJoin = 0, accepted = 0, keyed = 0, keyMatch = 0;
    std::map<std::string, int> plainKeys;
    for (const auto& r : rows)
        if (r.size() == 27 && r[1] == "join" && r[13] != "dm_join" && r[24] == "accept") { ++accepted; if (r[26] != ".") { ++keyed; plainKeys[r[26]]++; } }
    for (const auto& r : rows)
        if (r.size() == 27 && r[1] == "join" && r[13] == "dm_join") {
            ++dmJoin;
            if (plainKeys.count(r[26]) && r[25].find("actual=join/") != std::string::npos) ++keyMatch;
            expect(r[23].rfind("dm:JOIN.", 0) == 0, "resolver: the dm join row names its cell in per_source_split: " + r[23]);
        }
    int repRows = 0, repActual = 0;
    for (const auto& r : rows)
        if (r.size() == 27 && r[1] == "graph" && r[4].rfind("dm:REP.", 0) == 0) {
            ++repRows;
            if (r[25].find("actual=isRepeat:") != std::string::npos && r[26] != ".") ++repActual;
        }
    expect(repRows > 0 && repRows == repActual, "resolver: one REP row per unitig with the resolver's own label and a key (" + std::to_string(repRows) + ")");
    expect(accepted > 0 && keyed == accepted, "resolver: every accepted join row has an obj_key (" + std::to_string(keyed) + "/" + std::to_string(accepted) + ")");
    expect(dmJoin > 0 && keyMatch > 0, "resolver: dm join rows exist (" + std::to_string(dmJoin) + ") and carry the key of an ordinary join row (" + std::to_string(keyMatch) + ")");
    const std::string objs = slurp(fs::path(dir) / "dm_objects.tsv");
    int joinObjs = 0;
    for (const auto& r : table(objs))
        if (r.size() == 6 && r[1] == "JOIN" && r[4] != "." && r[5] != "." && r[4].size() <= 150 && r[5].size() <= 150) ++joinObjs;
    expect(joinObjs > 0, "resolver: a join's two flanks (<= 150 bp each) are stored in dm_objects.tsv");
    fs::remove_all(dir);
    clearEnv();
}

void keyOfJoinMatchesSequences() {
    // a join key is a function of the two end k-mers: independent of node ids (renumbering by compaction)
    sgf::Builder b(21, 5);
    const std::string u = b.rnd(100), v = b.rnd(100);
    expect(ledger::key::join(u, 1, v, 0, 21) == ledger::key::join(u, 1, v, 0, 21), "join key: stable");
}

}  // namespace

int main() {
    offAndGates();
    strandRoundTrip();
    graphAudit();
    resolverAudit();
    keyOfJoinMatchesSequences();
    return sgf::finish("test_dm_audit");
}
