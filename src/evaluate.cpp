// The evaluation module: layers G (graph), J (join ledger), K (k-mer self-check) and R (raw
// reads mapped to the final contigs), the per-junction verdicts and the integrity verdict.
// The rules are stated in evaluate.h; this file is their implementation and the file writers.
//
// File formats (all tab-separated, one header line):
//   evaluation.tsv            key, value: the run-level numbers
//   evaluation.contigs.tsv    one row per record of contigs.fasta
//   evaluation.junctions.tsv  one row per junction (link, core) and per clip cluster (clip,
//                             clipcore); start/end are 0-based, end exclusive, as in BED
//   evaluation.disputed.tsv   one row per read-disputed site; pos is 1-based, as in a VCF
#include "evaluate.h"
#include "worker_pool.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <array>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <thread>
#include <unordered_map>
#include <pthread.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include "base_certainty.h"
#include "envflags.h"
#include "gfa.h"
#include "graph.h"
#include "ledger.h"
#include "mappolish.h"
#include "p2_json.h"
#include "report.h"
#include "seqio.h"
#include "util.h"
#include "v18_flags.h"
#include "version.h"
#include "steady_sort.h"

namespace ts {
namespace evaluate {

namespace {

// ---------------------------------------------------------------------------- small helpers

std::string htmlEscape(const std::string& s) {
    std::string o;
    o.reserve(s.size());
    for (char c : util::validUtf8(s)) {
        switch (c) {
            case '&': o += "&amp;"; break;
            case '<': o += "&lt;"; break;
            case '>': o += "&gt;"; break;
            case '"': o += "&quot;"; break;
            default: o += c;
        }
    }
    return o;
}

std::string firstWord(const std::string& s) {
    size_t e = 0;
    while (e < s.size() && s[e] != ' ' && s[e] != '\t') ++e;
    return s.substr(0, e);
}

std::string num(double v, int prec = 2) {
    if (!std::isfinite(v)) return ".";
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*f", prec, v);
    return buf;
}

// A count or depth that may be "not known" (negative): "." in a TSV.
std::string numOrDot(double v, int prec = 2) { return v < 0 ? std::string(".") : num(v, prec); }

std::string tsvText(const std::string& s) {
    if (s.empty()) return ".";
    std::string o = s;
    for (char& c : o) if (c == '\t' || c == '\n' || c == '\r') c = ' ';
    return o;
}

// 0..3 for ACGT in either case, 4 for anything else.
struct BaseCodes {
    unsigned char t[256];
    BaseCodes() {
        std::memset(t, 4, sizeof t);
        t[static_cast<unsigned char>('A')] = t[static_cast<unsigned char>('a')] = 0;
        t[static_cast<unsigned char>('C')] = t[static_cast<unsigned char>('c')] = 1;
        t[static_cast<unsigned char>('G')] = t[static_cast<unsigned char>('g')] = 2;
        t[static_cast<unsigned char>('T')] = t[static_cast<unsigned char>('t')] = 3;
    }
};
const BaseCodes kCodes;
inline int codeOf(char c) { return kCodes.t[static_cast<unsigned char>(c)]; }

std::size_t n50Of(std::vector<std::size_t> lens) {
    if (lens.empty()) return 0;
    ::steady::sort(lens.begin(), lens.end(), std::greater<std::size_t>());
    unsigned long long total = 0, acc = 0;
    for (std::size_t l : lens) total += l;
    for (std::size_t l : lens) {
        acc += l;
        if (2 * acc >= total) return l;
    }
    return lens.back();
}

double weightedMedian(std::vector<std::pair<double, double>>& v) {
    if (v.empty()) return 0.0;
    ::steady::sort(v.begin(), v.end());
    double tot = 0, acc = 0;
    for (const auto& x : v) tot += x.second;
    for (const auto& x : v) {
        acc += x.second;
        if (acc >= tot / 2) return x.first;
    }
    return v.back().first;
}

const std::vector<std::string>& emptyStrings() {
    static const std::vector<std::string> kEmpty;
    return kEmpty;
}

// ------------------------------------------------------------------- layer G: the inventory

// Where a junction row sits in its contig's walk; used to attach ledger rows (layer J).
struct JunctionAux {
    std::size_t path = 0;      // index into Input::paths
    std::size_t stepLo = 0;    // link: steps stepLo, stepLo + 1; core: the core is step stepLo
    std::size_t joinSteps = 0; // steps spanned by the ledger row attached so far (0 = none)
    // Bases of the unitig before (after) the window that are its own, not shared with the
    // window: an anchor longer than this would test the next junction along as well.
    std::size_t capLeft = 0, capRight = 0;
};

std::string segmentName(const Input& in, uint32_t u) {
    if (in.segmentNames && u < in.segmentNames->size()) return (*in.segmentNames)[u];
    return std::to_string(u);
}

int liveDegree(const UnitigGraph& g, uint32_t u, int end) {
    int n = 0;
    for (const Link& l : g.nodes[u].ends[end]) {
        if (l.to < g.nodes.size() && !g.nodes[l.to].deleted) ++n;
    }
    return n;
}

double depthSum(const UnitigGraph& g, uint32_t u, int end, int& strongArms, double coreDepth) {
    double s = 0;
    strongArms = 0;
    for (const Link& l : g.nodes[u].ends[end]) {
        if (l.to >= g.nodes.size() || g.nodes[l.to].deleted) continue;
        const double c = g.nodes[l.to].coverage;
        if (std::isfinite(c) && c > 0) {
            s += c;
            if (c >= 0.25 * coreDepth) ++strongArms;
        }
    }
    return s;
}

std::string upper(const std::string& s) {
    std::string o = s;
    for (char& c : o) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return o;
}

// v1.8 evaluation-5: a unitig is a bubble arm when another live unitig runs between one of its
// entry neighbours and one of its exit neighbours (the two arms of a bubble, or of a pair of
// copies of a repeat that differ inside the unitig).
bool bubbleArm(const UnitigGraph& g, uint32_t u, int entry, int exitEnd) {
    for (const Link& p : g.nodes[u].ends[entry]) {
        if (p.to >= g.nodes.size() || g.nodes[p.to].deleted) continue;
        for (const Link& w : g.nodes[p.to].ends[p.toEnd]) {
            if (w.to == u || w.to >= g.nodes.size() || g.nodes[w.to].deleted) continue;
            for (const Link& s : g.nodes[w.to].ends[1 - w.toEnd])
                for (const Link& x : g.nodes[u].ends[exitEnd])
                    if (s == x) return true;
        }
    }
    return false;
}

// The walk of one record in the record's own coordinates: where each step starts, and its name.
struct Walk {
    std::vector<long long> start;
    std::vector<std::string> label;   // "12+"
    // The step that holds position x ("" when the record has no walk).
    std::string at(std::size_t x) const {
        std::string best;
        for (std::size_t i = 0; i < start.size(); ++i) {
            if (start[i] <= static_cast<long long>(x)) best = label[i];
            else break;
        }
        return best;
    }
};

std::vector<Junction> inventory(const Input& in, std::vector<char>* withPath, std::vector<JunctionAux>* aux,
                                std::vector<Walk>* walks = nullptr, bool armRows = false, bool compositeRows = false,
                                const Thresholds* thr = nullptr) {
    std::vector<Junction> out;
    const std::size_t nRec = in.names ? in.names->size() : 0;
    if (withPath) withPath->assign(nRec, 0);
    if (aux) aux->clear();
    if (walks) walks->assign(nRec, Walk());
    if (!in.names || !in.seqs || !in.paths || !in.graph || in.k < 2 || in.seqs->size() != nRec) return out;
    const UnitigGraph& g = *in.graph;
    const std::size_t ov = static_cast<std::size_t>(in.k - 1);

    std::unordered_map<std::string, std::size_t> recordOf;
    for (std::size_t i = 0; i < nRec; ++i) {
        recordOf.emplace((*in.names)[i], i);
        recordOf.emplace(firstWord((*in.names)[i]), i);
    }
    std::vector<char> done(nRec, 0);

    for (std::size_t pi = 0; pi < in.paths->size(); ++pi) {
        const GfaPath& p = (*in.paths)[pi];
        const std::size_t steps = p.oriented.size();
        if (steps == 0) continue;
        auto rec = recordOf.find(p.name);
        if (rec == recordOf.end()) rec = recordOf.find(firstWord(p.name));
        if (rec == recordOf.end()) continue;
        const std::size_t ci = rec->second;
        if (done[ci]) continue;
        const std::string& record = (*in.seqs)[ci];

        // Where each step starts in the sequence the walk spells.
        std::vector<long long> start(steps, 0);
        std::vector<std::size_t> len(steps, 0);
        std::vector<int> gap(steps, 0);
        bool ok = true;
        for (std::size_t i = 0; i < steps && ok; ++i) {
            const uint64_t u = p.oriented[i] >> 1;
            if (u >= g.nodes.size() || g.nodes[u].deleted) { ok = false; break; }
            len[i] = g.nodes[u].seq.size();
            if (i == 0) continue;
            gap[i] = i < p.gaps.size() ? p.gaps[i] : 0;
            if (gap[i] > 0) {
                start[i] = start[i - 1] + static_cast<long long>(len[i - 1]) + gap[i];
            } else {
                if (len[i - 1] <= ov || len[i] <= ov) { ok = false; break; }
                start[i] = start[i - 1] + static_cast<long long>(len[i - 1]) - static_cast<long long>(ov);
            }
        }
        if (!ok) continue;

        // The walk must spell the record: exactly, or the record is a stretch of it (an end was
        // trimmed after the walk was fixed). Otherwise the record has no usable walk.
        std::string spelled;
        spelled.reserve(static_cast<std::size_t>(start[steps - 1]) + len[steps - 1]);
        for (std::size_t i = 0; i < steps; ++i) {
            const uint32_t u = static_cast<uint32_t>(p.oriented[i] >> 1);
            const std::string s = g.oriented(u, static_cast<int>(p.oriented[i] & 1));
            if (i == 0) spelled += s;
            else if (gap[i] > 0) { spelled.append(static_cast<std::size_t>(gap[i]), 'N'); spelled += s; }
            else spelled.append(s, ov, std::string::npos);
        }
        long long offset = 0;
        // A letter the record masks (N) stands for whatever the walk spells there.
        // So does a small letter where --meta writes the most probable one at every uncertain place: the graph may hold another.
        const bool guesses = certainty::smallLetters() == 2;
        const auto sameLetter = [](char walk, char written) { return written == 'N' || walk == written; };
        const std::string walkText = upper(spelled);
        std::string text = upper(record);
        if (guesses) for (std::size_t i = 0; i < text.size(); ++i) if (record[i] >= 'a') text[i] = 'N';
        if (walkText.size() != text.size() || !std::equal(walkText.begin(), walkText.end(), text.begin(), sameLetter)) {
            if (record.size() >= spelled.size() || record.size() < 2 * ov) continue;
            const auto at = std::search(walkText.begin(), walkText.end(), text.begin(), text.end(), sameLetter);
            if (at == walkText.end()) continue;
            offset = static_cast<long long>(at - walkText.begin());
        }
        done[ci] = 1;
        if (withPath) (*withPath)[ci] = 1;

        const long long recLen = static_cast<long long>(record.size());
        auto orientOf = [&](std::size_t i) { return static_cast<int>(p.oriented[i] & 1); };
        auto unitigOf = [&](std::size_t i) { return static_cast<uint32_t>(p.oriented[i] >> 1); };
        auto entryEnd = [&](std::size_t i) { return orientOf(i) == 0 ? 0 : 1; };
        auto exitEnd = [&](std::size_t i) { return orientOf(i) == 0 ? 1 : 0; };
        auto label = [&](std::size_t i) { return segmentName(in, unitigOf(i)) + (orientOf(i) == 0 ? "+" : "-"); };
        auto cov = [&](std::size_t i) {
            const double c = g.nodes[unitigOf(i)].coverage;
            return std::isfinite(c) ? c : 0.0;
        };

        if (walks) {
            for (std::size_t i = 0; i < steps; ++i) {
                (*walks)[ci].start.push_back(start[i] - offset);
                (*walks)[ci].label.push_back(label(i));
            }
        }

        const std::size_t first = out.size();
        for (std::size_t i = 0; i + 1 < steps; ++i) {
            if (gap[i + 1] > 0) continue;   // a scaffold gap is not a graph junction
            const long long L = start[i + 1] - offset;
            const long long R = start[i] + static_cast<long long>(len[i]) - offset;
            if (L < 1 || R > recLen - 1 || R <= L) continue;   // the window must have a base on each side
            Junction j;
            j.contig = ci;
            j.kind = "link";
            j.start = static_cast<std::size_t>(L);
            j.end = static_cast<std::size_t>(R);
            j.cut = static_cast<std::size_t>((L + R) / 2);
            j.segments = label(i) + "," + label(i + 1);
            j.segmentIds = {segmentName(in, unitigOf(i)), segmentName(in, unitigOf(i + 1))};
            j.outDeg = liveDegree(g, unitigOf(i), exitEnd(i));
            j.inDeg = liveDegree(g, unitigOf(i + 1), entryEnd(i + 1));
            j.depthPrev = cov(i);
            j.depthNext = cov(i + 1);
            const double ratio = j.depthPrev > 0 ? j.depthNext / j.depthPrev : 0.0;
            j.flow = (ratio >= 0.5 && ratio <= 2.0) ? "even" : "step";
            out.push_back(std::move(j));
            if (aux) aux->push_back({pi, i, 0, len[i] - ov, len[i + 1] - ov});
        }
        for (std::size_t i = 1; i + 1 < steps; ++i) {
            if (gap[i] > 0 || gap[i + 1] > 0) continue;
            const uint32_t u = unitigOf(i);
            const int inDeg = liveDegree(g, u, entryEnd(i)), outDeg = liveDegree(g, u, exitEnd(i));
            if (inDeg < 2 || outDeg < 2) continue;
            const long long L = start[i] - offset;
            const long long R = L + static_cast<long long>(len[i]);
            if (L < 1 || R > recLen - 1) continue;
            Junction j;
            j.contig = ci;
            j.kind = "core";
            j.core = true;
            j.start = static_cast<std::size_t>(L);
            j.end = static_cast<std::size_t>(R);
            j.cut = static_cast<std::size_t>((L + R) / 2);
            j.segments = label(i - 1) + "," + label(i) + "," + label(i + 1);
            j.segmentIds = {segmentName(in, unitigOf(i - 1)), segmentName(in, u), segmentName(in, unitigOf(i + 1))};
            j.inDeg = inDeg;
            j.outDeg = outDeg;
            j.coreLen = len[i];
            j.depthPrev = cov(i - 1);
            j.depthCore = cov(i);
            j.depthNext = cov(i + 1);
            // Depth flow (DECISION_MATRIX REP.1, the arm-sum form): the core is shared by two
            // genomic paths when at least two of its entries (or exits) each carry a quarter of
            // its depth and together they account for it.
            if (j.depthCore > 0) {
                int strongIn = 0, strongOut = 0;
                const double sumIn = depthSum(g, u, entryEnd(i), strongIn, j.depthCore);
                const double sumOut = depthSum(g, u, exitEnd(i), strongOut, j.depthCore);
                j.flowIn = sumIn / j.depthCore;
                j.flowOut = sumOut / j.depthCore;
                const bool sharedIn = strongIn >= 2 && j.flowIn >= 0.6 && j.flowIn <= 1.4;
                const bool sharedOut = strongOut >= 2 && j.flowOut >= 0.6 && j.flowOut <= 1.4;
                if (sharedIn || sharedOut) j.flow = "shared";
                else if (j.depthPrev >= 0.7 * j.depthCore && j.depthNext >= 0.7 * j.depthCore) j.flow = "through";
                else j.flow = "unclear";
            } else {
                j.flow = "unclear";
            }
            out.push_back(std::move(j));
            if (aux) aux->push_back({pi, i, 0, len[i - 1] - ov, len[i + 1] - ov});
        }
        // v1.8 evaluation-5 / -6: composite rows over several unitigs (both default off).
        if ((armRows || compositeRows) && thr) {
            std::vector<char> coreStep(steps, 0), armStep(steps, 0);
            for (std::size_t i = 1; i + 1 < steps; ++i) {
                if (gap[i] > 0 || gap[i + 1] > 0) continue;
                const uint32_t u = unitigOf(i);
                coreStep[i] = liveDegree(g, u, entryEnd(i)) >= 2 && liveDegree(g, u, exitEnd(i)) >= 2;
                armStep[i] = bubbleArm(g, u, entryEnd(i), exitEnd(i));
            }
            auto noGap = [&](std::size_t lo, std::size_t hi) {   // steps lo..hi joined by overlaps
                for (std::size_t x = lo + 1; x <= hi; ++x) if (gap[x] > 0) return false;
                return true;
            };
            auto labels = [&](std::size_t lo, std::size_t hi, std::vector<std::string>& ids) {
                std::string text;
                for (std::size_t x = lo; x <= hi; ++x) {
                    text += (x > lo ? "," : "") + label(x);
                    ids.push_back(segmentName(in, unitigOf(x)));
                }
                return text;
            };
            auto emit = [&](const char* kind, std::size_t a, std::size_t b, long long L, long long R, std::size_t capL, std::size_t capR) {
                if (L < 1 || R > recLen - 1 || R <= L) return;
                if (static_cast<std::size_t>(R - L) > thr->compositeMaxLength) return;
                Junction j;
                j.contig = ci;
                j.kind = kind;
                j.core = true;
                j.start = static_cast<std::size_t>(L);
                j.end = static_cast<std::size_t>(R);
                j.cut = static_cast<std::size_t>((L + R) / 2);
                j.segments = labels(a, b, j.segmentIds);
                j.inDeg = liveDegree(g, unitigOf(a), entryEnd(a));
                j.outDeg = liveDegree(g, unitigOf(b), exitEnd(b));
                j.coreLen = static_cast<std::size_t>(R - L);
                j.depthPrev = cov(a);
                j.depthNext = cov(b);
                j.depthCore = cov(a + (b - a) / 2);
                j.flow = "composite";
                out.push_back(std::move(j));
                if (aux) aux->push_back({pi, a, 0, capL, capR});
            };
            if (compositeRows) {
                for (std::size_t c1 = 1; c1 + 1 < steps; ++c1) {
                    if (!coreStep[c1]) continue;
                    int cores = 1;
                    for (std::size_t c2 = c1 + 1; c2 + 1 < steps && cores < thr->compositeMaxCores; ++c2) {
                        if (gap[c2] > 0 || gap[c2 + 1] > 0) break;
                        if (!coreStep[c2]) continue;
                        ++cores;
                        if (!noGap(c1 - 1, c2 + 1)) break;
                        emit("composite", c1 - 1, c2 + 1, start[c1] - offset, start[c2] + static_cast<long long>(len[c2]) - offset,
                             len[c1 - 1] - ov, len[c2 + 1] - ov);
                    }
                }
            }
            if (armRows) {
                std::size_t prevArm = steps;
                for (std::size_t b = 1; b + 1 < steps; ++b) {
                    if (!armStep[b]) continue;
                    const std::size_t a = prevArm;
                    prevArm = b;
                    if (a >= steps) continue;
                    if (!(b >= a + 3 || (b == a + 2 && !coreStep[a + 1]))) continue;   // one core between: the core row is this test
                    if (!noGap(a, b)) continue;
                    emit("arm", a, b, start[a + 1] - offset, start[b] + static_cast<long long>(ov) - offset,
                         len[a] - ov, len[b] - ov);
                }
            }
        }
        // Rows of one contig by position; the auxiliary rows move with them.
        const std::size_t n = out.size() - first;
        std::vector<std::size_t> order(n);
        for (std::size_t x = 0; x < n; ++x) order[x] = first + x;
        ::steady::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            if (out[a].start != out[b].start) return out[a].start < out[b].start;
            if (out[a].end != out[b].end) return out[a].end < out[b].end;
            return a < b;
        });
        std::vector<Junction> sorted;
        std::vector<JunctionAux> sortedAux;
        sorted.reserve(n);
        for (std::size_t x = 0; x < n; ++x) {
            sorted.push_back(std::move(out[order[x]]));
            sorted.back().index = static_cast<int>(x + 1);
            if (aux) sortedAux.push_back((*aux)[order[x]]);
        }
        for (std::size_t x = 0; x < n; ++x) {
            out[first + x] = std::move(sorted[x]);
            if (aux) (*aux)[first + x] = sortedAux[x];
        }
    }
    return out;
}

// ------------------------------------------------------------------ layer J: the join ledger

struct LedgerInfo {
    bool available = false;        // the ledger was on and holds join rows
    std::size_t rows = 0, accepted = 0, matched = 0, dropped = 0;
    std::size_t junctionsLabelled = 0;
};

bool isAccept(const std::string& decision) {
    return decision == "accept" || decision == "accepted" || decision == "join";
}

LedgerInfo applyLedger(const Input& in, std::vector<Junction>& junctions, std::vector<JunctionAux>& aux) {
    LedgerInfo info;
    const std::vector<ledger::JoinRecord> rows = ledger::joinRecords();
    info.rows = rows.size();
    info.dropped = ledger::joinRecordsDropped();
    info.available = !rows.empty();
    if (rows.empty() || !in.paths || junctions.empty()) return info;

    // Steps of every walk by unitig.
    struct Step { std::size_t path, step; };
    std::unordered_map<uint64_t, std::vector<Step>> stepsOf;
    for (std::size_t pi = 0; pi < in.paths->size(); ++pi) {
        const GfaPath& p = (*in.paths)[pi];
        for (std::size_t s = 0; s < p.oriented.size(); ++s) stepsOf[p.oriented[s] >> 1].push_back({pi, s});
    }
    // Junction rows by walk.
    std::unordered_map<std::size_t, std::vector<std::size_t>> rowsOfPath;
    for (std::size_t j = 0; j < junctions.size(); ++j) {
        if (junctions[j].kind != "link" && junctions[j].kind != "core") continue;   // composite rows carry no ledger row
        rowsOfPath[aux[j].path].push_back(j);
    }

    auto exitEnd = [](uint64_t oriented) { return (oriented & 1) == 0 ? 1 : 0; };
    auto entryEnd = [](uint64_t oriented) { return (oriented & 1) == 0 ? 0 : 1; };

    for (const ledger::JoinRecord& r : rows) {
        if (!isAccept(r.decision)) continue;
        ++info.accepted;
        if (r.fromNode < 0 || r.toNode < 0) continue;
        if (r.k > 0 && in.k > 0 && r.k != in.k) continue;   // ids of another rung's graph
        const auto from = stepsOf.find(static_cast<uint64_t>(r.fromNode));
        const auto to = stepsOf.find(static_cast<uint64_t>(r.toNode));
        if (from == stepsOf.end() || to == stepsOf.end()) continue;
        // The tightest pair of steps of one walk that leaves `from` through its recorded end and
        // enters `to` through its recorded end, in either direction of travel.
        bool found = false;
        std::size_t bestPath = 0, bestLo = 0, bestHi = 0;
        for (const Step& a : from->second) {
            for (const Step& b : to->second) {
                if (a.path != b.path || a.step == b.step) continue;
                const GfaPath& p = (*in.paths)[a.path];
                bool fits;
                if (a.step < b.step) {
                    fits = (r.fromEnd < 0 || exitEnd(p.oriented[a.step]) == r.fromEnd) &&
                           (r.toEnd < 0 || entryEnd(p.oriented[b.step]) == r.toEnd);
                } else {
                    fits = (r.toEnd < 0 || exitEnd(p.oriented[b.step]) == r.toEnd) &&
                           (r.fromEnd < 0 || entryEnd(p.oriented[a.step]) == r.fromEnd);
                }
                if (!fits) continue;
                const std::size_t lo = std::min(a.step, b.step), hi = std::max(a.step, b.step);
                if (!found || hi - lo < bestHi - bestLo) {
                    found = true;
                    bestPath = a.path;
                    bestLo = lo;
                    bestHi = hi;
                }
            }
        }
        if (!found) continue;
        ++info.matched;
        const auto rowsHere = rowsOfPath.find(bestPath);
        if (rowsHere == rowsOfPath.end()) continue;
        for (std::size_t j : rowsHere->second) {
            Junction& J = junctions[j];
            JunctionAux& A = aux[j];
            const bool inside = J.core ? (A.stepLo > bestLo && A.stepLo < bestHi)
                                       : (A.stepLo >= bestLo && A.stepLo + 1 <= bestHi);
            if (!inside) continue;
            const std::size_t width = bestHi - bestLo;
            if (A.joinSteps != 0 && A.joinSteps <= width) continue;   // a tighter join already labels it
            if (!J.hasJoin) ++info.junctionsLabelled;
            A.joinSteps = width;
            J.hasJoin = true;
            J.joinKind = r.kind;
            J.joinSplit = r.perSourceSplit;
            J.joinPairsFrom = r.pairsFrom;
            J.joinPairsTo = r.pairsTo;
            J.joinRivalPairs = r.rivalPairs;
            J.joinThreadReads = r.threadReads;
        }
    }
    return info;
}

// ------------------------------------------------------------- layer R: reading the raw reads

// FASTQ (4-line records) or FASTA, gzipped or not; one record at a time.
class RecordReader {
public:
    RecordReader() : buf_(1u << 20) {}
    ~RecordReader() { close(); }
    RecordReader(const RecordReader&) = delete;
    RecordReader& operator=(const RecordReader&) = delete;

    bool open(const std::string& path) {
        close();
        gz_ = gzopen(path.c_str(), "rb");
        if (!gz_) return false;
        gzbuffer(gz_, 1u << 20);
        pos_ = end_ = 0;
        eof_ = bad_ = pending_ = false;
        format_ = 0;
        return true;
    }
    void close() {
        if (gz_) { gzclose(gz_); gz_ = nullptr; }
    }
    // The next record. With keep = false the record is skipped and seq/qual are left alone.
    // False at the end of the input, or at a record that is not FASTQ/FASTA (bad() says which).
    bool next(std::string& seq, std::string& qual, bool keep) {
        if (format_ == 2) return nextFasta(seq, qual, keep);
        do {
            if (!line(&header_)) return false;
        } while (header_.empty());
        if (format_ == 0) {
            format_ = header_[0] == '>' ? 2 : 1;
            if (format_ == 2) { ahead_ = header_; pending_ = true; return nextFasta(seq, qual, keep); }
        }
        if (header_[0] != '@') { bad_ = true; return false; }
        if (!line(keep ? &seq : nullptr) || !line(nullptr) || !line(keep ? &qual : nullptr)) { bad_ = true; return false; }
        return true;
    }
    bool bad() const { return bad_; }
    // The header line of the record next() returned last, with its '@' or '>'.
    const std::string& header() const { return header_; }
    long long compressedOffset() const { return gz_ ? static_cast<long long>(gzoffset(gz_)) : 0; }

private:
    bool nextFasta(std::string& seq, std::string& qual, bool keep) {
        if (pending_) {
            header_.swap(ahead_);   // the header the previous record's read ran into
        } else {
            do {
                if (!line(&header_)) return false;
            } while (header_.empty());
            if (header_[0] != '>') { bad_ = true; return false; }
        }
        pending_ = false;
        if (keep) { seq.clear(); qual.clear(); }
        while (line(&tmp_)) {
            if (!tmp_.empty() && tmp_[0] == '>') { ahead_ = tmp_; pending_ = true; break; }
            if (keep) seq += tmp_;
        }
        return true;
    }
    // One line without its line break, into *out or skipped. False at the end with nothing read.
    bool line(std::string* out) {
        if (out) out->clear();
        bool any = false;
        for (;;) {
            if (pos_ == end_) {
                if (eof_) return any;
                const int got = gzread(gz_, buf_.data(), static_cast<unsigned>(buf_.size()));
                if (got <= 0) { eof_ = true; return any; }
                pos_ = 0;
                end_ = static_cast<std::size_t>(got);
            }
            const char* b = buf_.data() + pos_;
            const char* nl = static_cast<const char*>(std::memchr(b, '\n', end_ - pos_));
            const std::size_t n = nl ? static_cast<std::size_t>(nl - b) : end_ - pos_;
            if (out) out->append(b, n);
            any = true;
            pos_ += n + (nl ? 1 : 0);
            if (nl) {
                if (out && !out->empty() && out->back() == '\r') out->pop_back();
                return true;
            }
        }
    }

    gzFile gz_ = nullptr;
    std::vector<char> buf_;
    std::size_t pos_ = 0, end_ = 0;
    bool eof_ = false, bad_ = false, pending_ = false;
    int format_ = 0;   // 0 not yet known, 1 FASTQ, 2 FASTA
    std::string header_, ahead_, tmp_;
};

// Bases in a read file, from its first records and the share of the file they took.
struct FileEstimate {
    double bases = 0;
    uint32_t maxLen = 0;
    bool readable = false;
};

FileEstimate estimateFile(const std::string& path) {
    FileEstimate e;
    RecordReader rd;
    if (!rd.open(path)) return e;
    e.readable = true;
    constexpr std::size_t kProbe = 200000;
    std::string seq, qual;
    std::size_t n = 0;
    double bases = 0;
    bool ended = false;
    while (n < kProbe) {
        if (!rd.next(seq, qual, true)) { ended = true; break; }
        ++n;
        bases += static_cast<double>(seq.size());
        e.maxLen = std::max<uint32_t>(e.maxLen, static_cast<uint32_t>(seq.size()));
    }
    e.bases = bases;
    if (!ended) {
        struct stat sb;
        const long long off = rd.compressedOffset();
        if (::stat(path.c_str(), &sb) == 0 && S_ISREG(sb.st_mode) && off > 0 && sb.st_size > off) {
            e.bases = bases * static_cast<double>(sb.st_size) / static_cast<double>(off);
        }
    }
    return e;
}

struct FeedStats {
    uint64_t fragmentsSeen = 0, fragmentsFed = 0, readsFed = 0, basesFed = 0;
    bool pairedAny = false;
    std::string error;
};

class PipeWriter {
public:
    explicit PipeWriter(int fd) : fd_(fd) { buf_.reserve(kFlush + (1u << 16)); }
    bool broken() const { return broken_; }
    void record(uint64_t id, const std::string& seq, const std::string& qual) {
        if (broken_) return;
        char name[32];
        const int n = std::snprintf(name, sizeof name, "@%llu\n", static_cast<unsigned long long>(id));
        buf_.append(name, static_cast<std::size_t>(n));
        if (seq.empty()) {
            buf_ += "N\n+\n!\n";   // an empty read keeps its place beside its mate
        } else {
            buf_ += seq;
            buf_ += "\n+\n";
            if (qual.size() == seq.size()) buf_ += qual;
            else buf_.append(seq.size(), 'I');   // FASTA input: no qualities to filter on
            buf_ += '\n';
        }
        if (buf_.size() >= kFlush) flush();
    }
    void flush() {
        std::size_t done = 0;
        while (!broken_ && done < buf_.size()) {
            const ssize_t w = ::write(fd_, buf_.data() + done, buf_.size() - done);
            if (w < 0) {
                if (errno == EINTR) continue;
                broken_ = true;   // EPIPE: the mapper is gone
                break;
            }
            done += static_cast<std::size_t>(w);
        }
        buf_.clear();
    }

private:
    static constexpr std::size_t kFlush = 1u << 20;
    int fd_;
    std::string buf_;
    bool broken_ = false;
};

// Writes a sample of the read pairs to `fd` as interleaved FASTQ, mates adjacent and named
// alike. Every pair of every library is visited and a pair is taken whenever the running sum of
// `fraction` crosses an integer, so the sample is spread evenly over the whole of each file and
// is never its head.
void feedLibraries(const std::vector<Library>& libs, double fraction, int fd, FeedStats& st) {
    PipeWriter out(fd);
    double acc = 0.5;
    uint64_t id = 0;
    std::string s1, q1, s2, q2;
    for (const Library& lib : libs) {
        if (out.broken()) break;
        if (lib.r1.empty()) continue;
        RecordReader a, b;
        if (!a.open(lib.r1)) { st.error = "cannot read " + lib.r1; break; }
        const bool twoFiles = !lib.r2.empty();
        const bool paired = twoFiles || lib.interleaved;
        if (twoFiles && !b.open(lib.r2)) { st.error = "cannot read " + lib.r2; break; }
        if (paired) st.pairedAny = true;
        RecordReader& second = twoFiles ? b : a;
        for (;;) {
            acc += fraction;
            const bool take = acc >= 1.0;
            if (take) acc -= 1.0;
            if (!a.next(s1, q1, take)) break;
            if (paired && !second.next(s2, q2, take)) break;
            ++st.fragmentsSeen;
            if (!take) continue;
            ++id;
            out.record(id, s1, q1);
            st.basesFed += s1.size();
            ++st.readsFed;
            if (paired) {
                out.record(id, s2, q2);
                st.basesFed += s2.size();
                ++st.readsFed;
            }
            ++st.fragmentsFed;
            if (out.broken()) break;
        }
        if (a.bad() || (twoFiles && b.bad())) { st.error = "a read file is neither FASTQ nor FASTA: " + lib.r1; break; }
    }
    out.flush();
}

// -------------------------------------------------------------- layer R: the SAM accumulator

struct Col {
    uint16_t n[4] = {0, 0, 0, 0};
    uint16_t del = 0;
    uint16_t ins = 0;   // reads with an insertion after this base
};
inline void bump(uint16_t& x) {
    if (x != 0xFFFF) ++x;
}

using Interval = std::pair<uint32_t, uint32_t>;   // [first, second)

struct ContigAcc {
    std::vector<int32_t> depth;          // difference array while streaming, depth after finish()
    std::vector<Col> col;                // pileup, MAPQ and base quality filtered
    std::vector<uint16_t> clipL, clipR;  // clip points: alignments that start / end here, clipped
    // For the linkage-break scan (layer L): every primary alignment whatever its MAPQ (the reads
    // of the second copy of a collapsed repeat map with a low one), bases of quality >= the
    // pileup bar, and the clips of at least linkClipLength bases.
    std::vector<std::array<uint16_t, 4>> raw;
    std::vector<uint16_t> clipL20, clipR20;
    std::vector<Interval> aln;           // every alignment (primary and supplementary)
    std::vector<Interval> frag;          // proper pairs, outer coordinates
    std::vector<std::pair<uint32_t, uint32_t>> byL, byR;   // (window edge, junction index), sorted
    uint64_t reads = 0, paired = 0, proper = 0, mateElsewhere = 0;
};

enum : uint8_t { kNone = 0, kOurs = 1, kAlt = 2 };

class ReadAudit {
public:
    static constexpr std::size_t kLenCap = 4096;    // read-length histogram
    static constexpr std::size_t kFragCap = 8192;   // fragment-length histogram

    ReadAudit(const std::vector<std::string>& names, const std::vector<std::string>& seqs,
              std::vector<Junction>& junctions, const std::vector<JunctionAux>& aux, const Thresholds& thr, int anchor)
        : seqs_(seqs), junctions_(junctions), thr_(thr), anchor_(anchor), acc_(seqs.size()),
          lenHist_(kLenCap + 1, 0), fragHist_(kFragCap + 1, 0) {
        for (std::size_t i = 0; i < names.size(); ++i) {
            index_.emplace(firstWord(names[i]), i);
            index_.emplace(names[i], i);
        }
        for (std::size_t i = 0; i < seqs.size(); ++i) {
            const std::size_t n = seqs[i].size();
            acc_[i].depth.assign(n + 1, 0);
            acc_[i].col.assign(n, Col());
            acc_[i].clipL.assign(n + 1, 0);
            acc_[i].clipR.assign(n + 1, 0);
            if (thr.linkMinLength > 0 && n >= static_cast<std::size_t>(thr.linkMinLength)) {
                acc_[i].raw.assign(n, std::array<uint16_t, 4>{{0, 0, 0, 0}});
                acc_[i].clipL20.assign(n + 1, 0);
                acc_[i].clipR20.assign(n + 1, 0);
            }
        }
        anchorL_.resize(junctions.size());
        anchorR_.resize(junctions.size());
        for (std::size_t j = 0; j < junctions.size(); ++j) {
            const Junction& J = junctions[j];
            const std::size_t len = seqs[J.contig].size();
            // The anchor stays inside the neighbouring unitig (and inside the contig).
            std::size_t capL = J.start, capR = len - J.end;
            if (j < aux.size() && aux[j].capLeft > 0) capL = std::min(capL, aux[j].capLeft);
            if (j < aux.size() && aux[j].capRight > 0) capR = std::min(capR, aux[j].capRight);
            anchorL_[j] = static_cast<uint32_t>(std::min<std::size_t>(static_cast<std::size_t>(anchor), capL));
            anchorR_[j] = static_cast<uint32_t>(std::min<std::size_t>(static_cast<std::size_t>(anchor), capR));
            acc_[J.contig].byL.emplace_back(static_cast<uint32_t>(J.start), static_cast<uint32_t>(j));
            acc_[J.contig].byR.emplace_back(static_cast<uint32_t>(J.end), static_cast<uint32_t>(j));
        }
        for (ContigAcc& a : acc_) {
            ::steady::sort(a.byL.begin(), a.byL.end());
            ::steady::sort(a.byR.begin(), a.byR.end());
        }
    }

    // One line of the mapper's output (modified in place).
    void addLine(char* line) {
        SamRecord r;
        const SamLineKind kind = parseSamLine(line, r);
        if (kind == SamLineKind::Header) return;
        if (kind == SamLineKind::Malformed) { ++malformed; return; }
        add(r);
    }

    void add(const SamRecord& r) {
        ++records;
        if (r.flag & 0x100) return;   // a secondary alignment is a second opinion, not a read
        const bool supplementary = (r.flag & 0x800) != 0;
        if (groupName_ != r.qname) {
            flushGroup();
            groupName_ = r.qname;
        }
        const bool unmapped = (r.flag & 0x4) != 0;
        if (!supplementary) {
            ++reads;
            if (r.flag & 0x1) ++paired;
            if (!unmapped) {
                ++mapped;
                if (r.flag & 0x2) ++proper;
            }
        }
        if (unmapped) return;

        // The contig, by name. Consecutive records usually name the same one.
        if (lastName_ != r.rname || lastIndex_ == kNoContig) {
            const auto it = index_.find(r.rname);
            lastName_ = r.rname;
            lastIndex_ = it == index_.end() ? kNoContig : it->second;
        }
        if (lastIndex_ == kNoContig) { ++unknownReference; return; }
        const std::size_t ci = lastIndex_;
        const std::string& ref = seqs_[ci];
        ContigAcc& A = acc_[ci];

        // Validate before walking: the checks that make every seq[qpos] and ref[rpos] below in
        // bounds (the same guard mapPolish uses, plus the reference length).
        if (r.pos < 1 || !samCigarConsistent(r.cigar, r.seqLen)) { ++malformed; return; }
        uint64_t refLen = 0;
        uint32_t leftClip = 0, rightClip = 0;
        {
            bool aligned = false;
            for (const char* c = r.cigar; *c;) {
                uint64_t len = 0;
                while (*c >= '0' && *c <= '9') len = len * 10 + static_cast<uint64_t>(*c++ - '0');
                const char op = *c++;
                if (op == 'M' || op == '=' || op == 'X' || op == 'D' || op == 'N') { refLen += len; aligned = true; }
                else if (op == 'I') aligned = true;
                else if (op == 'S' || op == 'H') (aligned ? rightClip : leftClip) += static_cast<uint32_t>(len);
            }
        }
        const uint64_t as64 = static_cast<uint64_t>(r.pos - 1);
        if (refLen == 0 || as64 + refLen > ref.size()) { ++malformed; return; }
        const uint32_t as = static_cast<uint32_t>(as64), ae = static_cast<uint32_t>(as64 + refLen);

        const bool primary = !supplementary;
        const bool pile = primary && r.mapq >= thr_.pileupMinMapq;
        const bool rawPile = primary && !A.raw.empty();
        const bool haveQual = !(r.qual[0] == '*' && r.qual[1] == '\0') && std::strlen(r.qual) == r.seqLen;
        const int minQ = thr_.pileupMinBaseQ;

        // One walk: mismatches against the contig (for the junction test) and the pileup.
        mismatches_.clear();
        std::size_t rpos = as, qpos = 0;
        for (const char* c = r.cigar; *c;) {
            uint64_t len = 0;
            while (*c >= '0' && *c <= '9') len = len * 10 + static_cast<uint64_t>(*c++ - '0');
            const char op = *c++;
            switch (op) {
                case 'M': case '=': case 'X':
                    for (uint64_t i = 0; i < len; ++i, ++rpos, ++qpos) {
                        const int b = codeOf(r.seq[qpos]);
                        const int q = haveQual ? r.qual[qpos] - 33 : 40;
                        if (b != codeOf(ref[rpos]) && codeOf(ref[rpos]) < 4) {   // a masked letter contradicts no read
                            mismatches_.emplace_back(static_cast<uint32_t>(rpos), static_cast<uint8_t>(std::max(0, std::min(q, 93))));
                        }
                        if (pile && b < 4 && q >= minQ) bump(A.col[rpos].n[b]);
                        if (rawPile && b < 4 && q >= minQ) bump(A.raw[rpos][static_cast<std::size_t>(b)]);
                    }
                    break;
                case 'D': case 'N':
                    for (uint64_t i = 0; i < len; ++i, ++rpos) {
                        mismatches_.emplace_back(static_cast<uint32_t>(rpos), kIndelQual);
                        if (pile) bump(A.col[rpos].del);
                    }
                    break;
                case 'I':
                    if (rpos > as) {
                        mismatches_.emplace_back(static_cast<uint32_t>(rpos - 1), kIndelQual);
                        if (pile) bump(A.col[rpos - 1].ins);
                    }
                    if (rpos < ref.size()) mismatches_.emplace_back(static_cast<uint32_t>(rpos), kIndelQual);
                    qpos += static_cast<std::size_t>(len);
                    break;
                case 'S': qpos += static_cast<std::size_t>(len); break;
                default: break;   // H, P
            }
        }

        if (primary) {
            ++A.depth[as];
            --A.depth[ae];
            ++A.reads;
            alignedBases += refLen;
            ++lenHist_[std::min<std::size_t>(refLen, kLenCap)];
            maxAligned = std::max<std::size_t>(maxAligned, refLen);
            if (r.flag & 0x1) {
                ++A.paired;
                if (r.flag & 0x2) ++A.proper;
                const bool mateMapped = (r.flag & 0x8) == 0;
                const bool sameRef = r.rnext[0] == '=' || std::strcmp(r.rnext, r.rname) == 0;
                if (mateMapped && !sameRef) ++A.mateElsewhere;
                if ((r.flag & 0x2) && sameRef && r.tlen > 0 && as64 + static_cast<uint64_t>(r.tlen) <= ref.size()) {
                    A.frag.emplace_back(as, static_cast<uint32_t>(as64 + static_cast<uint64_t>(r.tlen)));
                    ++fragHist_[std::min<std::size_t>(static_cast<std::size_t>(r.tlen), kFragCap)];
                    ++fragments;
                    maxFragment = std::max<std::size_t>(maxFragment, static_cast<std::size_t>(r.tlen));
                }
            }
        }
        A.aln.emplace_back(as, ae);
        maxAligned = std::max<std::size_t>(maxAligned, refLen);
        const uint32_t minClip = static_cast<uint32_t>(thr_.minClip);
        if (leftClip >= minClip) bump(A.clipL[as]);
        if (rightClip >= minClip) bump(A.clipR[ae]);
        if (!A.clipL20.empty()) {
            const uint32_t longClip = static_cast<uint32_t>(thr_.linkClipLength);
            if (leftClip >= longClip) bump(A.clipL20[as]);
            if (rightClip >= longClip) bump(A.clipR20[ae]);
        }

        if (!A.byL.empty()) junctionsOfRecord(A, as, ae, leftClip >= minClip, rightClip >= minClip);
    }

    // After the last line: the last fragment, depths, sorted intervals.
    void finish() {
        flushGroup();
        for (ContigAcc& a : acc_) {
            int32_t run = 0;
            for (std::size_t i = 0; i < a.depth.size(); ++i) {
                run += a.depth[i];
                a.depth[i] = run;
            }
            ::steady::sort(a.aln.begin(), a.aln.end());
            ::steady::sort(a.frag.begin(), a.frag.end());
        }
        // Expected spans per unit of depth: table[W] = sum over lengths l >= W of n(l) (l - W + 1).
        auto table = [](const std::vector<uint64_t>& hist) {
            std::vector<double> t(hist.size() + 1, 0.0);
            double count = 0;
            for (std::size_t w = hist.size(); w-- > 0;) {
                count += static_cast<double>(hist[w]);
                t[w] = t[w + 1] + count;
            }
            return t;
        };
        spanTable_ = table(lenHist_);
        fragTable_ = table(fragHist_);
    }

    // Reads (fragments) expected to cross a window of `width` bases at read depth `depth`.
    double expectedSpan(std::size_t width, double depth) const {
        if (alignedBases == 0 || width >= spanTable_.size()) return 0.0;
        return depth * spanTable_[width] / static_cast<double>(alignedBases);
    }
    double expectedPair(std::size_t width, double depth) const {
        if (alignedBases == 0 || width >= fragTable_.size()) return 0.0;
        return depth * fragTable_[width] / static_cast<double>(alignedBases);
    }
    // The widest window at which `depth` still gives `want` expected fragments.
    std::size_t pairReach(double depth, double want) const {
        std::size_t w = 0;
        while (w + 1 < fragTable_.size() && expectedPair(w + 1, depth) >= want) ++w;
        return w;
    }

    double meanDepth(std::size_t ci, long long lo, long long hi) const {
        const std::vector<int32_t>& d = acc_[ci].depth;
        const long long n = static_cast<long long>(seqs_[ci].size());
        lo = std::max<long long>(lo, 0);
        hi = std::min<long long>(hi, n);
        if (hi <= lo) return -1.0;
        double s = 0;
        for (long long i = lo; i < hi; ++i) s += d[static_cast<std::size_t>(i)];
        return s / static_cast<double>(hi - lo);
    }
    // Alignments (or proper-pair fragments) that cover [lo, hi).
    uint32_t covering(const std::vector<Interval>& v, uint32_t lo, uint32_t hi, std::size_t maxLen) const {
        const uint32_t from = lo > maxLen ? lo - static_cast<uint32_t>(maxLen) : 0;
        auto it = std::lower_bound(v.begin(), v.end(), Interval(from, 0));
        uint32_t n = 0;
        for (; it != v.end() && it->first <= lo; ++it) {
            if (it->second >= hi) ++n;
        }
        return n;
    }

    std::size_t insertMedian() const {
        uint64_t total = 0, acc = 0;
        for (uint64_t c : fragHist_) total += c;
        if (total == 0) return 0;
        for (std::size_t i = 0; i < fragHist_.size(); ++i) {
            acc += fragHist_[i];
            if (2 * acc >= total) return i;
        }
        return 0;
    }

    const ContigAcc& contig(std::size_t ci) const { return acc_[ci]; }
    const std::vector<ContigAcc>& all() const { return acc_; }
    uint32_t anchorL(std::size_t j) const { return anchorL_[j]; }
    uint32_t anchorR(std::size_t j) const { return anchorR_[j]; }
    int anchor() const { return anchor_; }

    uint64_t records = 0, reads = 0, mapped = 0, paired = 0, proper = 0, malformed = 0;
    uint64_t unknownReference = 0, alignedBases = 0, fragments = 0;
    std::size_t maxAligned = 0, maxFragment = 0;   // longest alignment and fragment seen

private:
    static constexpr std::size_t kNoContig = static_cast<std::size_t>(-1);

    struct Seen { uint32_t j; uint8_t left, right; };

    // Quality of the mismatch at `pos`, -1 when the read matches the contig there.
    int mismatchAt(uint32_t pos) const {
        for (const auto& m : mismatches_) {
            if (m.first == pos) return m.second;
            if (m.first > pos) break;
        }
        return -1;
    }
    int mismatchesIn(uint32_t lo, uint32_t hi) const {   // [lo, hi)
        int n = 0;
        for (const auto& m : mismatches_) {
            if (m.first >= hi) break;
            if (m.first >= lo) ++n;
        }
        return n;
    }

    // What this alignment says at the left edge of window j: the base before the window is the
    // one that tells the contig's entry from any other.
    uint8_t leftState(uint32_t j, uint32_t as, uint32_t ae, bool clippedLeft) const {
        const Junction& J = junctions_[j];
        const uint32_t L = static_cast<uint32_t>(J.start), R = static_cast<uint32_t>(J.end);
        const uint32_t cw = static_cast<uint32_t>(thr_.clipWindow);
        // A clip at the first base of the contig is a read that runs off it, not another way in.
        if (clippedLeft && as > 0 && as + cw >= L && as <= L + cw) return kAlt;
        const uint32_t a = anchorL_[j];
        const uint32_t inner = std::min<uint32_t>(static_cast<uint32_t>(anchor_), R - L);
        if (a == 0 || as + a > L || ae < L + inner) return kNone;
        const int q = mismatchAt(L - 1);
        if (q >= 0) return q >= thr_.pileupMinBaseQ ? kAlt : kNone;
        return mismatchesIn(L - a, L - 1) <= thr_.anchorMismatches ? kOurs : kNone;
    }
    uint8_t rightState(uint32_t j, uint32_t as, uint32_t ae, bool clippedRight) const {
        const Junction& J = junctions_[j];
        const uint32_t L = static_cast<uint32_t>(J.start), R = static_cast<uint32_t>(J.end);
        const uint32_t cw = static_cast<uint32_t>(thr_.clipWindow);
        if (clippedRight && ae < seqs_[J.contig].size() && ae + cw >= R && ae <= R + cw) return kAlt;
        const uint32_t a = anchorR_[j];
        const uint32_t inner = std::min<uint32_t>(static_cast<uint32_t>(anchor_), R - L);
        if (a == 0 || ae < R + a || as + inner > R) return kNone;
        const int q = mismatchAt(R);
        if (q >= 0) return q >= thr_.pileupMinBaseQ ? kAlt : kNone;
        return mismatchesIn(R + 1, R + a) <= thr_.anchorMismatches ? kOurs : kNone;
    }

    void note(std::vector<Seen>& v, uint32_t j, uint8_t left, uint8_t right) {
        for (Seen& s : v) {
            if (s.j == j) { s.left |= left; s.right |= right; return; }
        }
        v.push_back({j, left, right});
    }

    void junctionsOfRecord(const ContigAcc& A, uint32_t as, uint32_t ae, bool clippedLeft, bool clippedRight) {
        const uint32_t cw = static_cast<uint32_t>(thr_.clipWindow);
        record_.clear();
        // Left edges within [as - cw, ae).
        {
            const uint32_t lo = as > cw ? as - cw : 0;
            auto it = std::lower_bound(A.byL.begin(), A.byL.end(), std::make_pair(lo, static_cast<uint32_t>(0)));
            for (; it != A.byL.end() && it->first < ae; ++it) {
                const uint8_t s = leftState(it->second, as, ae, clippedLeft);
                if (s != kNone) note(record_, it->second, s, kNone);
            }
        }
        // Right edges within (as, ae + cw].
        {
            auto it = std::upper_bound(A.byR.begin(), A.byR.end(), std::make_pair(as, static_cast<uint32_t>(-1)));
            for (; it != A.byR.end() && it->first <= ae + cw; ++it) {
                const uint8_t s = rightState(it->second, as, ae, clippedRight);
                if (s != kNone) note(record_, it->second, kNone, s);
            }
        }
        for (const Seen& s : record_) {
            Junction& J = junctions_[s.j];
            if (s.left == kOurs && s.right == kOurs) ++J.span;
            if (s.left == kAlt) ++J.clipLeft;
            if (s.right == kAlt) ++J.clipRight;
            note(group_, s.j, s.left, s.right);
        }
    }

    // The reads of one fragment have all been seen: what the molecule says at each window.
    void flushGroup() {
        for (const Seen& s : group_) {
            const bool lo = (s.left & kOurs) != 0, la = (s.left & kAlt) != 0;
            const bool ro = (s.right & kOurs) != 0, ra = (s.right & kAlt) != 0;
            if ((lo && la) || (ro && ra)) continue;   // the two mates disagree: no statement
            Junction& J = junctions_[s.j];
            if (lo && ro) ++J.pairSpan;
            else if (lo && ra) ++J.pa;
            else if (la && ro) ++J.ap;
            else if (la && ra) ++J.aa;
        }
        group_.clear();
    }

    const std::vector<std::string>& seqs_;
    std::vector<Junction>& junctions_;
    const Thresholds& thr_;
    int anchor_;
    std::vector<ContigAcc> acc_;
    std::unordered_map<std::string, std::size_t> index_;
    std::vector<uint32_t> anchorL_, anchorR_;
    std::vector<uint64_t> lenHist_, fragHist_;
    std::vector<double> spanTable_, fragTable_;
    std::string groupName_, lastName_;
    std::size_t lastIndex_ = kNoContig;
    // An indel is recorded with this base quality (the maximum), so that an indel at the distinguishing base reads as ALT.
    static constexpr uint8_t kIndelQual = 93;
    std::vector<std::pair<uint32_t, uint8_t>> mismatches_;
    std::vector<Seen> record_, group_;
};

// ------------------------------------------------------------ layer L: the linkage-break scan
//
// A collapsed repeat or a wrong pairing across a core leaves one footprint in the reads that no
// count at the junction shows (misassembly_patterns.md 1.4, 4 and 11 R6): the sequence is a
// mixture of two copies, and no molecule carries the contig's combination of alleles at two
// neighbouring copy-distinguishing sites while molecules carrying each switched combination
// are plentiful. The scan follows its prototype scripts:
//
//   1. candidate sites: depth >= 20 and a second base carried by >= 5 reads and >= 20%. Sites
//      closer than 650 bp form a stretch; a stretch with >= 2 sites is walked.
//   2. phasing sites of a stretch (and 300 bp beyond it): variant sites (other base in >= 15%
//      of >= 15 reads, >= 4 of them; thinned to 8 bp apart) and clip piles (>= 5 reads clipped
//      by >= 20 bases within 3 bp of one point; a read is R at it when aligned 15 bp across it,
//      A when clipped at it).
//   3. each read pair (template) is R or A at each site. For a site and each of the next 10
//      sites within 650 bp: RR, RA, AR, AA over templates informative at both.
//   4. chain: from each site to the nearest following one with >= 8 informative templates;
//      BREAK = RR <= max(1, 0.12 (RA + AR)) with RA + AR >= 6. A strict BREAK has RA >= 5 and AR >= 5.
//   5. parity: an odd number of strict BREAK steps in a stretch means the two sides of the
//      stretch belong to different copies, a structural misjoin (REFUTED); an even number is a
//      mosaic whose ends agree (reported as ALT).
// It needs a second pass over the same read sample, because the sites are known only after the
// first pass has piled the reads up.

struct LinkSite {
    uint32_t pos = 0;     // 0-based; a clip pile: the aligned end (R) or start (L) it is at
    char kind = 'v';      // v variant, R clipped on the right end at pos, L clipped on the left end at pos
    uint8_t refBase = 4, altBase = 4;
    uint32_t stretch = 0;
};

struct LinkStretch {
    std::size_t contig = 0;
    uint32_t first = 0, count = 0;   // sites [first, first + count) in LinkScan's list
};

struct LinkBreak {
    std::size_t contig = 0;
    uint32_t posFrom = 0, posTo = 0;   // 0-based sites
    uint32_t rr = 0, ra = 0, ar = 0, aa = 0;
    std::size_t stretchBreaks = 0;     // strict BREAK steps in the stretch
    bool odd = false;
    uint32_t stretchFrom = 0, stretchTo = 0;
    // v1.8 evaluation-4: what the parity of the stretch rests on
    uint32_t unmeasured = 0;           // steps of the stretch with no informative pairs (or gated): a hidden break could be there
    bool linkedAcross = false;         // a site pair straddling this step is linked (RR >= 3, RA + AR <= 0.3 RR)
    uint32_t contigLength = 0;
};

// One step of a chain walk, for evaluation.linkage.tsv.
struct LinkStep {
    std::size_t contig = 0;
    uint32_t stretchFrom = 0, stretchTo = 0;
    uint32_t posFrom = 0, posTo = 0;
    char kindFrom = 'v', kindTo = 'v';
    uint32_t rr = 0, ra = 0, ar = 0, aa = 0;
    const char* status = "ok";         // ok | break | strict | unmeasured | gated
};

class LinkScan {
public:
    LinkScan(const std::vector<std::string>& names, const std::vector<std::string>& seqs, const Thresholds& t)
        : seqs_(seqs), t_(t), perContig_(seqs.size()) {
        for (std::size_t i = 0; i < names.size(); ++i) {
            index_.emplace(firstWord(names[i]), i);
            index_.emplace(names[i], i);
        }
    }

    // Stage 1, on the finished first pass. Returns the number of stretches to walk.
    std::size_t plan(const std::vector<ContigAcc>& acc) {
        for (std::size_t ci = 0; ci < seqs_.size(); ++ci) {
            const ContigAcc& A = acc[ci];
            const std::string& s = seqs_[ci];
            const std::size_t len = s.size();
            if (A.raw.empty() || len < static_cast<std::size_t>(t_.linkMinLength)) continue;
            std::vector<std::pair<uint32_t, uint32_t>> groups;   // first and last candidate position
            std::vector<uint32_t> counts;
            for (std::size_t x = 0; x < len; ++x) {
                const auto& c = A.raw[x];
                uint32_t d = 0, m1 = 0, m2 = 0;
                for (uint16_t v : c) {
                    d += v;
                    if (v > m1) { m2 = m1; m1 = v; } else if (v > m2) m2 = v;
                }
                if (d < static_cast<uint32_t>(t_.linkSiteMinDepth) || m2 < static_cast<uint32_t>(t_.linkSiteMinAlt) ||
                    static_cast<double>(m2) < t_.linkSiteFraction * d) continue;
                if (!groups.empty() && x - groups.back().second <= static_cast<std::size_t>(t_.linkGroupGap)) {
                    groups.back().second = static_cast<uint32_t>(x);
                    ++counts.back();
                } else {
                    groups.emplace_back(static_cast<uint32_t>(x), static_cast<uint32_t>(x));
                    counts.push_back(1);
                }
            }
            for (std::size_t g = 0; g < groups.size(); ++g) {
                if (counts[g] < 2) continue;
                const long lo = std::max<long>(0, static_cast<long>(groups[g].first) - 300);
                const long hi = std::min<long>(static_cast<long>(len), static_cast<long>(groups[g].second) + 1 + 300);
                std::vector<LinkSite> sites = phasingSites(A, s, static_cast<uint32_t>(lo), static_cast<uint32_t>(hi));
                if (sites.size() < 2) continue;
                LinkStretch st;
                st.contig = ci;
                st.first = static_cast<uint32_t>(sites_.size());
                st.count = static_cast<uint32_t>(sites.size());
                for (LinkSite& x : sites) {
                    x.stretch = static_cast<uint32_t>(stretches_.size());
                    sites_.push_back(x);
                }
                perContig_[ci].push_back(static_cast<uint32_t>(stretches_.size()));
                stretches_.push_back(st);
            }
        }
        cover_.assign(sites_.size(), 0);
        contigBases_.assign(seqs_.size(), 0);
        table_.assign(sites_.size() * static_cast<std::size_t>(std::max(1, t_.linkNeighbours)),
                      std::array<uint32_t, 4>{{0, 0, 0, 0}});
        return stretches_.size();
    }

    // Stage 2: one line of the second pass.
    void addLine(char* line) {
        SamRecord r;
        const SamLineKind kind = parseSamLine(line, r);
        if (kind != SamLineKind::Record) return;
        if (r.flag & 0x100) return;
        if (groupName_ != r.qname) {
            flushGroup();
            groupName_ = r.qname;
        }
        if (r.flag & 0x4) return;
        if (lastName_ != r.rname || lastIndex_ == kNone) {
            const auto it = index_.find(r.rname);
            lastName_ = r.rname;
            lastIndex_ = it == index_.end() ? kNone : it->second;
        }
        if (lastIndex_ == kNone || perContig_[lastIndex_].empty()) return;
        const std::size_t ci = lastIndex_;
        const std::string& ref = seqs_[ci];
        if (r.pos < 1 || !samCigarConsistent(r.cigar, r.seqLen)) return;
        uint64_t refLen = 0;
        uint32_t leftClip = 0, rightClip = 0;
        bool aligned = false;
        for (const char* c = r.cigar; *c;) {
            uint64_t len = 0;
            while (*c >= '0' && *c <= '9') len = len * 10 + static_cast<uint64_t>(*c++ - '0');
            const char op = *c++;
            if (op == 'M' || op == '=' || op == 'X' || op == 'D' || op == 'N') { refLen += len; aligned = true; }
            else if (op == 'I') aligned = true;
            else if (op == 'S' || op == 'H') (aligned ? rightClip : leftClip) += static_cast<uint32_t>(len);
        }
        const uint64_t as64 = static_cast<uint64_t>(r.pos - 1);
        if (refLen == 0 || as64 + refLen > ref.size()) return;
        const uint32_t as = static_cast<uint32_t>(as64), ae = static_cast<uint32_t>(as64 + refLen);
        contigBases_[ci] += refLen;
        const uint32_t longClip = static_cast<uint32_t>(t_.linkClipLength);
        const bool haveQual = !(r.qual[0] == '*' && r.qual[1] == '\0') && std::strlen(r.qual) == r.seqLen;

        for (uint32_t sid : perContig_[ci]) {
            const LinkStretch& st = stretches_[sid];
            const auto b = sites_.begin() + st.first, e = sites_.begin() + st.first + st.count;
            if ((e - 1)->pos + 3 < as || b->pos > ae + 3) continue;
            // depth at each site, from every alignment: multi-copy sequence shows as excess depth
            for (auto cv = std::lower_bound(b, e, as, [](const LinkSite& a, uint32_t v) { return a.pos < v; });
                 cv != e && cv->pos < ae; ++cv)
                ++cover_[static_cast<std::size_t>(cv - sites_.begin())];
            // a read that maps ambiguously (another copy of the element) says nothing about phase here
            if (r.mapq < t_.linkMinMapq) continue;
            // clip piles
            for (auto it = std::lower_bound(b, e, as > 3 ? as - 3 : 0u, [](const LinkSite& a, uint32_t v) { return a.pos < v; });
                 it != e && it->pos <= ae + 3; ++it) {
                if (it->kind == 'v') continue;
                char al = 0;
                const long x = it->pos;
                const bool across = static_cast<long>(as) <= x - 15 && static_cast<long>(ae) >= x + 15;
                if (it->kind == 'R') {
                    if (rightClip >= longClip && std::labs(static_cast<long>(ae) - x) <= 3) al = 'A';
                    else if (across) al = 'R';
                } else {
                    if (leftClip >= longClip && std::labs(static_cast<long>(as) - x) <= 3) al = 'A';
                    else if (across) al = 'R';
                }
                if (al) note(static_cast<uint32_t>(it - sites_.begin()), al);
            }
            // variant sites: one walk of the CIGAR
            std::size_t rpos = as, qpos = 0;
            auto vit = std::lower_bound(b, e, as, [](const LinkSite& a, uint32_t v) { return a.pos < v; });
            for (const char* c = r.cigar; *c && vit != e;) {
                uint64_t len = 0;
                while (*c >= '0' && *c <= '9') len = len * 10 + static_cast<uint64_t>(*c++ - '0');
                const char op = *c++;
                if (op == 'M' || op == '=' || op == 'X') {
                    while (vit != e && vit->pos < rpos + len) {
                        if (vit->kind == 'v' && vit->pos >= rpos) {
                            const std::size_t q = qpos + (vit->pos - rpos);
                            const int base = codeOf(r.seq[q]);
                            const int bq = haveQual ? r.qual[q] - 33 : 40;
                            if (bq >= t_.pileupMinBaseQ) {
                                if (base == vit->refBase) note(static_cast<uint32_t>(vit - sites_.begin()), 'R');
                                else if (base == vit->altBase) note(static_cast<uint32_t>(vit - sites_.begin()), 'A');
                            }
                        }
                        ++vit;
                    }
                    rpos += len;
                    qpos += len;
                } else if (op == 'D' || op == 'N') {
                    rpos += len;
                    while (vit != e && vit->pos < rpos) ++vit;
                } else if (op == 'I' || op == 'S') {
                    qpos += len;
                }
            }
        }
    }

    void finish() { flushGroup(); }

    std::size_t sites() const { return sites_.size(); }
    // Steps of the walks that were not scored (no informative pairs, or gated): parity is not measured there.
    std::size_t unmeasuredSteps() const { return unmeasured_; }

    // v1.8 evaluation-5: every pair of sites of a stretch that is not a chain step (a site or more between them),
    // with at least linkMinInformative templates informative at both: status direct_break (the strict BREAK
    // predicate), direct_linked (RR >= 3 and RA + AR <= 0.3 RR) or direct_mixed. The chain walk goes by the
    // nearest informative site, and a clip pile between two allele sites (as in E. coli library 2, NODE_140) can hide their break.
    std::vector<LinkStep> directPairs() const {
        std::vector<LinkStep> out;
        const std::size_t neigh = static_cast<std::size_t>(std::max(1, t_.linkNeighbours));
        for (const LinkStretch& st : stretches_) {
            const uint32_t end = st.first + st.count;
            for (uint32_t a = st.first; a + 2 < end; ++a) {
                for (uint32_t c = a + 2; c < end && c - a <= neigh; ++c) {
                    if (sites_[c].pos - sites_[a].pos > static_cast<uint32_t>(t_.linkGroupGap)) break;
                    const auto& o = table_[static_cast<std::size_t>(a) * neigh + (c - a - 1)];
                    if (static_cast<double>(o[0]) + o[1] + o[2] + o[3] < t_.linkMinInformative) continue;
                    const double rr = o[0], ra = o[1], ar = o[2];
                    const bool brk = rr <= std::max(1.0, t_.linkBreakRatio * (ra + ar)) && ra + ar >= t_.linkBreakMin && ra >= 1 && ar >= 1;
                    const bool strict = brk && ra >= t_.linkStrictMin && ar >= t_.linkStrictMin;
                    const bool linked = rr >= t_.r10LinkedRR && ra + ar <= t_.r10LinkedRatio * rr;
                    out.push_back({st.contig, sites_[st.first].pos, sites_[end - 1].pos, sites_[a].pos, sites_[c].pos, sites_[a].kind, sites_[c].kind,
                                   o[0], o[1], o[2], o[3], strict ? "direct_break" : (linked ? "direct_linked" : "direct_mixed")});
                }
            }
        }
        return out;
    }

    // The strict BREAK steps of every stretch, with the parity of the stretch.
    std::vector<LinkBreak> breaks(std::vector<LinkStep>* stepsOut = nullptr) const {
        std::vector<LinkBreak> out;
        const std::size_t neigh = static_cast<std::size_t>(std::max(1, t_.linkNeighbours));
        for (const LinkStretch& st : stretches_) {
            std::vector<LinkBreak> mine;
            bool anyStrict = false;
            std::size_t weakBreaks = 0;   // break steps below the strict floors: they count for parity, they are not reported
            uint32_t stretchUnmeasured = 0;
            uint32_t i = st.first;
            const uint32_t end = st.first + st.count;
            while (i + 1 < end) {
                int nxt = -1;
                const uint32_t jmax = std::min<uint32_t>(end - 1, i + static_cast<uint32_t>(neigh));
                for (uint32_t j = i + 1; j <= jmax; ++j) {
                    if (sites_[j].pos - sites_[i].pos > static_cast<uint32_t>(t_.linkGroupGap)) continue;
                    const auto& o = table_[static_cast<std::size_t>(i) * neigh + (j - i - 1)];
                    if (static_cast<double>(o[0]) + o[1] + o[2] + o[3] >= t_.linkMinInformative) { nxt = static_cast<int>(j); break; }
                }
                if (nxt < 0) {
                    if (stepsOut) stepsOut->push_back({st.contig, sites_[st.first].pos, sites_[end - 1].pos, sites_[i].pos, sites_[i + 1].pos,
                                                       sites_[i].kind, sites_[i + 1].kind, 0, 0, 0, 0, "unmeasured"});
                    ++i; ++unmeasured_; ++stretchUnmeasured; continue;
                }
                const auto& o = table_[static_cast<std::size_t>(i) * neigh + (static_cast<uint32_t>(nxt) - i - 1)];
                const double rr = o[0], ra = o[1], ar = o[2];
                // multi-copy sequence (depth well above the contig's single-copy depth): reads of
                // the other copies are placed here at random, so no phase call is made
                const double meanDepth = seqs_[st.contig].empty() ? 0.0
                    : static_cast<double>(contigBases_[st.contig]) / static_cast<double>(seqs_[st.contig].size());
                if (t_.linkMaxDepthRatio > 0 && meanDepth > 0 &&
                    std::max(cover_[i], cover_[static_cast<uint32_t>(nxt)]) > t_.linkMaxDepthRatio * meanDepth) {
                    if (stepsOut) stepsOut->push_back({st.contig, sites_[st.first].pos, sites_[end - 1].pos, sites_[i].pos, sites_[static_cast<uint32_t>(nxt)].pos,
                                                       sites_[i].kind, sites_[static_cast<uint32_t>(nxt)].kind, o[0], o[1], o[2], o[3], "gated"});
                    i = static_cast<uint32_t>(nxt);
                    ++unmeasured_;   // gated: the step is not scored
                    ++stretchUnmeasured;
                    continue;
                }
                // Parity is counted over every break step, strict or not: a two-break mosaic whose weaker
                // break falls under the (sample-scaled) floor in one sample would else read as odd.
                const bool breakStep = rr <= std::max(1.0, t_.linkBreakRatio * (ra + ar)) && ra + ar >= t_.linkBreakMin &&
                                       ra >= 1 && ar >= 1;
                if (breakStep && !(ra >= t_.linkStrictMin && ar >= t_.linkStrictMin)) ++weakBreaks;
                if (stepsOut) stepsOut->push_back({st.contig, sites_[st.first].pos, sites_[end - 1].pos, sites_[i].pos, sites_[static_cast<uint32_t>(nxt)].pos,
                                                   sites_[i].kind, sites_[static_cast<uint32_t>(nxt)].kind, o[0], o[1], o[2], o[3],
                                                   !breakStep ? "ok" : (ra >= t_.linkStrictMin && ar >= t_.linkStrictMin ? "strict" : "break")});
                if (breakStep && ra >= t_.linkStrictMin && ar >= t_.linkStrictMin) {
                    anyStrict = true;
                    LinkBreak b;
                    b.linkedAcross = linkedAcross(i, static_cast<uint32_t>(nxt), st.first, end);
                    b.contig = st.contig;
                    b.posFrom = sites_[i].pos;
                    b.posTo = sites_[static_cast<uint32_t>(nxt)].pos;
                    b.rr = o[0]; b.ra = o[1]; b.ar = o[2]; b.aa = o[3];
                    mine.push_back(b);
                }
                i = static_cast<uint32_t>(nxt);
            }
            if (!anyStrict) continue;   // only strict breaks are reported
            for (LinkBreak& b : mine) {
                b.stretchBreaks = mine.size() + weakBreaks;
                b.odd = (b.stretchBreaks % 2) == 1;
                b.stretchFrom = sites_[st.first].pos;
                b.stretchTo = sites_[end - 1].pos;
                b.unmeasured = stretchUnmeasured;
                b.contigLength = static_cast<uint32_t>(seqs_[st.contig].size());
                out.push_back(b);
            }
        }
        return out;
    }

private:
    static constexpr std::size_t kNone = static_cast<std::size_t>(-1);
    mutable std::size_t unmeasured_ = 0;

    // Census R10: is some pair of sites of the stretch that straddles the step (i, j) linked, i.e. does
    // a template carry the contig's alleles at both of them (RR >= 3 and RA + AR <= 0.3 RR)?
    bool linkedAcross(uint32_t i, uint32_t j, uint32_t first, uint32_t end) const {
        const std::size_t neigh = static_cast<std::size_t>(std::max(1, t_.linkNeighbours));
        for (uint32_t a = first; a <= i; ++a) {
            for (uint32_t c = std::max<uint32_t>(j, a + 1); c < end && c - a <= neigh; ++c) {
                if (a == i && c == j) continue;
                if (sites_[c].pos - sites_[a].pos > static_cast<uint32_t>(t_.linkGroupGap)) break;
                const auto& o = table_[static_cast<std::size_t>(a) * neigh + (c - a - 1)];
                if (static_cast<double>(o[0]) + o[1] + o[2] + o[3] < t_.linkMinInformative) continue;
                if (o[0] >= static_cast<uint32_t>(t_.r10LinkedRR) &&
                    static_cast<double>(o[1]) + o[2] <= t_.r10LinkedRatio * o[0]) return true;
            }
        }
        return false;
    }

    std::vector<LinkSite> phasingSites(const ContigAcc& A, const std::string& s, uint32_t lo, uint32_t hi) const {
        std::vector<LinkSite> sites;
        for (uint32_t x = lo; x < hi; ++x) {
            const auto& c = A.raw[x];
            const uint32_t d = static_cast<uint32_t>(c[0]) + c[1] + c[2] + c[3];
            if (d < static_cast<uint32_t>(t_.linkPhaseMinDepth)) continue;
            const int rc = codeOf(s[x]);
            if (rc > 3) continue;
            int best = -1;
            uint32_t n = 0;
            for (int b = 0; b < 4; ++b) {
                if (b != rc && c[static_cast<std::size_t>(b)] > n) { n = c[static_cast<std::size_t>(b)]; best = b; }
            }
            if (best < 0 || n < std::max<uint32_t>(4, static_cast<uint32_t>(std::ceil(t_.linkPhaseFraction * d)))) continue;
            LinkSite ls;
            ls.pos = x;
            ls.kind = 'v';
            ls.refBase = static_cast<uint8_t>(rc);
            ls.altBase = static_cast<uint8_t>(best);
            sites.push_back(ls);
        }
        for (int side = 0; side < 2; ++side) {
            const std::vector<uint16_t>& cl = side == 0 ? A.clipR20 : A.clipL20;
            std::vector<std::pair<uint32_t, uint32_t>> cand;   // (count, pos)
            for (uint32_t x = lo; x < hi && x < cl.size(); ++x) {
                if (cl[x] >= static_cast<uint32_t>(t_.linkClipPile)) cand.emplace_back(cl[x], x);
            }
            std::stable_sort(cand.begin(), cand.end(), [](const std::pair<uint32_t, uint32_t>& a, const std::pair<uint32_t, uint32_t>& b) {
                return a.first != b.first ? a.first > b.first : a.second < b.second;
            });
            std::vector<uint32_t> used;
            for (const auto& cp : cand) {
                bool near = false;
                for (uint32_t u : used) {
                    if (std::labs(static_cast<long>(cp.second) - static_cast<long>(u)) <= 12) { near = true; break; }
                }
                if (near) continue;
                used.push_back(cp.second);
                LinkSite ls;
                ls.pos = cp.second;
                ls.kind = side == 0 ? 'R' : 'L';
                sites.push_back(ls);
            }
        }
        ::steady::sort(sites.begin(), sites.end(), [](const LinkSite& a, const LinkSite& b) {
            return a.pos != b.pos ? a.pos < b.pos : a.kind < b.kind;
        });
        std::vector<LinkSite> kept;
        for (const LinkSite& x : sites) {
            if (!kept.empty() && x.kind == 'v' && kept.back().kind == 'v' && x.pos - kept.back().pos < 8) continue;
            kept.push_back(x);
        }
        return kept;
    }

    void note(uint32_t idx, char al) {
        for (auto& e : group_) {
            if (e.first == idx) {
                if (e.second != al) e.second = 'X';
                return;
            }
        }
        group_.emplace_back(idx, al);
    }

    void flushGroup() {
        if (group_.size() >= 2) {
            ::steady::sort(group_.begin(), group_.end());
            const std::size_t neigh = static_cast<std::size_t>(std::max(1, t_.linkNeighbours));
            for (std::size_t a = 0; a < group_.size(); ++a) {
                if (group_[a].second == 'X') continue;
                const uint32_t i = group_[a].first;
                for (std::size_t b = a + 1; b < group_.size(); ++b) {
                    const uint32_t j = group_[b].first;
                    if (j - i > neigh || sites_[j].stretch != sites_[i].stretch) break;
                    if (group_[b].second == 'X') continue;
                    if (sites_[j].pos - sites_[i].pos > static_cast<uint32_t>(t_.linkGroupGap)) continue;
                    // RR = 0, RA = 1, AR = 2, AA = 3, the first letter being the first site
                    const std::size_t k = (group_[a].second == 'R' ? 0u : 2u) + (group_[b].second == 'R' ? 0u : 1u);
                    ++table_[static_cast<std::size_t>(i) * neigh + (j - i - 1)][k];
                }
            }
        }
        group_.clear();
    }

    const std::vector<std::string>& seqs_;
    const Thresholds& t_;
    std::vector<LinkSite> sites_;
    std::vector<LinkStretch> stretches_;
    std::vector<std::vector<uint32_t>> perContig_;
    std::vector<std::array<uint32_t, 4>> table_;
    std::vector<uint32_t> cover_;          // reads (any MAPQ, primary or supplementary) over each site
    std::vector<uint64_t> contigBases_;    // aligned bases per contig, for its mean depth
    std::unordered_map<std::string, std::size_t> index_;
    std::string groupName_, lastName_;
    std::size_t lastIndex_ = kNone;
    std::vector<std::pair<uint32_t, char>> group_;
};

// ------------------------------------------------------------------ layer R: running a mapper

struct MapRun {
    bool ok = false;
    std::string error;
    std::string source;        // what produced the alignments
    double fraction = 1.0;     // share of the read pairs that was mapped
    double fullDepth = 0;      // estimated depth of the whole library over the contigs
    double seconds = 0;
    FeedStats feed;
};

// The anchor a read needs beyond each edge of a window. A link window is k-1 bases, so reads
// that are short for the k cannot reach the full anchor on both sides of it.
int chooseAnchor(const Thresholds& t, int k, uint32_t maxReadLength) {
    long a = t.anchor;
    if (maxReadLength > 0 && k > 1) {
        const long room = static_cast<long>(maxReadLength) - (k - 1);
        if (room < 4 * a) a = std::max<long>(t.minAnchor, room / 4);
    }
    return static_cast<int>(std::max<long>(1, a));
}

// Whether the shell that will run the mapper can find it: a path is checked directly, a bare
// name is looked up by that same shell (`command -v`), so the answer is the one the run gets.
bool programExists(const std::string& program) {
    if (program.empty()) return false;
    if (program.find('/') != std::string::npos) return ::access(program.c_str(), X_OK) == 0;
    std::string quoted = "'";
    for (char c : program) {
        if (c == '\'') quoted += "'\\''";
        else quoted += c;
    }
    quoted += "'";
    MapperStream probe;
    std::string ignored;
    if (!probe.start("command -v " + quoted + " >/dev/null 2>&1", false, ignored)) return false;
    while (probe.readLine()) {}
    return probe.finish(ignored);
}

std::string lastLineOf(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "r");
    if (!f) return std::string();
    std::string last;
    char buf[1024];
    while (std::fgets(buf, sizeof buf, f)) {
        std::string l = buf;
        while (!l.empty() && (l.back() == '\n' || l.back() == '\r')) l.pop_back();
        if (!l.empty()) last = l;
    }
    std::fclose(f);
    return last;
}

using LineSink = std::function<void(char*)>;

bool readSamFile(const std::string& path, const LineSink& sink, std::string& error) {
    std::FILE* f = std::fopen(path.c_str(), "r");
    if (!f) { error = "cannot read " + path; return false; }
    char* line = nullptr;
    std::size_t cap = 0;
    while (::getline(&line, &cap, f) > 0) sink(line);
    std::free(line);
    std::fclose(f);
    return true;
}

bool runMapper(const Input& in, const Options& opt, Mapper mapper, const LineSink& sink, MapRun& run) {
    namespace fs = std::filesystem;
    const std::string tmp = in.outDir + "/evaluation.tmp." + std::to_string(static_cast<long>(::getpid()));
    std::error_code ec;
    fs::create_directories(tmp, ec);
    if (ec) { run.error = "cannot create " + tmp; return false; }
    struct Cleanup {
        std::string dir;
        ~Cleanup() { std::error_code e; std::filesystem::remove_all(dir, e); }
    } cleanup{tmp};

    // The reference the mapper sees: the records as written, named by the first word of their
    // header (what a SAM carries back).
    const std::string ref = tmp + "/contigs.fasta";
    {
        std::FILE* f = std::fopen(ref.c_str(), "w");
        if (!f) { run.error = "cannot write " + ref; return false; }
        for (std::size_t i = 0; i < in.seqs->size(); ++i) {
            const std::string& s = (*in.seqs)[i];
            if (s.empty()) continue;
            std::fprintf(f, ">%s\n", firstWord((*in.names)[i]).c_str());
            for (std::size_t p = 0; p < s.size(); p += 80) {
                std::fwrite(s.data() + p, 1, std::min<std::size_t>(80, s.size() - p), f);
                std::fputc('\n', f);
            }
        }
        if (std::fclose(f) != 0) { run.error = "cannot write " + ref; return false; }
    }

    bool pairedAny = false;
    for (const Library& l : *in.libraries) pairedAny = pairedAny || !l.r2.empty() || l.interleaved;
    const std::string log = tmp + "/mapper.log";
    const std::string cmd = mapperStreamCommand(mapper, opt.mapper, ref, in.threads, pairedAny, log);
    if (cmd.empty()) { run.error = "no command line for this mapper"; return false; }

    MapperStream ms;
    if (!ms.start(cmd, true, run.error)) return false;
    // The reads go in from a second thread while this one consumes the SAM: a mapper stops
    // reading when its output is not taken. A mapper that dies closes the pipe, and the write
    // then fails with EPIPE (the signal is blocked in that thread) instead of ending the run.
    WorkerPool feeder;
    const bool fed = feeder.start([&]() {
        sigset_t pipeOnly;
        sigemptyset(&pipeOnly);
        sigaddset(&pipeOnly, SIGPIPE);
        pthread_sigmask(SIG_BLOCK, &pipeOnly, nullptr);
        feedLibraries(*in.libraries, run.fraction, ms.stdinFd(), run.feed);
        ms.closeStdin();
        // A SIGPIPE raised by the failed write is pending on this thread: take it before leaving.
        sigset_t pending;
        if (sigpending(&pending) == 0 && sigismember(&pending, SIGPIPE)) {
            int sig = 0;
            sigwait(&pipeOnly, &sig);
        }
    });
    if (!fed) {
        std::string ignored;
        ms.finish(ignored);
        run.error = "no thread to feed the mapper";
        return false;
    }
    try {
        while (char* line = ms.readLine()) sink(line);
    } catch (...) {
        while (ms.readLine()) {}        // or the mapper, and with it the feeder, waits for ever
        throw;
    }
    feeder.join();
    std::string why;
    if (!ms.finish(why)) {
        const std::string said = lastLineOf(log);
        run.error = why + (said.empty() ? "" : " (" + said + ")");
        return false;
    }
    if (!run.feed.error.empty()) { run.error = run.feed.error; return false; }
    return true;
}

// --------------------------------------------------------------------- verdicts per junction

// The rules of evaluate.h, on the counts of one link or core row.
void decideJunction(Junction& J, const Thresholds& t, bool pairDominance = false) {
    const double S = J.span, PP = J.pairSpan, C = static_cast<double>(J.clipLeft) + J.clipRight;
    J.clipFraction = (S + C) > 0 ? C / (S + C) : 0.0;
    const bool spanOk = S >= std::max(t.minSpan, t.spanControlFraction * J.controlSpan);
    const bool pairOk = PP >= std::max(t.minPairSpan, t.pairControlFraction * J.controlPair);
    const double cross = static_cast<double>(J.pa) + J.ap;
    const bool veto = std::min(J.pa, J.ap) >= static_cast<uint32_t>(t.vetoMinCross) &&
                      PP <= std::max(1.0, t.vetoRatio * cross);
    const bool bothEdges = J.clipLeft >= static_cast<uint32_t>(t.minClipsPerEdge) &&
                           J.clipRight >= static_cast<uint32_t>(t.minClipsPerEdge);
    // The one-sided form, for a core only (at a plain branch a read that leaves another way is
    // expected): fragments contradict the pairing and nothing at all supports it.
    const bool contradicted = J.core && J.span == 0 && J.pairSpan == 0 && cross >= t.vetoMinContradicting;
    if (veto) {
        J.verdict = "REFUTED";
        J.note = "veto:fragments_enter_with_the_contig_and_leave_another_way";
    } else if (contradicted) {
        J.verdict = "REFUTED";
        J.note = "contradicted:fragments_leave_another_way_and_none_crosses";
    } else if (!spanOk && !pairOk && J.controlSpan >= t.minExpectedSpan &&
               C >= std::max(t.minClipsRefute, t.clipControlFraction * J.controlSpan) &&
               J.clipFraction >= t.minClipFractionRefute) {
        J.verdict = "REFUTED";
        J.note = "clips_without_span";
    } else if (J.core && J.span == 0 && J.pairSpan == 0 && bothEdges && J.controlPair >= t.minExpectedPair) {
        J.verdict = "REFUTED";
        J.note = "core_unspanned_clips_on_both_edges";
    } else if (pairDominance && pairOk && J.core && !spanOk && cross > 0 &&
               PP < t.pairDominance * static_cast<double>(std::max(J.pa, J.ap))) {
        // v1.8 evaluation-6: fragments that leave the contig's way count for the core only when they
        // dominate (R2: PP >= 3 and PP >= 3 x max(PA, AP)); with no single read across, they do not verify it.
        J.verdict = "UNVERIFIED";
        J.note = "pair_span_not_dominant";
    } else if (pairOk) {
        J.verdict = "VERIFIED";
        J.note = spanOk ? "read_span" : "pair_span";
    } else if (spanOk && (J.clipFraction <= t.maxClipFraction || S >= t.strongSpanFraction * J.controlSpan)) {
        J.verdict = "VERIFIED";
        J.note = "read_span";
    } else {
        J.verdict = "UNVERIFIED";
        if (J.controlSpan < 1.0 && J.controlPair < 1.0) J.note = "beyond_library_reach";
        else if (J.core && J.span == 0 && J.pairSpan == 0 && bothEdges) J.note = "shared_core_unspanned";
        else J.note = "weak_support";
    }
}

// ------------------------------------------------------------------- the whole evaluation

struct Cluster {
    uint32_t pos = 0;
    uint32_t count = 0;
    bool left = false;
};

std::vector<Cluster> clipClusters(const std::vector<uint16_t>& clip, bool left, const Thresholds& t, std::size_t len) {
    std::vector<Cluster> out;
    const std::size_t margin = static_cast<std::size_t>(t.endMargin), cw = static_cast<std::size_t>(t.clipWindow);
    if (len < 2 * margin + 1) return out;
    for (std::size_t x = margin; x + margin <= len; ++x) {
        if (clip[x] == 0) continue;
        const std::size_t lo = x - std::min(x, cw), hi = std::min(len, x + cw);
        uint32_t sum = 0, best = 0;
        for (std::size_t y = lo; y <= hi; ++y) {
            sum += clip[y];
            best = std::max<uint32_t>(best, clip[y]);
        }
        if (sum < static_cast<uint32_t>(t.breakpointMinClips) || clip[x] < best) continue;
        out.push_back({static_cast<uint32_t>(x), sum, left});
        x += cw;
    }
    return out;
}

bool nearEdge(const std::vector<std::pair<uint32_t, uint32_t>>& edges, uint32_t x, uint32_t tol) {
    auto it = std::lower_bound(edges.begin(), edges.end(), std::make_pair(x > tol ? x - tol : 0u, 0u));
    return it != edges.end() && it->first <= x + tol;
}

struct GcModel {
    std::vector<double> factor;   // per GC percent, depth relative to the median window
    double medianDepth = 0;
    double bias = 0, spread = 0;
    int p50 = -1, p95 = -1;
    std::size_t windows = 0;
    std::string curve;
    std::vector<char> measured;   // per GC percent: the bin holds at least kMinBinMass of its own windows (else pooled or extrapolated)
};

struct KmerLayer {
    bool available = false, alarm = false;
    double completeness = 0, qv = 0;
    uint64_t missingGt10x = 0;
};

std::string jsonStrings(const std::vector<std::string>& v) {
    std::string a = "[";
    for (std::size_t i = 0; i < v.size(); ++i) a += (i ? ", \"" : "\"") + p2::jsonEscape(v[i]) + "\"";
    return a + "]";
}

bool writeTsv(const std::string& path, const std::string& text) {
    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) return false;
    const bool ok = std::fwrite(text.data(), 1, text.size(), f) == text.size();
    return std::fclose(f) == 0 && ok;
}

}  // namespace

std::vector<Junction> junctionInventory(const Input& in, std::vector<char>* withPath) {
    return inventory(in, withPath, nullptr);
}

std::vector<Junction> junctionInventory(const Input& in, bool arms, bool composite, const Thresholds& thr,
                                        std::vector<char>* withPath) {
    return inventory(in, withPath, nullptr, nullptr, arms, composite, &thr);
}

Result evaluateAssembly(const Input& in, const Options& opt, Detail* detailOut) {
    util::Timer timer;
    const Thresholds& T = opt.thr;
    Result r;
    r.ran = true;
    r.mapper = opt.mapper;
    Detail local;
    Detail& D = detailOut ? *detailOut : local;
    D = Detail();

    const std::vector<std::string>& names = in.names ? *in.names : emptyStrings();
    const std::vector<std::string>& seqs = (in.seqs && in.names && in.seqs->size() == in.names->size()) ? *in.seqs : emptyStrings();
    const std::size_t nRec = seqs.size();
    std::size_t totalLen = 0;
    std::vector<std::size_t> lens;
    for (const std::string& s : seqs) { totalLen += s.size(); lens.push_back(s.size()); }
    r.n50 = n50Of(lens);

    // ---- layer G ----
    std::vector<char> withPath;
    std::vector<JunctionAux> aux;
    std::vector<Walk> walks;
    D.junctions = inventory(in, &withPath, &aux, &walks, opt.arms, opt.composite, &T);
    if (withPath.size() != nRec) withPath.assign(nRec, 0);
    if (walks.size() != nRec) walks.assign(nRec, Walk());
    const bool haveGraph = in.graph != nullptr && in.paths != nullptr;
    for (char c : withPath) r.recordsWithPath += c ? 1 : 0;
    const std::size_t nJunctions = D.junctions.size();   // link and core rows; clip rows follow

    // ---- layer J ----
    const LedgerInfo ledgerInfo = applyLedger(in, D.junctions, aux);

    // ---- layer K ----
    KmerLayer kmer;
    if (in.report && in.report->p2.selfQa) {
        kmer.available = true;
        kmer.alarm = in.report->p2.alarm;
        kmer.completeness = in.report->p2.completeness;
        kmer.qv = in.report->p2.qvRead0;
        kmer.missingGt10x = in.report->p2.missingGt10x;
    }

    // ---- layer R ----
    uint32_t maxReadLength = in.maxReadLength;
    double libraryBases = (in.report && in.report->inputBases > 0) ? static_cast<double>(in.report->inputBases) : 0.0;
    const Mapper mapper = mapperOfProgram(opt.mapper);
    bool haveReads = false;
    if (in.libraries) {
        for (const Library& l : *in.libraries) haveReads = haveReads || !l.r1.empty();
    }
    std::string why;   // why the read audit cannot run
    const bool fromSam = !opt.samPath.empty();
    if (nRec == 0 || totalLen == 0) why = "there are no contigs";
    else if (fromSam) why.clear();
    else if (opt.mapper.empty()) why = "no mapper was given (TESSERACT_EVAL_MAPPER)";
    else if (mapper != Mapper::Minimap2 && mapper != Mapper::BwaMem)
        why = "TESSERACT_EVAL_MAPPER names neither minimap2 nor bwa: " + opt.mapper;
    else if (!programExists(opt.mapper)) why = "the mapper was not found: " + opt.mapper;
    else if (!haveReads) why = "the run has no read files to map";
    else if (in.outDir.empty()) why = "there is no output directory to work in";

    MapRun mapRun;
    std::unique_ptr<ReadAudit> audit;
    if (why.empty()) {
        if (!fromSam && (libraryBases <= 0 || maxReadLength == 0)) {
            // Not inside an assembly run: size the library from the head of each file.
            double bases = 0;
            for (const Library& l : *in.libraries) {
                for (const std::string* f : {&l.r1, &l.r2}) {
                    if (f->empty()) continue;
                    const FileEstimate e = estimateFile(*f);
                    bases += e.bases;
                    maxReadLength = std::max(maxReadLength, e.maxLen);
                }
            }
            if (libraryBases <= 0) libraryBases = bases;
        }
        mapRun.fullDepth = totalLen ? libraryBases / static_cast<double>(totalLen) : 0.0;
        mapRun.fraction = (opt.targetDepth > 0 && mapRun.fullDepth > opt.targetDepth)
                              ? opt.targetDepth / mapRun.fullDepth : 1.0;
        const int anchor = chooseAnchor(T, in.k, maxReadLength);
        audit.reset(new ReadAudit(names, seqs, D.junctions, aux, T, anchor));
        util::Timer mapTimer;
        if (fromSam) {
            mapRun.source = "SAM file";
            mapRun.ok = readSamFile(opt.samPath, [&](char* l) { audit->addLine(l); }, mapRun.error);
        } else {
            mapRun.source = mapperName(mapper);
            mapRun.ok = runMapper(in, opt, mapper, [&](char* l) { audit->addLine(l); }, mapRun);
        }
        mapRun.seconds = mapTimer.elapsed();
        if (mapRun.ok && audit->mapped == 0) {
            mapRun.ok = false;
            mapRun.error = audit->reads == 0 ? "the mapper returned no alignment" : "no read mapped to the contigs";
        }
        if (!mapRun.ok) {
            why = mapRun.error;
            // Whatever a failed run counted is not evidence.
            for (std::size_t j = 0; j < nJunctions; ++j) {
                Junction& J = D.junctions[j];
                J.span = J.pairSpan = J.pa = J.ap = J.aa = J.clipLeft = J.clipRight = 0;
            }
            audit.reset();
        }
    }
    r.readAudit = audit != nullptr;
    if (!r.readAudit) r.readAuditNote = "read-level audit not run: " + why;

    D.contigs.resize(nRec);
    for (std::size_t ci = 0; ci < nRec; ++ci) {
        ContigRow& c = D.contigs[ci];
        c.name = names[ci];
        c.length = seqs[ci].size();
        c.hasPath = withPath[ci] != 0;
        std::size_t gc = 0, acgt = 0;
        for (char ch : seqs[ci]) {
            const int b = codeOf(ch);
            if (b < 4) { ++acgt; if (b == 1 || b == 2) ++gc; }
        }
        c.gcPercent = acgt ? 100.0 * static_cast<double>(gc) / static_cast<double>(acgt) : 0.0;
    }

    GcModel gcModel;
    std::string linkScanError;   // the linkage pass failed: a REVIEW reason, never a SUSPECT one
    std::vector<LinkStep> linkSteps;   // every step of every chain, for evaluation.linkage.tsv (v1.8 evaluation-4/-5)
    std::size_t insertMedian = 0;
    if (r.readAudit) {
        ReadAudit& A = *audit;
        A.finish();
        insertMedian = A.insertMedian();
        r.mappedPct = A.reads ? 100.0 * static_cast<double>(A.mapped) / static_cast<double>(A.reads) : 0.0;
        r.properPairPct = A.paired ? 100.0 * static_cast<double>(A.proper) / static_cast<double>(A.paired) : 0.0;
        r.sampledFraction = mapRun.fraction;
        r.sampledDepth = totalLen ? static_cast<double>(A.alignedBases) / static_cast<double>(totalLen) : 0.0;
        const int a = A.anchor();

        // -- the link and core rows --
        for (std::size_t j = 0; j < nJunctions; ++j) {
            Junction& J = D.junctions[j];
            const long long aL = A.anchorL(j), aR = A.anchorR(j);
            const long long L = static_cast<long long>(J.start), R = static_cast<long long>(J.end);
            J.depthLeft = A.meanDepth(J.contig, L - aL - T.flank, L - aL);
            J.depthRight = A.meanDepth(J.contig, R + aR, R + aR + T.flank);
            double d = -1;
            if (J.depthLeft >= 0 && J.depthRight >= 0) d = std::min(J.depthLeft, J.depthRight);
            else d = std::max(J.depthLeft, J.depthRight);
            if (d < 0) d = A.meanDepth(J.contig, L, R);
            const std::size_t width = static_cast<std::size_t>((R - L) + aL + aR);
            J.controlSpan = A.expectedSpan(width, std::max(0.0, d));
            J.controlPair = A.expectedPair(width, std::max(0.0, d));
            decideJunction(J, T, opt.composite);
        }

        // -- clip clusters away from every window edge --
        const uint32_t tol = static_cast<uint32_t>(T.clipWindow + 2);
        for (std::size_t ci = 0; ci < nRec; ++ci) {
            const ContigAcc& C = A.contig(ci);
            const std::size_t len = seqs[ci].size();
            std::vector<Cluster> all = clipClusters(C.clipL, true, T, len);
            const std::vector<Cluster> rights = clipClusters(C.clipR, false, T, len);
            all.insert(all.end(), rights.begin(), rights.end());
            ::steady::sort(all.begin(), all.end(), [](const Cluster& x, const Cluster& y) {
                return x.pos != y.pos ? x.pos < y.pos : x.left > y.left;
            });
            std::vector<Junction> rows;
            std::vector<Cluster> altLeft, altRight;
            for (const Cluster& cl : all) {
                if (nearEdge(cl.left ? C.byL : C.byR, cl.pos, tol)) continue;   // the graph explains it
                const long long x = cl.pos;
                if (x < a || x + a > static_cast<long long>(len)) continue;
                const double dl = A.meanDepth(ci, x - a - T.flank, x - a), dr = A.meanDepth(ci, x + a, x + a + T.flank);
                const double dmax = std::max(dl, dr), dmin = (dl >= 0 && dr >= 0) ? std::min(dl, dr) : dmax;
                if (dmax <= 0 || cl.count < T.breakpointMinDepthFraction * dmax) continue;
                Junction J;
                J.contig = ci;
                J.kind = "clip";
                J.start = J.end = J.cut = cl.pos;
                J.segments = walks[ci].at(cl.pos);
                if (!J.segments.empty()) J.segmentIds = {J.segments.substr(0, J.segments.size() - 1)};
                (cl.left ? J.clipLeft : J.clipRight) = cl.count;
                J.depthLeft = dl;
                J.depthRight = dr;
                J.span = A.covering(C.aln, static_cast<uint32_t>(x - a), static_cast<uint32_t>(x + a), A.maxAligned);
                J.controlSpan = A.expectedSpan(static_cast<std::size_t>(2 * a), std::max(0.0, dmin));
                const double S = J.span, Cn = cl.count;
                J.clipFraction = Cn / (S + Cn);
                const bool spanOk = S >= std::max(T.minSpan, T.spanControlFraction * J.controlSpan);
                if (!spanOk && J.controlSpan >= T.minExpectedSpan &&
                    Cn >= std::max(T.minClipsRefute, T.clipControlFraction * J.controlSpan) &&
                    J.clipFraction >= T.minClipFractionRefute) {
                    J.verdict = "REFUTED";
                    J.note = std::string(cl.left ? "left_clips" : "right_clips") + ":no_read_crosses";
                    // The two sides of one break are one finding.
                    if (!rows.empty() && rows.back().verdict == "REFUTED" && J.start - rows.back().start <= 10) {
                        rows.back().clipLeft += J.clipLeft;
                        rows.back().clipRight += J.clipRight;
                        rows.back().note = "both_sides:no_read_crosses";
                        continue;
                    }
                } else {
                    J.verdict = "ALT";
                    J.note = std::string(cl.left ? "left_clips" : "right_clips") + ":alternative_continuation";
                    (cl.left ? altLeft : altRight).push_back(cl);
                }
                rows.push_back(std::move(J));
            }
            // A stretch between a left and a right cluster that nothing crosses.
            for (const Cluster& l : altLeft) {
                for (const Cluster& rc : altRight) {
                    if (rc.pos <= l.pos) continue;
                    const long long x1 = l.pos, x2 = rc.pos;
                    const std::size_t width = static_cast<std::size_t>(x2 - x1 + 2 * a);
                    if (x1 < a || x2 + a > static_cast<long long>(len) || width > A.maxFragment + 1) continue;
                    const double dl = A.meanDepth(ci, x1 - a - T.flank, x1 - a), dr = A.meanDepth(ci, x2 + a, x2 + a + T.flank);
                    const double d = (dl >= 0 && dr >= 0) ? std::min(dl, dr) : std::max(dl, dr);
                    const double cp = A.expectedPair(width, std::max(0.0, d));
                    if (cp < T.minExpectedPair) continue;
                    const uint32_t S = A.covering(C.aln, static_cast<uint32_t>(x1 - a), static_cast<uint32_t>(x2 + a), A.maxAligned);
                    const uint32_t P = A.covering(C.frag, static_cast<uint32_t>(x1 - a), static_cast<uint32_t>(x2 + a), A.maxFragment);
                    if (static_cast<double>(S) + P >= std::max(1.0, T.pairControlFraction * cp)) continue;
                    Junction J;
                    J.contig = ci;
                    J.kind = "clipcore";
                    J.start = l.pos;
                    J.end = rc.pos;
                    J.cut = (J.start + J.end) / 2;
                    J.segments = walks[ci].at(J.cut);
                    if (!J.segments.empty()) J.segmentIds = {J.segments.substr(0, J.segments.size() - 1)};
                    J.coreLen = J.end - J.start;
                    J.clipLeft = l.count;
                    J.clipRight = rc.count;
                    J.span = S;
                    J.pairSpan = P;
                    J.clipFraction = 1.0;
                    J.depthLeft = dl;
                    J.depthRight = dr;
                    J.controlSpan = A.expectedSpan(width, std::max(0.0, d));
                    J.controlPair = cp;
                    J.verdict = "REFUTED";
                    J.note = "no_fragment_crosses";
                    rows.push_back(std::move(J));
                }
            }
            std::stable_sort(rows.begin(), rows.end(), [](const Junction& x, const Junction& y) { return x.start < y.start; });
            int index = 0;
            for (std::size_t j = 0; j < nJunctions; ++j) if (D.junctions[j].contig == ci) index = std::max(index, D.junctions[j].index);
            for (Junction& J : rows) {
                J.index = ++index;
                D.junctions.push_back(std::move(J));
            }
        }

        // -- layer L: the linkage-break scan (a second pass over the same read sample) --
        if (opt.linkage && T.linkMinLength > 0) {
            // The break counts were set on the full read set; the sample holds `fraction` of it.
            Thresholds TL = T;
            // v1.8 evaluation-4 (linkAll): the pass maps every read pair, and the floors are the unscaled ones.
            const bool allReads = opt.linkAll && !fromSam;
            const double sf = allReads ? 1.0 : std::min(1.0, mapRun.fraction);
            TL.linkStrictMin = std::max(3, static_cast<int>(std::lround(T.linkStrictMin * sf)));
            TL.linkBreakMin = std::max(4, static_cast<int>(std::lround(T.linkBreakMin * sf)));
            LinkScan scan(names, seqs, TL);
            r.linkageStretches = scan.plan(A.all());
            if (r.linkageStretches > 0) {
                MapRun again = mapRun;
                again.feed = FeedStats();
                if (allReads) again.fraction = 1.0;
                std::string linkError;
                bool ok;
                if (fromSam) ok = readSamFile(opt.samPath, [&](char* l) { scan.addLine(l); }, linkError);
                else ok = runMapper(in, opt, mapper, [&](char* l) { scan.addLine(l); }, again);
                if (!ok && linkError.empty()) linkError = again.error;
                scan.finish();
                if (ok) {
                    r.linkageRan = true;
                    r.linkageFraction = allReads ? 1.0 : mapRun.fraction;
                    std::vector<Junction> rows;
                    r.linkageUnmeasured = 0;
                    struct EvenStretch { std::size_t contig; std::size_t from, to; };
                    std::vector<EvenStretch> evenStretches;
                    for (const LinkBreak& b : scan.breaks(&linkSteps)) {
                        // v1.8 evaluation-4: parity unknown, and the R10 break conditions
                        std::string verdict = b.odd ? "REFUTED" : "ALT";
                        std::string tag = b.odd ? "linkage_break:odd" : "linkage_break:mosaic_even";
                        std::string extra;
                        const std::size_t midCut = (static_cast<std::size_t>(b.posFrom) + b.posTo + 1) / 2;
                        if (opt.parityUnknown && b.unmeasured > 0) {
                            verdict = "PARITY_UNKNOWN";
                            tag = "linkage_break:parity_unknown";
                            extra = ":unmeasured_steps=" + std::to_string(b.unmeasured);
                        } else if (opt.r10 && b.odd) {
                            std::string why;
                            const double mx = std::max(b.ra, b.ar), mn = std::min(b.ra, b.ar);
                            if (b.linkedAcross) why += (why.empty() ? "" : "+") + std::string("direct_pair_linked");
                            if (mn < T.r10MinSkew * mx) why += (why.empty() ? "" : "+") + std::string("skewed");
                            if (std::min<std::size_t>(midCut, b.contigLength - std::min<std::size_t>(midCut, b.contigLength)) <
                                static_cast<std::size_t>(T.r10MinSide)) why += (why.empty() ? "" : "+") + std::string("short_side");
                            if (!why.empty()) { verdict = "FLAGGED"; tag = "linkage_break:odd_flagged"; extra = ":r10_not_met=" + why; }
                            else extra = ":r10_break";
                        }
                        if (verdict == "ALT") evenStretches.push_back({b.contig, b.stretchFrom, static_cast<std::size_t>(b.stretchTo) + 1});
                        Junction J;
                        J.contig = b.contig;
                        J.kind = "linkage";
                        J.start = b.posFrom;
                        J.end = static_cast<std::size_t>(b.posTo) + 1;
                        J.cut = (J.start + J.end) / 2;
                        J.segments = walks[b.contig].at(J.cut);
                        if (!J.segments.empty()) J.segmentIds = {J.segments.substr(0, J.segments.size() - 1)};
                        J.coreLen = J.end - J.start;
                        J.pairSpan = b.rr;
                        J.pa = b.ra;
                        J.ap = b.ar;
                        J.aa = b.aa;
                        J.depthLeft = A.meanDepth(b.contig, static_cast<long long>(J.start) - 50, static_cast<long long>(J.start) + 50);
                        J.depthRight = A.meanDepth(b.contig, static_cast<long long>(J.end) - 50, static_cast<long long>(J.end) + 50);
                        J.verdict = verdict;
                        J.note = tag + ":breaks=" +
                                 std::to_string(b.stretchBreaks) + ":stretch=" + std::to_string(b.stretchFrom + 1) + "-" +
                                 std::to_string(b.stretchTo + 1) + ":RR=" + std::to_string(b.rr) + ",RA=" + std::to_string(b.ra) +
                                 ",AR=" + std::to_string(b.ar) + ",AA=" + std::to_string(b.aa) + extra;
                        if (verdict == "REFUTED") ++r.linkageBreaks;
                        else if (verdict == "ALT") ++r.linkageMosaics;
                        else if (verdict == "FLAGGED") ++r.linkageFlagged;
                        else if (verdict == "PARITY_UNKNOWN") ++r.linkageParityUnknown;
                        rows.push_back(std::move(J));
                    }
                    std::stable_sort(rows.begin(), rows.end(), [](const Junction& x, const Junction& y) {
                        return x.contig != y.contig ? x.contig < y.contig : x.start < y.start;
                    });
                    std::vector<int> next(nRec, 0);
                    for (const Junction& J : D.junctions) next[J.contig] = std::max(next[J.contig], J.index);
                    for (Junction& J : rows) {
                        J.index = ++next[J.contig];
                        D.junctions.push_back(std::move(J));
                    }
                    r.linkageUnmeasured = scan.unmeasuredSteps();
                    // v1.8 evaluation-5: reconcile the junction rows with the linkage table over the same sites.
                    if (opt.arms) {
                        std::vector<LinkStep> direct = scan.directPairs();
                        auto sameSite = [](uint32_t pos, std::size_t want) {
                            return pos + 3 >= want && pos <= want + 3;   // the allele site sits on the window's edge base
                        };
                        for (Junction& J : D.junctions) {
                            if (J.kind != "core" && J.kind != "arm" && J.kind != "composite") continue;
                            if (J.start < 1) continue;
                            const LinkStep* hit = nullptr;
                            for (const LinkStep& st : direct) {
                                if (st.contig != J.contig || st.kindFrom != 'v' || st.kindTo != 'v' ||
                                    !sameSite(st.posFrom, J.start - 1) || !sameSite(st.posTo, J.end)) continue;
                                if (!hit || std::string(st.status) == "direct_break") hit = &st;
                            }
                            // chain steps whose two sites sit on the window's edge bases are as good as a direct pair
                            for (const LinkStep& st : linkSteps) {
                                if (hit) break;
                                if (st.contig != J.contig || st.kindFrom != 'v' || st.kindTo != 'v' ||
                                    !sameSite(st.posFrom, J.start - 1) || !sameSite(st.posTo, J.end)) continue;
                                static thread_local LinkStep keep;
                                keep = st;
                                keep.status = std::string(st.status) == "strict" || std::string(st.status) == "break" ? "direct_break"
                                              : (st.rr >= static_cast<uint32_t>(T.r10LinkedRR) && st.ra + st.ar <= T.r10LinkedRatio * st.rr ? "direct_linked" : "direct_mixed");
                                if (!hit) hit = &keep;
                            }
                            if (!hit) continue;
                            const std::string tag = ";linkage_sites=RR=" + std::to_string(hit->rr) + ",RA=" + std::to_string(hit->ra) +
                                                    ",AR=" + std::to_string(hit->ar) + ",AA=" + std::to_string(hit->aa);
                            const std::string st = hit->status;
                            if (J.verdict == "REFUTED" && st == "direct_break") J.note += ";linkage_confirms" + tag;
                            else if (J.verdict == "REFUTED" && st == "direct_linked") {
                                // a contradicted-linkage veto is absolute (DECISION_MATRIX principle 6): annotate, never demote
                                J.note += ";linkage_contradicts_the_veto" + tag;
                            } else if (J.verdict == "UNVERIFIED" && st == "direct_break") {
                                J.verdict = "FLAGGED";
                                J.note += ";linkage_break_at_the_window_edges" + tag;
                                ++r.linkageFlagged;
                            } else if (J.verdict == "REFUTED") J.note += ";linkage_unconfirmed:" + st + tag;
                        }
                        // A strict break between two allele sites that the chain walked past (a clip pile, or a mixed or one-sided step, between them) and
                        // that no junction row sees is a finding of its own: FLAGGED, for it has no parity to be called a break.
                        std::vector<Junction> extra;
                        for (const LinkStep& st : direct) {
                            if (std::string(st.status) != "direct_break" || st.kindFrom != 'v' || st.kindTo != 'v') continue;
                            bool covered = false;
                            std::string insideVerdict;   // a row that overlaps the break but does not see it (VERIFIED, UNVERIFIED, ALT)
                            auto overlaps = [&](const Junction& J) {
                                return J.contig == st.contig && (J.kind == "core" || J.kind == "arm" || J.kind == "composite" || J.kind == "linkage") &&
                                       J.start <= st.posTo && st.posFrom < std::max(J.end, J.start + 1);
                            };
                            // only a row that already reports a problem covers the break; a VERIFIED, UNVERIFIED or ALT row
                            // contradicts it or says nothing about it, so the break is still emitted and the conflict noted
                            auto reports = [](const Junction& J) {
                                return J.verdict == "REFUTED" || J.verdict == "FLAGGED" || J.verdict == "PARITY_UNKNOWN" || J.verdict == "MULTICOPY";
                            };
                            for (const Junction& J : D.junctions) {
                                if (!overlaps(J)) continue;
                                if (reports(J)) { covered = true; break; }
                                if (insideVerdict.empty()) insideVerdict = J.verdict;
                            }
                            for (const Junction& J : extra) if (!covered && overlaps(J)) covered = true;
                            if (covered) continue;
                            Junction J;
                            J.contig = st.contig;
                            J.kind = "linkage";
                            J.start = st.posFrom;
                            J.end = static_cast<std::size_t>(st.posTo) + 1;
                            J.cut = (J.start + J.end) / 2;
                            J.segments = walks[st.contig].at(J.cut);
                            if (!J.segments.empty()) J.segmentIds = {J.segments.substr(0, J.segments.size() - 1)};
                            J.coreLen = J.end - J.start;
                            J.pairSpan = st.rr; J.pa = st.ra; J.ap = st.ar; J.aa = st.aa;
                            J.verdict = "FLAGGED";
                            J.note = "linkage_break:direct_pair:RR=" + std::to_string(st.rr) + ",RA=" + std::to_string(st.ra) + ",AR=" + std::to_string(st.ar) +
                                     ",AA=" + std::to_string(st.aa) + ":chain_walked_past_it";
                            if (!insideVerdict.empty()) J.note += ";linkage_break_inside_" + insideVerdict + "_row";
                            extra.push_back(std::move(J));
                            ++r.linkageFlagged;
                        }
                        for (Junction& J : extra) {
                            int idx = 0;
                            for (const Junction& O : D.junctions) if (O.contig == J.contig) idx = std::max(idx, O.index);
                            J.index = idx + 1;
                            D.junctions.push_back(std::move(J));
                        }
                        for (const LinkStep& st : direct) linkSteps.push_back(st);
                    }
                    // A core or link row inside a stretch the linkage scan classes as an even mosaic (the
                    // contig's ends are linked, only an inner arm carries the other copy's alleles) is a
                    // mis-phased arm, a consensus matter and not a structural misjoin.
                    if (!evenStretches.empty()) {
                        for (Junction& J : D.junctions) {
                            if (J.verdict != "REFUTED" || (J.kind != "core" && J.kind != "link" && J.kind != "arm" && J.kind != "composite")) continue;
                            for (const EvenStretch& es : evenStretches) {
                                if (es.contig == J.contig && J.start >= es.from && J.end <= es.to + 1) {
                                    J.verdict = "ALT";
                                    J.note += ";misphased_arm:inside_even_linkage_stretch";
                                    break;
                                }
                            }
                        }
                    }
                } else {
                    linkScanError = "linkage-break scan not run: " + linkError;
                }
            }
        }

        // -- read-disputed sites --
        for (std::size_t ci = 0; ci < nRec; ++ci) {
            const ContigAcc& C = A.contig(ci);
            const std::string& s = seqs[ci];
            const std::size_t len = s.size();
            for (std::size_t i = 0; i < len; ++i) {
                const Col& c = C.col[i];
                const uint32_t depth = static_cast<uint32_t>(c.n[0]) + c.n[1] + c.n[2] + c.n[3] + c.del;
                if (depth < static_cast<uint32_t>(T.disputedMinDepth)) continue;
                const int rc = codeOf(s[i]);
                if (rc > 3) continue;
                const bool nearEnd = i < static_cast<std::size_t>(T.endMargin) || i + static_cast<std::size_t>(T.endMargin) >= len;
                int bestBase = -1;
                uint32_t bestCount = 0;
                for (int b = 0; b < 4; ++b) {
                    if (b != rc && c.n[b] > bestCount) { bestCount = c.n[b]; bestBase = b; }
                }
                const bool del = c.del > bestCount;
                const uint32_t alt = del ? c.del : bestCount;
                if (alt > 0 && static_cast<double>(alt) >= T.disputedMinFraction * depth) {
                    if (del && !D.disputed.empty() && D.disputed.back().contig == ci && D.disputed.back().type == "DEL" &&
                        D.disputed.back().pos + D.disputed.back().length == i) {
                        ++D.disputed.back().length;   // one deletion, several bases
                    } else {
                        DisputedSite d;
                        d.contig = ci;
                        d.pos = i;
                        d.type = del ? "DEL" : "SNP";
                        d.ref = static_cast<char>(std::toupper(static_cast<unsigned char>(s[i])));
                        d.alt = del ? std::string("-") : std::string(1, "ACGT"[bestBase]);
                        d.depth = depth;
                        d.altCount = alt;
                        d.nearEnd = nearEnd;
                        d.clear = static_cast<double>(alt) >= T.disputedClearFraction * depth;
                        D.disputed.push_back(std::move(d));
                    }
                }
                if (c.ins > 0 && static_cast<double>(c.ins) >= T.disputedMinFraction * depth) {
                    DisputedSite d;
                    d.contig = ci;
                    d.pos = i;
                    d.type = "INS";
                    d.ref = static_cast<char>(std::toupper(static_cast<unsigned char>(s[i])));
                    d.alt = "+";
                    d.depth = depth;
                    d.altCount = c.ins;
                    d.nearEnd = nearEnd;
                    d.clear = static_cast<double>(c.ins) >= T.disputedClearFraction * depth;
                    D.disputed.push_back(std::move(d));
                }
            }
        }

        // -- depth per contig, and the GC-against-depth curve on windows of the final contigs --
        struct Window { std::size_t contig; int bin; double depth, bases; bool fit; };
        std::vector<Window> windows;
        std::vector<std::size_t> firstWindow(nRec + 1, 0);
        const std::size_t gw = static_cast<std::size_t>(std::max(1, T.gcWindow));
        for (std::size_t ci = 0; ci < nRec; ++ci) {
            firstWindow[ci] = windows.size();
            const ContigAcc& C = A.contig(ci);
            const std::string& s = seqs[ci];
            const std::size_t len = s.size();
            ContigRow& row = D.contigs[ci];
            row.reads = C.reads;
            row.properPairPct = C.paired ? 100.0 * static_cast<double>(C.proper) / static_cast<double>(C.paired) : 0.0;
            row.mateElsewherePct = C.paired ? 100.0 * static_cast<double>(C.mateElsewhere) / static_cast<double>(C.paired) : 0.0;
            if (len == 0) continue;
            std::vector<int32_t> d(C.depth.begin(), C.depth.begin() + static_cast<long>(len));
            double sum = 0;
            for (int32_t v : d) {
                sum += v;
                if (v < 5) ++row.lowDepthBases;
                if (v == 0) ++row.zeroDepthBases;
            }
            row.meanDepth = sum / static_cast<double>(len);
            std::nth_element(d.begin(), d.begin() + static_cast<long>(len / 2), d.end());
            row.medianDepth = d[len / 2];
            if (len < gw) continue;
            const std::size_t nw = len / gw;
            for (std::size_t w = 0; w < nw; ++w) {
                const std::size_t lo = w * len / nw, hi = (w + 1) * len / nw;
                std::size_t gc = 0, acgt = 0;
                double depth = 0;
                for (std::size_t i = lo; i < hi; ++i) {
                    const int b = codeOf(s[i]);
                    if (b < 4) { ++acgt; if (b == 1 || b == 2) ++gc; }
                    depth += C.depth[i];
                }
                if (!acgt) continue;
                windows.push_back({ci, static_cast<int>(std::lround(100.0 * static_cast<double>(gc) / static_cast<double>(acgt))),
                                   depth / static_cast<double>(hi - lo), static_cast<double>(hi - lo),
                                   !opt.gcFitLong || len >= T.gcFitMinLength});
            }
        }
        firstWindow[nRec] = windows.size();
        // v1.8 evaluation-9: the fit rests on the contigs long enough to be single-copy sequence; short contigs
        // (plasmids, IS and rRNA copies) sit at their own depth and bend the curve. With none that long, every window.
        if (opt.gcFitLong) {
            bool anyFit = false;
            for (const Window& w : windows) anyFit = anyFit || w.fit;
            if (!anyFit) for (Window& w : windows) w.fit = true;
            else r.gcFitLong = true;
        }
        std::size_t fitWindows = 0;
        for (const Window& w : windows) fitWindows += w.fit ? 1 : 0;
        r.gcFitWindows = fitWindows;
        gcModel.windows = windows.size();   // gc_windows stays the count of all windows; the fit count is gc_fit_windows
        constexpr int kBins = 101;
        gcModel.factor.assign(kBins, 1.0);
        if (fitWindows > 0) {
            constexpr double kMinBinMass = 20000;   // as the resolver's fit (src/resolve.cpp)
            constexpr int kMaxPool = 4;
            std::vector<std::pair<double, double>> all;
            std::vector<double> mass(kBins, 0.0);
            for (const Window& w : windows) { if (!w.fit) continue; all.emplace_back(w.depth, w.bases); mass[w.bin] += w.bases; }
            gcModel.medianDepth = weightedMedian(all);
            std::vector<double> est(kBins, 0.0);
            std::vector<char> own(kBins, 0);
            if (gcModel.medianDepth > 0) {
                std::vector<std::vector<std::pair<double, double>>> byBin(kBins);
                for (const Window& w : windows) if (w.fit) byBin[w.bin].emplace_back(w.depth / gcModel.medianDepth, w.bases);
                for (int b = 0; b < kBins; ++b) {
                    own[b] = mass[b] >= kMinBinMass;
                    gcModel.measured.resize(kBins, 0);
                    gcModel.measured[b] = own[b];
                    double m = mass[b];
                    int pool = 0;
                    while (m < kMinBinMass && pool < kMaxPool) {
                        ++pool;
                        if (b - pool >= 0) m += mass[b - pool];
                        if (b + pool < kBins) m += mass[b + pool];
                    }
                    if (m < kMinBinMass) continue;
                    std::vector<std::pair<double, double>> pooled;
                    for (int x = std::max(0, b - pool); x <= std::min(kBins - 1, b + pool); ++x)
                        pooled.insert(pooled.end(), byBin[x].begin(), byBin[x].end());
                    if (!pooled.empty()) est[b] = weightedMedian(pooled);
                }
                for (int b = 0; b < kBins; ++b) {
                    if (est[b] > 0) { gcModel.factor[b] = est[b]; continue; }
                    for (int dlt = 1; dlt < kBins; ++dlt) {   // the nearest bin that has an estimate
                        if (b - dlt >= 0 && est[b - dlt] > 0) { gcModel.factor[b] = est[b - dlt]; break; }
                        if (b + dlt < kBins && est[b + dlt] > 0) { gcModel.factor[b] = est[b + dlt]; break; }
                    }
                }
                double lo = 1e300, hi = 0, tot = 0, accMass = 0;
                for (int b = 0; b < kBins; ++b) {
                    tot += mass[b];
                    if (!own[b]) continue;
                    lo = std::min(lo, gcModel.factor[b]);
                    hi = std::max(hi, gcModel.factor[b]);
                }
                gcModel.spread = (hi > 0 && lo > 0 && lo < 1e299) ? hi / lo : 1.0;
                for (int b = 0; b < kBins && tot > 0; ++b) {
                    accMass += mass[b];
                    if (gcModel.p50 < 0 && accMass >= 0.50 * tot) gcModel.p50 = b;
                    if (gcModel.p95 < 0 && accMass >= 0.95 * tot) gcModel.p95 = b;
                }
                gcModel.bias = (gcModel.p50 >= 0 && gcModel.p95 >= 0 && gcModel.factor[gcModel.p50] > 0)
                                   ? gcModel.factor[gcModel.p95] / gcModel.factor[gcModel.p50] : 1.0;
                for (int b = 30; b <= 70; b += 2) {
                    char buf[32];
                    std::snprintf(buf, sizeof buf, "%s%d:%.2f", gcModel.curve.empty() ? "" : ",", b, gcModel.factor[b]);
                    gcModel.curve += buf;
                }
            }
        }
        r.gcBias = gcModel.bias;
        r.gcCurve = gcModel.curve;
        // GC-corrected residual per contig, and steps of it between neighbouring stretches.
        for (std::size_t ci = 0; ci < nRec; ++ci) {
            ContigRow& row = D.contigs[ci];
            if (gcModel.medianDepth <= 0) continue;
            std::vector<double> resid;
            for (std::size_t w = firstWindow[ci]; w < firstWindow[ci + 1]; ++w) {
                const double f = gcModel.factor[windows[w].bin];
                resid.push_back(f > 0 ? windows[w].depth / (gcModel.medianDepth * f) : 0.0);
            }
            if (resid.empty()) {
                const int bin = std::max(0, std::min(kBins - 1, static_cast<int>(std::lround(row.gcPercent))));
                const double f = gcModel.factor[bin];
                row.gcResidual = f > 0 ? row.meanDepth / (gcModel.medianDepth * f) : 0.0;
                continue;
            }
            std::vector<double> sorted = resid;
            std::nth_element(sorted.begin(), sorted.begin() + static_cast<long>(sorted.size() / 2), sorted.end());
            row.gcResidual = sorted[sorted.size() / 2];
            for (std::size_t w = 2; w + 2 <= resid.size(); ++w) {
                const double left = (resid[w - 2] + resid[w - 1]) / 2, right = (resid[w] + resid[w + 1]) / 2;
                if (left <= 0 || right <= 0) continue;
                const double ratio = right / left;
                if (ratio >= T.depthStepRatio || ratio <= 1.0 / T.depthStepRatio) { ++row.depthSteps; ++w; }
            }
            r.coverageDiscontinuities += row.depthSteps;
        }
    } else {
        for (std::size_t j = 0; j < nJunctions; ++j) {
            D.junctions[j].verdict = "UNVERIFIED";
            D.junctions[j].note = "no_read_audit";
        }
    }

    // ---- multi-copy contigs ----
    // A small plasmid or element present in several copies that differ: reads of the other copies are
    // placed on this contig with its allele on one side and leave the other way, which the core veto
    // and the linkage parity read as a misjoin. The contig's depth over the single-copy depth tells
    // them apart; the rows are kept (MULTICOPY) and listed for review, but are no break.
    if (r.readAudit) {
        std::vector<std::pair<double, double>> longDepth;   // (mean depth, length) of the long contigs
        for (std::size_t ci = 0; ci < nRec; ++ci)
            if (seqs[ci].size() >= T.singleCopyMinLength && D.contigs[ci].meanDepth > 0)
                longDepth.emplace_back(D.contigs[ci].meanDepth, static_cast<double>(seqs[ci].size()));
        r.singleCopyDepth = !longDepth.empty() ? weightedMedian(longDepth) : r.sampledDepth;
        if (T.multicopyRatio > 0 && r.singleCopyDepth > 0) {
            for (Junction& J : D.junctions) {
                if ((J.verdict != "REFUTED" && J.verdict != "FLAGGED" && J.verdict != "PARITY_UNKNOWN") ||
                    (J.kind != "core" && J.kind != "link" && J.kind != "linkage" && J.kind != "arm" && J.kind != "composite")) continue;
                if (D.contigs[J.contig].meanDepth < T.multicopyRatio * r.singleCopyDepth) continue;
                if (J.verdict == "REFUTED" && J.kind == "linkage" && r.linkageBreaks > 0) --r.linkageBreaks;
                else if (J.verdict == "FLAGGED" && r.linkageFlagged > 0) --r.linkageFlagged;
                else if (J.verdict == "PARITY_UNKNOWN" && r.linkageParityUnknown > 0) --r.linkageParityUnknown;
                J.verdict = "MULTICOPY";
                J.note += ";multicopy_variant:depth=" + num(D.contigs[J.contig].meanDepth / r.singleCopyDepth, 2) + "x_single_copy";
                ++r.multicopyRows;
            }
        }
    }

    // ---- totals, per contig and for the run ----
    std::vector<std::vector<std::size_t>> cutsRefuted(nRec), cutsStrict(nRec);
    std::vector<std::pair<std::size_t, std::pair<std::size_t, std::size_t>>> refutedSpans;   // (contig, [start, end])
    // v1.8 evaluation-5/-6: a REFUTED composite row whose window a REFUTED link, core or linkage row already covers
    // is the same finding seen over more unitigs: it is noted, not counted and not cut again.
    auto coveredByOtherRefuted = [&](const Junction& C) {
        for (const Junction& O : D.junctions) {
            if (&O == &C || O.contig != C.contig || O.verdict != "REFUTED" || O.kind == "arm" || O.kind == "composite") continue;
            if (O.start < C.end && C.start < std::max(O.end, O.start + 1)) return true;
        }
        return false;
    };
    for (Junction& J : D.junctions) {
        ContigRow& row = D.contigs[J.contig];
        const bool junction = J.kind == "link" || J.kind == "core";
        if ((J.kind == "arm" || J.kind == "composite") && J.verdict == "REFUTED" && coveredByOtherRefuted(J)) {
            J.note += ";also_refuted_by_a_member_row";
            ++r.compositeRows;
            continue;
        }
        if (J.verdict == "MULTICOPY") {
            continue;   // reported as a review reason, never as a break and never a cut
        } else if (J.verdict == "ALT" && junction) {
            ++r.alternativeClusters;   // a mis-phased arm inside an even mosaic: counted with the alternatives
            ++row.alternatives;
            ++r.junctions;
            ++row.junctions;
            if (J.core) { ++r.cores; ++row.cores; if (J.flow == "shared") ++r.sharedCores; } else { ++r.links; }
            continue;
        } else if (junction) {
            ++r.junctions;
            ++row.junctions;
            if (J.core) {
                ++r.cores;
                ++row.cores;
                if (J.flow == "shared") ++r.sharedCores;
            } else {
                ++r.links;
            }
            if (J.verdict == "VERIFIED") { ++r.verified; ++row.verified; }
            else if (J.verdict == "REFUTED") { ++r.refuted; ++row.refuted; }
            else {
                ++r.unverified;
                ++row.unverified;
                if (J.core) {
                    ++r.unverifiedCores;
                    if (J.note == "shared_core_unspanned") ++r.suspectCores;
                    cutsStrict[J.contig].push_back(J.cut);
                }
            }
        } else if (J.kind == "arm" || J.kind == "composite") {
            ++r.compositeRows;
            if (J.verdict == "REFUTED") { ++r.refuted; ++row.refuted; }
        } else if (J.verdict == "FLAGGED" || J.verdict == "PARITY_UNKNOWN") {
            // a linkage hit that is no break (R10) or whose parity is not measured: a review reason, never a cut
        } else if (J.verdict == "REFUTED") {
            ++r.breakpoints;
            ++row.breakpoints;
        } else {
            ++r.alternativeClusters;
            ++row.alternatives;
        }
        if (J.verdict == "REFUTED") {
            cutsRefuted[J.contig].push_back(J.cut);
            cutsStrict[J.contig].push_back(J.cut);
            refutedSpans.push_back({J.contig, {J.start, J.end}});
        }
    }
    // Distinct loci: REFUTED rows of one contig whose windows overlap or lie within linkGroupGap are one event.
    {
        ::steady::sort(refutedSpans.begin(), refutedSpans.end());
        std::size_t curContig = static_cast<std::size_t>(-1), curEnd = 0;
        for (const auto& sp : refutedSpans) {
            if (sp.first == curContig && sp.second.first <= curEnd + static_cast<std::size_t>(std::max(0, T.linkGroupGap))) {
                curEnd = std::max(curEnd, sp.second.second);
            } else {
                ++r.refutedEvents;
                curContig = sp.first;
                curEnd = sp.second.second;
            }
        }
    }
    // ---- v1.8 evaluation-7: rows merged into events (one locus, however many rows and layers saw it) ----
    if (opt.events && r.readAudit) {
        auto rankOf = [](const Junction& J) {
            if (J.verdict == "REFUTED") return 6;
            if (J.verdict == "FLAGGED") return 5;
            if (J.verdict == "PARITY_UNKNOWN") return 4;
            if (J.verdict == "MULTICOPY") return 3;
            if (J.verdict == "ALT" && J.kind != "clip") return 2;   // a mosaic whose ends agree, a mis-phased arm
            if (J.verdict == "UNVERIFIED" && J.note == "shared_core_unspanned") return 1;
            return 0;
        };
        std::vector<std::size_t> idx;
        for (std::size_t j = 0; j < D.junctions.size(); ++j) if (rankOf(D.junctions[j]) > 0) idx.push_back(j);
        ::steady::sort(idx.begin(), idx.end(), [&](std::size_t x, std::size_t y) {
            const Junction &a = D.junctions[x], &b = D.junctions[y];
            if (a.contig != b.contig) return a.contig < b.contig;
            if (a.start != b.start) return a.start < b.start;
            return a.end < b.end;
        });
        const char* verdictOfRank[] = {"", "UNVERIFIED", "ALT", "MULTICOPY", "PARITY_UNKNOWN", "FLAGGED", "REFUTED"};
        std::size_t g = 0;
        while (g < idx.size()) {
            Event E;
            const Junction& first = D.junctions[idx[g]];
            E.id = static_cast<int>(D.events.size()) + 1;
            E.contig = first.contig;
            E.start = first.start;
            E.end = std::max(first.end, first.start + 1);
            std::size_t h = g;
            int best = -1;
            const Junction* winner = nullptr;
            std::vector<std::string> kinds, notes;
            for (; h < idx.size(); ++h) {
                Junction& J = D.junctions[idx[h]];
                if (J.contig != E.contig || (h > g && J.start >= E.end + T.eventGap)) break;
                E.end = std::max(E.end, std::max(J.end, J.start + 1));
                J.event = E.id;
                ++E.rows;
                if (std::find(kinds.begin(), kinds.end(), J.kind) == kinds.end()) kinds.push_back(J.kind);
                if (std::find(notes.begin(), notes.end(), J.note) == notes.end()) notes.push_back(J.note);
                const int rk = rankOf(J);
                if (rk > best || (rk == best && winner && J.pa + J.ap > winner->pa + winner->ap)) { best = rk; winner = &J; }
            }
            ::steady::sort(kinds.begin(), kinds.end());
            for (std::size_t x = 0; x < kinds.size(); ++x) E.kinds += (x ? "+" : "") + kinds[x];
            E.verdict = verdictOfRank[best];
            E.cut = winner ? winner->cut : (E.start + E.end) / 2;
            if (winner) { E.segments = winner->segments; E.pp = winner->pairSpan; E.pa = winner->pa; E.ap = winner->ap; }
            for (std::size_t x = 0; x < notes.size() && x < 4; ++x) E.note += (x ? " | " : "") + notes[x];
            if (E.verdict == "REFUTED") ++r.eventsRefuted;
            else if (E.verdict == "FLAGGED") ++r.eventsFlagged;
            D.events.push_back(std::move(E));
            g = h;
        }
        r.events = D.events.size();
    }
    std::size_t disputedInner = 0;
    for (const DisputedSite& d : D.disputed) {
        ++r.disputedSites;
        ++D.contigs[d.contig].disputed;
        if (d.type == "SNP") ++r.disputedSnp; else ++r.disputedIndel;
        if (d.nearEnd) { ++r.disputedNearEnds; ++D.contigs[d.contig].disputedNearEnds; }
        if (d.clear) {
            ++r.disputedClear;
            if (!d.nearEnd) { ++disputedInner; ++D.contigs[d.contig].disputedClear; }
        }
    }
    if (r.readAudit) {
        auto cutN50 = [&](std::vector<std::vector<std::size_t>>& cuts) {
            std::vector<std::size_t> pieces;
            for (std::size_t ci = 0; ci < nRec; ++ci) {
                std::vector<std::size_t>& c = cuts[ci];
                ::steady::sort(c.begin(), c.end());
                c.erase(std::unique(c.begin(), c.end()), c.end());
                std::size_t from = 0;
                for (std::size_t cut : c) {
                    if (cut <= from || cut >= seqs[ci].size()) continue;
                    pieces.push_back(cut - from);
                    from = cut;
                }
                pieces.push_back(seqs[ci].size() - from);
            }
            return n50Of(pieces);
        };
        r.readSupportedN50 = cutN50(cutsRefuted);
        r.readSupportedN50Strict = cutN50(cutsStrict);
    }

    // ---- the integrity verdict ----
    // SUSPECT: a REFUTED junction or clip row. REVIEW: nothing refuted, but something a person
    // should look at. PASS: neither. Without a read audit there is no verdict at all.
    const double disputedBudget = T.disputedPer100kb * static_cast<double>(totalLen) / 100000.0;
    if (r.readAudit) {
        if (r.refuted > 0)
            r.verdictReasons.push_back(std::to_string(r.refuted) + " junction(s) REFUTED by the reads" +
                                       (r.refutedEvents > 0 ? " (" + std::to_string(r.refutedEvents) + " distinct locus/loci with the linkage rows)" : std::string()));
        if (r.breakpoints > r.linkageBreaks)
            r.verdictReasons.push_back(std::to_string(r.breakpoints - r.linkageBreaks) + " breakpoint(s): a clip cluster no read or fragment crosses");
        if (r.linkageBreaks > 0)
            r.verdictReasons.push_back(std::to_string(r.linkageBreaks) + " linkage break(s): no read pair carries the contig's alleles at neighbouring copy-distinguishing sites");
        // SUSPECT rests on what was found, not on a layer that could not run (a failed linkage pass is a REVIEW reason).
        const bool suspect = r.refuted > 0 || r.breakpoints > 0 || r.linkageBreaks > 0;
        if (!linkScanError.empty()) r.verdictReasons.push_back(linkScanError);
        if (r.multicopyRows > 0)
            r.verdictReasons.push_back(std::to_string(r.multicopyRows) + " row(s) on multi-copy contigs whose copies differ (depth at least " +
                                       num(T.multicopyRatio, 1) + "x the single-copy depth " + num(r.singleCopyDepth, 1) + "): flagged for review, not cut");
        if (r.linkageFlagged > 0)
            r.verdictReasons.push_back(std::to_string(r.linkageFlagged) + " linkage row(s) flagged and not cut: not every census R10 break condition holds, or the allele sites at the window edges contradict (or, for an inconclusive junction, show) a break");
        if (r.linkageParityUnknown > 0)
            r.verdictReasons.push_back(std::to_string(r.linkageParityUnknown) + " linkage hit(s) whose parity is unknown: a step of the stretch had no informative pairs");
        if (r.linkageUnmeasured > 0 && r.linkageBreaks > 0)
            r.verdictReasons.push_back(std::to_string(r.linkageUnmeasured) + " linkage step(s) had no informative pairs: parity of those stretches is not fully measured");
        if (r.suspectCores > 0)
            r.verdictReasons.push_back(std::to_string(r.suspectCores) + " shared core(s) crossed with clips on both edges and no spanning read or fragment");
        if (static_cast<double>(disputedInner) > std::max(1.0, disputedBudget))
            r.verdictReasons.push_back(std::to_string(disputedInner) + " sites where at least " +
                                       num(100.0 * T.disputedClearFraction, 0) + "% of the reads carry another base, away from contig ends (more than " +
                                       num(T.disputedPer100kb, 1) + " per 100 kb)");
        if (r.mappedPct < T.minMappedPct)
            r.verdictReasons.push_back("only " + num(r.mappedPct, 2) + "% of the sampled reads map to the contigs");
        if (kmer.available && kmer.alarm) r.verdictReasons.push_back("the k-mer self-check raised its lost-replicon alarm");
        if (kmer.available && kmer.completeness < T.minCompleteness)
            r.verdictReasons.push_back("k-mer completeness " + num(kmer.completeness, 4) + " is below " + num(T.minCompleteness, 2));
        r.verdict = suspect ? "SUSPECT" : (r.verdictReasons.empty() ? "PASS" : "REVIEW");
        for (std::size_t ci = 0; ci < nRec; ++ci) {
            ContigRow& row = D.contigs[ci];
            const std::size_t inner = row.disputedClear;
            if (row.refuted > 0 || row.breakpoints > 0) row.status = "SUSPECT";
            else if (static_cast<double>(inner) > std::max(1.0, T.disputedPer100kb * static_cast<double>(row.length) / 100000.0)) row.status = "REVIEW";
            else row.status = "PASS";
        }
        for (const Junction& J : D.junctions) {
            const bool reviewRow = (J.verdict == "UNVERIFIED" && J.note == "shared_core_unspanned") ||
                                   J.verdict == "FLAGGED" || J.verdict == "PARITY_UNKNOWN";   // a review reason on the contig
            if (reviewRow && D.contigs[J.contig].status == "PASS")
                D.contigs[J.contig].status = "REVIEW";
        }
    }

    // ---- findings: one line each, with the contig, the coordinates and the GFA segments ----
    constexpr std::size_t kMaxFindings = 200;
    std::size_t findingsLeftOut = 0;
    if (opt.events) {   // one line per event (evaluation-7): the rows of a locus are not listed again
        for (const Event& E : D.events) {
            if (E.verdict != "REFUTED" && E.verdict != "FLAGGED" && E.verdict != "PARITY_UNKNOWN" && E.verdict != "UNVERIFIED") continue;
            if (r.findings.size() >= kMaxFindings) { ++findingsLeftOut; continue; }
            r.findings.push_back("EVENT " + E.verdict + " " + firstWord(names[E.contig]) + ":" + std::to_string(E.start + 1) + "-" +
                                 std::to_string(E.end) + " segments " + (E.segments.empty() ? "." : E.segments) + ": " +
                                 std::to_string(E.rows) + " row(s) [" + E.kinds + "], pair span " + std::to_string(E.pp) +
                                 ", enter-with/leave-other " + std::to_string(E.pa) + ", enter-other/leave-with " + std::to_string(E.ap) +
                                 "; " + E.note);
        }
        for (const Junction& J : D.junctions) {
            const bool suspectCore = J.verdict == "UNVERIFIED" && J.note == "shared_core_unspanned";
            if (J.event == 0 || (J.verdict != "REFUTED" && J.verdict != "FLAGGED" && J.verdict != "PARITY_UNKNOWN" && !suspectCore)) continue;
            for (const std::string& id : J.segmentIds)
                if (std::find(r.highlightSegments.begin(), r.highlightSegments.end(), id) == r.highlightSegments.end())
                    r.highlightSegments.push_back(id);
        }
    }
    for (const Junction& J : D.junctions) {
        if (opt.events) break;
        const bool refuted = J.verdict == "REFUTED" || J.verdict == "FLAGGED" || J.verdict == "PARITY_UNKNOWN";
        const bool suspectCore = J.verdict == "UNVERIFIED" && J.note == "shared_core_unspanned";
        if (!refuted && !suspectCore) continue;
        if (r.findings.size() >= kMaxFindings) { ++findingsLeftOut; continue; }
        std::string f = J.verdict + " " + J.kind + " " + firstWord(names[J.contig]) + ":" + std::to_string(J.start + 1) + "-" +
                        std::to_string(std::max(J.end, J.start + 1)) + " segments " + (J.segments.empty() ? "." : J.segments) +
                        ": span " + std::to_string(J.span) + " (expected " + num(J.controlSpan, 1) + "), pair span " +
                        std::to_string(J.pairSpan) + " (expected " + num(J.controlPair, 1) + "), enter-with/leave-other " +
                        std::to_string(J.pa) + ", enter-other/leave-with " + std::to_string(J.ap) + ", clips " +
                        std::to_string(J.clipLeft) + " left " + std::to_string(J.clipRight) + " right; " + J.note;
        r.findings.push_back(std::move(f));
        for (const std::string& id : J.segmentIds) {
            if (std::find(r.highlightSegments.begin(), r.highlightSegments.end(), id) == r.highlightSegments.end())
                r.highlightSegments.push_back(id);
        }
    }
    if (findingsLeftOut > 0) r.findings.push_back("(" + std::to_string(findingsLeftOut) + " more in evaluation.junctions.tsv)");

    // ---- evaluation.tsv: the run-level numbers ----
    auto put = [&](const std::string& k, const std::string& v) { D.summary.emplace_back(k, v); };
    put("verdict", r.verdict.empty() ? "." : r.verdict);
    put("read_audit", r.readAudit ? "1" : "0");
    put("read_audit_note", r.readAudit ? "." : r.readAuditNote);
    put("mapper", r.readAudit ? mapRun.source : (opt.mapper.empty() ? "." : opt.mapper));
    put("records", std::to_string(nRec));
    put("total_length", std::to_string(totalLen));
    put("n50", std::to_string(r.n50));
    put("records_with_path", std::to_string(r.recordsWithPath));
    const std::string junctionsNa = (opt.graphNa && !(haveGraph && r.recordsWithPath > 0)) ? "n/a" : "";
    put("junctions", junctionsNa.empty() ? std::to_string(r.junctions) : junctionsNa);
    put("links", junctionsNa.empty() ? std::to_string(r.links) : junctionsNa);
    put("cores", junctionsNa.empty() ? std::to_string(r.cores) : junctionsNa);
    put("shared_cores", junctionsNa.empty() ? std::to_string(r.sharedCores) : junctionsNa);
    put("join_ledger_rows", ledgerInfo.available ? std::to_string(ledgerInfo.rows) : ".");
    put("join_ledger_accepted", ledgerInfo.available ? std::to_string(ledgerInfo.accepted) : ".");
    put("join_ledger_matched", ledgerInfo.available ? std::to_string(ledgerInfo.matched) : ".");
    put("junctions_with_join", ledgerInfo.available ? std::to_string(ledgerInfo.junctionsLabelled) : ".");
    r.graphUsed = haveGraph && r.recordsWithPath > 0;
    const bool graphNa = opt.graphNa && !r.graphUsed;   // evaluation-8: nothing was checked at junctions, so there is no count
    if (r.readAudit) {
        const ReadAudit& A = *audit;
        put("verified", graphNa ? "n/a" : std::to_string(r.verified));
        put("unverified", graphNa ? "n/a" : std::to_string(r.unverified));
        put("refuted", graphNa ? "n/a" : std::to_string(r.refuted));
        put("unverified_cores", std::to_string(r.unverifiedCores));
        put("shared_cores_unspanned", std::to_string(r.suspectCores));
        put("breakpoints", std::to_string(r.breakpoints));
        put("refuted_events", std::to_string(r.refutedEvents));
        put("multicopy_rows", std::to_string(r.multicopyRows));
        put("single_copy_depth", num(r.singleCopyDepth, 2));
        put("junction_layer", r.recordsWithPath > 0 ? "yes" : "no_graph");   // refuted counts exclude the core and link layers when no_graph
        put("linkage_unmeasured_steps", std::to_string(r.linkageUnmeasured));
        if (opt.linkAll || opt.parityUnknown || opt.r10) {
            put("linkage_fraction", num(r.linkageFraction, 4));
            put("linkage_flagged", std::to_string(r.linkageFlagged));
            put("linkage_parity_unknown", std::to_string(r.linkageParityUnknown));
        }
        if (opt.arms || opt.composite) put("composite_rows", std::to_string(r.compositeRows));
        if (opt.events) {
            put("events", std::to_string(r.events));
            put("events_refuted", std::to_string(r.eventsRefuted));
            put("events_flagged", std::to_string(r.eventsFlagged));
        }
        if (opt.graphNa) put("graph_used", r.graphUsed ? "1" : "0");
        if (opt.gcFitLong) put("gc_fit_windows", std::to_string(r.gcFitWindows) + (r.gcFitLong ? ":contigs_at_least_" + std::to_string(T.gcFitMinLength) + "_bp" : ":all_contigs"));
    put("linkage_scan", r.linkageRan ? "1" : "0");
    put("linkage_stretches", std::to_string(r.linkageStretches));
    put("linkage_breaks", std::to_string(r.linkageBreaks));
    put("linkage_mosaics", std::to_string(r.linkageMosaics));
        put("alternative_clip_clusters", std::to_string(r.alternativeClusters));
        put("read_supported_n50", std::to_string(r.readSupportedN50));
        put("read_supported_n50_strict", std::to_string(r.readSupportedN50Strict));
        put("disputed_sites", std::to_string(r.disputedSites));
        put("disputed_snp", std::to_string(r.disputedSnp));
        put("disputed_indel", std::to_string(r.disputedIndel));
        put("disputed_near_ends", std::to_string(r.disputedNearEnds));
        put("disputed_clear", std::to_string(r.disputedClear));
        put("disputed_clear_away_from_ends", std::to_string(disputedInner));
        put("disputed_per_100kb", num(totalLen ? 100000.0 * static_cast<double>(r.disputedSites) / static_cast<double>(totalLen) : 0.0, 3));
        put("reads", std::to_string(A.reads));
        put("reads_mapped_pct", num(r.mappedPct, 2));
        put("reads_properly_paired_pct", num(r.properPairPct, 2));
        put("sampled_fraction", num(r.sampledFraction, 4));
        put("sampled_depth", num(r.sampledDepth, 2));
        put("library_depth_estimate", num(mapRun.fullDepth, 1));
        put("insert_median", std::to_string(insertMedian));
        put("anchor", std::to_string(A.anchor()));
        put("sam_records", std::to_string(A.records));
        put("sam_malformed", std::to_string(A.malformed));
        put("sam_unknown_reference", std::to_string(A.unknownReference));
        put("coverage_discontinuities", std::to_string(r.coverageDiscontinuities));
        put("gc_windows", std::to_string(gcModel.windows));
        put("gc_median_depth", num(gcModel.medianDepth, 2));
        put("gc_bias", num(gcModel.bias, 2));
        put("gc_spread", num(gcModel.spread, 2));
        put("gc_p50", std::to_string(gcModel.p50));
        put("gc_p95", std::to_string(gcModel.p95));
        put("gc_curve", gcModel.curve.empty() ? "." : gcModel.curve);
        put("mapping_seconds", num(mapRun.seconds, 1));
    }
    put("kmer_self_check", kmer.available ? "1" : "0");
    if (kmer.available) {
        put("kmer_completeness", num(kmer.completeness, 5));
        put("kmer_qv", num(kmer.qv, 2));
        put("kmer_missing_bp_gt10x", std::to_string(kmer.missingGt10x));
        put("kmer_lost_replicon_alarm", kmer.alarm ? "1" : "0");
    }

    // ---- the files ----
    if (opt.writeFiles && !in.outDir.empty()) {
        std::string t;
        t = "key\tvalue\n";
        for (const auto& kv : D.summary) t += kv.first + "\t" + tsvText(kv.second) + "\n";
        if (writeTsv(in.outDir + "/evaluation.tsv", t)) r.filesWritten.push_back("evaluation.tsv");

        t = "contig\tlength\tgc\tpath\tjunctions\tcores\tverified\tunverified\trefuted\tbreakpoints\talt_clusters\t"
            "disputed\tdisputed_near_ends\tdisputed_clear\tmean_depth\tmedian_depth\tgc_residual\tlow_depth_bp\tzero_depth_bp\t"
            "reads\tproper_pair_pct\tmate_elsewhere_pct\tdepth_steps\tstatus\n";
        for (const ContigRow& c : D.contigs) {
            t += tsvText(c.name) + "\t" + std::to_string(c.length) + "\t" + num(c.gcPercent, 2) + "\t" + (c.hasPath ? "1" : "0") +
                 "\t" + std::to_string(c.junctions) + "\t" + std::to_string(c.cores);
            if (r.readAudit) {
                t += "\t" + std::to_string(c.verified) + "\t" + std::to_string(c.unverified) + "\t" + std::to_string(c.refuted) +
                     "\t" + std::to_string(c.breakpoints) + "\t" + std::to_string(c.alternatives) + "\t" + std::to_string(c.disputed) +
                     "\t" + std::to_string(c.disputedNearEnds) + "\t" + std::to_string(c.disputedClear) + "\t" + num(c.meanDepth, 2) + "\t" + num(c.medianDepth, 0) +
                     "\t" + num(c.gcResidual, 3) + "\t" + std::to_string(c.lowDepthBases) + "\t" + std::to_string(c.zeroDepthBases) +
                     "\t" + std::to_string(c.reads) + "\t" + num(c.properPairPct, 2) + "\t" + num(c.mateElsewherePct, 2) +
                     "\t" + std::to_string(c.depthSteps) + "\t" + c.status + "\n";
            } else {
                t += "\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\n";
            }
        }
        if (writeTsv(in.outDir + "/evaluation.contigs.tsv", t)) r.filesWritten.push_back("evaluation.contigs.tsv");

        t = "contig\tjunction\tkind\tstart\tend\tcut\tsegments\tcore\tin_deg\tout_deg\tcore_len\tkdepth_prev\tkdepth_core\t"
            "kdepth_next\tflow_in\tflow_out\tflow\tjoin_kind\tjoin_pairs_from\tjoin_pairs_to\tjoin_rival_pairs\t"
            "join_thread_reads\tjoin_split\tspan\tpair_span\tpa\tap\taa\tclip_left\tclip_right\tclip_frac\tcontrol_span\t"
            "control_pair\tdepth_left\tdepth_right\tverdict\tnote" + std::string(opt.events ? "\tevent" : "") + "\n";
        for (const Junction& J : D.junctions) {
            const bool graphRow = J.kind == "link" || J.kind == "core" || J.kind == "arm" || J.kind == "composite";
            t += tsvText(names[J.contig]) + "\t" + std::to_string(J.index) + "\t" + J.kind + "\t" + std::to_string(J.start) + "\t" +
                 std::to_string(J.end) + "\t" + std::to_string(J.cut) + "\t" + tsvText(J.segments) + "\t" + (J.core ? "1" : "0");
            if (graphRow) {
                t += "\t" + std::to_string(J.inDeg) + "\t" + std::to_string(J.outDeg) + "\t" + (J.core ? std::to_string(J.coreLen) : ".") +
                     "\t" + num(J.depthPrev, 2) + "\t" + (J.core ? num(J.depthCore, 2) : ".") + "\t" + num(J.depthNext, 2) +
                     "\t" + (J.core ? num(J.flowIn, 3) : ".") + "\t" + (J.core ? num(J.flowOut, 3) : ".") + "\t" + tsvText(J.flow);
            } else {
                t += std::string("\t.\t.\t") + ((J.kind == "clipcore" || J.kind == "linkage") ? std::to_string(J.coreLen) : ".") + "\t.\t.\t.\t.\t.\t.";
            }
            if (J.hasJoin) {
                t += "\t" + tsvText(J.joinKind) + "\t" + numOrDot(J.joinPairsFrom, 1) + "\t" + numOrDot(J.joinPairsTo, 1) + "\t" +
                     numOrDot(J.joinRivalPairs, 1) + "\t" + (J.joinThreadReads < 0 ? "." : std::to_string(J.joinThreadReads)) +
                     "\t" + tsvText(J.joinSplit);
            } else {
                t += "\t.\t.\t.\t.\t.\t.";
            }
            if (r.readAudit) {
                t += "\t" + std::to_string(J.span) + "\t" + std::to_string(J.pairSpan) + "\t" + std::to_string(J.pa) + "\t" +
                     std::to_string(J.ap) + "\t" + std::to_string(J.aa) + "\t" + std::to_string(J.clipLeft) + "\t" +
                     std::to_string(J.clipRight) + "\t" + num(J.clipFraction, 3) + "\t" + num(J.controlSpan, 1) + "\t" +
                     num(J.controlPair, 1) + "\t" + numOrDot(J.depthLeft, 1) + "\t" + numOrDot(J.depthRight, 1);
            } else {
                t += "\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.";
            }
            t += "\t" + tsvText(J.verdict) + "\t" + tsvText(J.note) + (opt.events ? "\t" + (J.event ? std::to_string(J.event) : std::string(".")) : std::string()) + "\n";
        }
        if (writeTsv(in.outDir + "/evaluation.junctions.tsv", t)) r.filesWritten.push_back("evaluation.junctions.tsv");

        t = "contig\tpos\ttype\tlength\tref\talt\tdepth\talt_count\talt_fraction\tnear_end\tclass\n";
        for (const DisputedSite& d : D.disputed) {
            t += tsvText(names[d.contig]) + "\t" + std::to_string(d.pos + 1) + "\t" + d.type + "\t" + std::to_string(d.length) + "\t" +
                 std::string(1, d.ref) + "\t" + d.alt + "\t" + std::to_string(d.depth) + "\t" + std::to_string(d.altCount) + "\t" +
                 num(d.depth ? static_cast<double>(d.altCount) / d.depth : 0.0, 3) + "\t" + (d.nearEnd ? "1" : "0") + "\t" +
                 (d.clear ? "clear" : "mixed") + "\n";
        }
        if (writeTsv(in.outDir + "/evaluation.disputed.tsv", t)) r.filesWritten.push_back("evaluation.disputed.tsv");

        if (opt.events) {
            t = "event\tcontig\tstart\tend\tcut\trows\tkinds\tverdict\tsegments\tpair_span\tpa\tap\tnote\n";
            for (const Event& E : D.events)
                t += std::to_string(E.id) + "\t" + tsvText(names[E.contig]) + "\t" + std::to_string(E.start + 1) + "\t" +
                     std::to_string(E.end) + "\t" + std::to_string(E.cut) + "\t" + std::to_string(E.rows) + "\t" + E.kinds + "\t" +
                     E.verdict + "\t" + tsvText(E.segments.empty() ? std::string(".") : E.segments) + "\t" + std::to_string(E.pp) + "\t" +
                     std::to_string(E.pa) + "\t" + std::to_string(E.ap) + "\t" + tsvText(E.note) + "\n";
            if (writeTsv(in.outDir + "/evaluation.events.tsv", t)) r.filesWritten.push_back("evaluation.events.tsv");
        }
        if ((opt.parityUnknown || opt.arms) && r.linkageRan) {
            t = "contig\tstretch_from\tstretch_to\tsite_from\tsite_to\tkind_from\tkind_to\trr\tra\tar\taa\tstatus\n";
            for (const LinkStep& st : linkSteps)
                t += tsvText(names[st.contig]) + "\t" + std::to_string(st.stretchFrom + 1) + "\t" + std::to_string(st.stretchTo + 1) + "\t" +
                     std::to_string(st.posFrom + 1) + "\t" + std::to_string(st.posTo + 1) + "\t" + std::string(1, st.kindFrom) + "\t" +
                     std::string(1, st.kindTo) + "\t" + std::to_string(st.rr) + "\t" + std::to_string(st.ra) + "\t" +
                     std::to_string(st.ar) + "\t" + std::to_string(st.aa) + "\t" + st.status + "\n";
            if (writeTsv(in.outDir + "/evaluation.linkage.tsv", t)) r.filesWritten.push_back("evaluation.linkage.tsv");
        }
    }

    r.seconds = timer.elapsed();

    // ---- report.json ----
    std::vector<std::string> layers = {"G"};
    if (ledgerInfo.available) layers.push_back("J");
    if (kmer.available) layers.push_back("K");
    if (r.readAudit) layers.push_back("R");
    p2::JsonObj readAudit;
    readAudit.b("ran", r.readAudit).str("mapper", r.mapper).str("note", r.readAuditNote);
    if (r.readAudit) {
        readAudit.str("source", mapRun.source)
            .u("reads", audit->reads)
            .num("mapped_pct", r.mappedPct, 2)
            .num("proper_pair_pct", r.properPairPct, 2)
            .num("sampled_fraction", r.sampledFraction, 4)
            .num("sampled_depth", r.sampledDepth, 2)
            .num("library_depth_estimate", mapRun.fullDepth, 1)
            .u("insert_median", insertMedian)
            .i("anchor", audit->anchor())
            .num("seconds", mapRun.seconds, 1);
    }
    p2::JsonObj gcJson;
    gcJson.u("windows", gcModel.windows).num("median_depth", gcModel.medianDepth, 2).num("gc_bias", gcModel.bias, 2)
        .num("spread", gcModel.spread, 2).i("gc_p50", gcModel.p50).i("gc_p95", gcModel.p95).str("curve", gcModel.curve);
    p2::JsonObj kmerJson;
    kmerJson.b("available", kmer.available);
    if (kmer.available) {
        kmerJson.num("completeness", kmer.completeness, 5).num("qv", kmer.qv, 2).u("missing_bp_gt10x", kmer.missingGt10x)
            .b("lost_replicon_alarm", kmer.alarm);
    }
    p2::JsonObj ledgerJson;
    ledgerJson.b("available", ledgerInfo.available).u("rows", ledgerInfo.rows).u("accepted", ledgerInfo.accepted)
        .u("matched", ledgerInfo.matched).u("junctions_labelled", ledgerInfo.junctionsLabelled).u("dropped", ledgerInfo.dropped);
    // Structured findings (v1.8 WP-E part B): the rows a reader should look at first, each with the
    // contig, the 1-based coordinates and the GFA segment ids. REFUTED rows first, then FLAGGED and PARITY_UNKNOWN rows, then unverified
    // cores that were crossed with clips on both edges and nothing spanning.
    std::string topFindings = "[";
    {
        constexpr std::size_t kTop = 50;
        std::size_t emitted = 0;
        for (int pass = 0; pass < 3; ++pass) {
            for (const Junction& J : D.junctions) {
                const bool refuted = J.verdict == "REFUTED";
                const bool flagged = J.verdict == "FLAGGED" || J.verdict == "PARITY_UNKNOWN";
                const bool suspectCore = J.verdict == "UNVERIFIED" && J.note == "shared_core_unspanned";
                if (pass == 0 ? !refuted : (pass == 1 ? !flagged : !suspectCore)) continue;
                if (emitted >= kTop) break;
                p2::JsonObj o;
                o.str("verdict", J.verdict).str("kind", J.kind).str("contig", firstWord(names[J.contig]))
                    .u("start", J.start + 1).u("end", std::max(J.end, J.start + 1))
                    .str("segments", J.segments).raw("segment_ids", jsonStrings(J.segmentIds))
                    .u("span", J.span).u("pair_span", J.pairSpan).u("pa", J.pa).u("ap", J.ap)
                    .u("clips_left", J.clipLeft).u("clips_right", J.clipRight).str("note", J.note);
                topFindings += (emitted ? ", " : "") + o.done();
                ++emitted;
            }
        }
    }
    topFindings += "]";
    // GC against read depth, as numbers: [[gc_percent, depth_factor], ...]
    std::string gcPoints = "[";
    {
        bool first = true;
        for (int b = 25; b <= 75 && b < static_cast<int>(gcModel.factor.size()); ++b) {   // bins without their own mass are pooled or extrapolated: see extrapolated_gc
            if (gcModel.windows == 0) break;
            const double f = gcModel.factor[b];
            if (f <= 0) continue;
            gcPoints += (first ? "[" : ", [") + std::to_string(b) + ", " + num(f, 3) + "]";
            first = false;
        }
    }
    gcPoints += "]";
    gcJson.raw("points", gcPoints);
    std::string gcExtra = "[";
    for (int b = 25; b <= 75 && b < static_cast<int>(gcModel.measured.size()); ++b)
        if (gcModel.windows > 0 && gcModel.factor[b] > 0 && !gcModel.measured[b]) gcExtra += (gcExtra.size() > 1 ? ", " : "") + std::to_string(b);
    gcExtra += "]";
    gcJson.raw("extrapolated_gc", gcExtra);
    p2::JsonObj js;
    // "enabled", "implemented" and "verdict" lead, in this order: the runner reads them by position.
    js.b("enabled", true)
        .b("implemented", true)
        .str("verdict", r.verdict)
        .raw("verdict_reasons", jsonStrings(r.verdictReasons))
        .raw("layers", jsonStrings(layers))
        .raw("read_audit", readAudit.done())
        .u("records", nRec)
        .u("records_with_path", r.recordsWithPath)
        .b("graph", haveGraph);
    // evaluation-8: with no graph the junction layer did not run, and its counts are null, not zero.
    {
        const bool na = opt.graphNa && !r.graphUsed;
        auto count = [&](const char* key, std::size_t v) { if (na) js.raw(key, "null"); else js.u(key, v); };
        count("junctions", r.junctions);
        count("links", r.links);
        count("cores", r.cores);
        count("shared_cores", r.sharedCores);
        count("verified", r.verified);
        count("unverified", r.unverified);
        count("refuted", r.refuted);
    }
    js.u("unverified_cores", r.unverifiedCores)
        .u("shared_cores_unspanned", r.suspectCores)
        .u("breakpoints", r.breakpoints)
        .u("refuted_events", r.refutedEvents)
        .u("multicopy_rows", r.multicopyRows)
        .num("single_copy_depth", r.singleCopyDepth, 2)
        .u("linkage_unmeasured_steps", r.linkageUnmeasured)
        .u("linkage_breaks", r.linkageBreaks)
        .u("linkage_mosaics", r.linkageMosaics)
        .u("alternative_clip_clusters", r.alternativeClusters)
        .u("disputed_sites", r.disputedSites)
        .u("disputed_snp", r.disputedSnp)
        .u("disputed_indel", r.disputedIndel)
        .u("disputed_near_ends", r.disputedNearEnds)
        .u("disputed_clear", r.disputedClear)
        .u("coverage_discontinuities", r.coverageDiscontinuities)
        .u("n50", r.n50)
        .u("read_supported_n50", r.readSupportedN50)
        .u("read_supported_n50_strict", r.readSupportedN50Strict)
        .raw("gc_depth", gcJson.done())
        .raw("kmer", kmerJson.done())
        .raw("join_ledger", ledgerJson.done())
        .raw("findings", jsonStrings(r.findings))
        .raw("top_findings", topFindings)
        .raw("highlight_segments", jsonStrings(r.highlightSegments))
        .raw("files", jsonStrings(r.filesWritten))
        .num("seconds", r.seconds, 1);
    if (opt.linkAll || opt.parityUnknown || opt.r10)
        js.num("linkage_fraction", r.linkageFraction, 4).u("linkage_flagged", r.linkageFlagged).u("linkage_parity_unknown", r.linkageParityUnknown);
    if (opt.arms || opt.composite) js.u("composite_rows", r.compositeRows);
    if (opt.graphNa) js.b("graph_used", r.graphUsed);
    if (opt.gcFitLong) js.u("gc_fit_windows", r.gcFitWindows).b("gc_fit_long_contigs_only", r.gcFitLong);
    if (opt.events) {
        js.u("events_total", r.events).u("events_refuted", r.eventsRefuted).u("events_flagged", r.eventsFlagged);
        std::string evJson = "[";
        std::size_t emitted = 0;
        for (const Event& E : D.events) {
            if (E.verdict == "UNVERIFIED") continue;
            if (emitted >= 50) break;
            p2::JsonObj o;
            o.u("id", static_cast<std::size_t>(E.id)).str("verdict", E.verdict).str("contig", firstWord(names[E.contig]))
                .u("start", E.start + 1).u("end", E.end).u("rows", E.rows).str("kinds", E.kinds).str("segments", E.segments)
                .u("pair_span", E.pp).u("pa", E.pa).u("ap", E.ap).str("note", E.note);
            evJson += (emitted ? ", " : "") + o.done();
            ++emitted;
        }
        evJson += "]";
        js.raw("events", evJson);
    }
    r.json = js.done();

    // ---- report.html: the body of the Evaluation section ----
    {
        std::string h;
        h += "<style>"
             ".ev-top{display:flex;flex-wrap:wrap;gap:12px;align-items:center;margin:0 0 10px}"
             ".ev-badge{display:inline-block;padding:3px 14px;border-radius:999px;font-weight:750;font-size:15px;"
             "letter-spacing:.04em;border:1px solid currentColor}"
             ".ev-badge.PASS{color:var(--ok)}.ev-badge.REVIEW{color:var(--warn)}.ev-badge.SUSPECT{color:var(--bad)}"
             ".ev-badge.NONE{color:var(--muted)}"
             ".ev-filters{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:6px 0;font-size:12.5px}"
             ".ev-filters button{background:var(--panel2);color:var(--fg);border:1px solid var(--line);border-radius:999px;"
             "padding:2px 10px;cursor:pointer;font-size:12.5px}"
             ".ev-filters button.on{border-color:var(--accent);color:var(--accent)}"
             ".ev-filters input,.ev-filters select{background:var(--panel2);color:var(--fg);border:1px solid var(--line);"
             "border-radius:6px;padding:2px 6px;font-size:12.5px}"
             "td.ev-v-REFUTED{color:var(--bad);font-weight:650}td.ev-v-UNVERIFIED{color:var(--warn)}"
             "td.ev-v-VERIFIED{color:var(--ok)}td.ev-v-ALT{color:var(--muted)}"
             + std::string(opt.events || opt.r10 || opt.parityUnknown ? "td.ev-v-FLAGGED,td.ev-v-PARITY_UNKNOWN,td.ev-v-MULTICOPY{color:var(--warn)}" : "") +
             ".ev-gc text{fill:var(--muted);font-size:11px}.ev-gc .ax{stroke:var(--line)}"
             ".ev-gc .curve{fill:none;stroke:var(--accent);stroke-width:2}"
             ".ev-gc .mk{stroke:var(--warn);stroke-dasharray:3 3}"
             "</style>";
        h += "<div class=\"ev-top\"><span class=\"ev-badge " + std::string(r.verdict.empty() ? "NONE" : htmlEscape(r.verdict)) +
             "\" id=\"ev-verdict\">" + (r.verdict.empty() ? std::string("NO VERDICT") : htmlEscape(r.verdict)) + "</span>" +
             "<span class=\"note\">" +
             (graphNa ? std::string("refuted: n/a (no graph, so no junction was checked), ")
                      : std::to_string(r.refuted) + " refuted" + (opt.events ? " rows in " + std::to_string(r.eventsRefuted) + " events" : std::string()) + ", ") +
             std::to_string(r.breakpoints) + " breakpoints, " +
             (graphNa ? std::string("unverified n/a, verified n/a") : std::to_string(r.unverified) + " unverified, " + std::to_string(r.verified) + " verified") +
             "</span></div>";
        if (!r.readAudit) {
            h += "<p class=\"note\"><b>No integrity verdict.</b> " + htmlEscape(r.readAuditNote) +
                 ". The junction inventory below comes from the graph alone; nothing here was checked against the reads, "
                 "and this is not a pass.</p>";
        } else {
            h += "<p><b>Integrity verdict: " + htmlEscape(r.verdict) + ".</b> ";
            if (r.verdict == "PASS") {
                h += "No junction is refuted by the reads and no breakpoint was found.";
            } else {
                for (std::size_t i = 0; i < r.verdictReasons.size(); ++i) h += (i ? "; " : "") + htmlEscape(r.verdictReasons[i]);
                h += ".";
            }
            h += "</p>";
        }
        auto row = [](const std::string& k, const std::string& v) { return "<dt>" + k + "</dt><dd>" + v + "</dd>"; };
        h += "<dl class=\"kv\">";
        h += row("Records with a walk in the graph", std::to_string(r.recordsWithPath) + " of " + std::to_string(nRec));
        if (graphNa) h += row("Junctions inside contigs", "n/a: no assembly graph was given, so no junction was inventoried or checked");
        else h += row("Junctions inside contigs", std::to_string(r.junctions) + " (" + std::to_string(r.links) + " links, " +
                 std::to_string(r.cores) + " cores, " + std::to_string(r.sharedCores) + " of them shared by depth)");
        if (r.readAudit) {
            if (!graphNa) h += row("Verified / unverified / refuted", std::to_string(r.verified) + " / " + std::to_string(r.unverified) + " / " +
                     std::to_string(r.refuted));
            if (opt.events)
                h += row("Events", std::to_string(r.events) + " loci with something to look at: " + std::to_string(r.eventsRefuted) +
                         " refuted, " + std::to_string(r.eventsFlagged) + " flagged (rows of one locus are merged; <code>evaluation.events.tsv</code>)");
            if (opt.linkAll || opt.parityUnknown || opt.r10)
                h += row("Linkage scan", num(100.0 * r.linkageFraction, 0) + "% of the read pairs; " + std::to_string(r.linkageBreaks) + " breaks, " +
                         std::to_string(r.linkageFlagged) + " flagged, " + std::to_string(r.linkageParityUnknown) + " with unknown parity, " +
                         std::to_string(r.linkageMosaics) + " even mosaics");
            h += row("Unverified cores", std::to_string(r.unverifiedCores) + " (" + std::to_string(r.suspectCores) +
                     " crossed with clips on both edges and nothing spanning)");
            h += row("Breakpoints away from junctions", std::to_string(r.breakpoints) + " (and " +
                     std::to_string(r.alternativeClusters) + " alternative continuations)");
            h += row("N50 / read-supported / strict", util::commify(static_cast<long long>(r.n50)) + " / " +
                     util::commify(static_cast<long long>(r.readSupportedN50)) + " / " +
                     util::commify(static_cast<long long>(r.readSupportedN50Strict)));
            h += row("Read-disputed sites", std::to_string(r.disputedSites) + " (" + std::to_string(r.disputedSnp) + " substitutions, " +
                     std::to_string(r.disputedIndel) + " indels; " + std::to_string(r.disputedNearEnds) + " within " +
                     std::to_string(T.endMargin) + " bp of a contig end; " + std::to_string(r.disputedClear) + " where at least " +
                     num(100.0 * T.disputedClearFraction, 0) + "% of the reads disagree)");
            h += row("Reads mapped / proper pairs", num(r.mappedPct, 2) + "% / " + num(r.properPairPct, 2) + "% of " +
                     util::commify(static_cast<long long>(audit->reads)) + " sampled reads (" + htmlEscape(mapRun.source) + ", " +
                     num(r.sampledDepth, 0) + "x)");
            h += row("GC bias of the read depth", num(gcModel.bias, 2) + "x at the GC-rich tail against the median (" +
                     std::to_string(gcModel.windows) + " windows of " + std::to_string(T.gcWindow) + " bp)");
        }
        if (kmer.available) {
            h += row("k-mer self-check", "completeness " + num(kmer.completeness, 4) + ", QV " + num(kmer.qv, 1) +
                     (kmer.alarm ? ", lost-replicon alarm" : ""));
        }
        h += row("Join ledger", ledgerInfo.available
                                    ? std::to_string(ledgerInfo.accepted) + " accepted joins, " + std::to_string(ledgerInfo.junctionsLabelled) + " junctions labelled"
                                    : std::string("not recorded in this run (TESSERACT_LEDGER)"));
        h += "</dl>";
        // GC against read depth, inline SVG (no script, no network).
        if (r.readAudit && gcModel.windows > 0) {
            std::vector<std::pair<int, double>> pts;
            double ymax = 1.0;
            for (int b = 25; b <= 75 && b < static_cast<int>(gcModel.factor.size()); ++b)
                if (gcModel.factor[b] > 0) { pts.emplace_back(b, gcModel.factor[b]); ymax = std::max(ymax, gcModel.factor[b]); }
            if (pts.size() >= 2) {
                const int x0 = pts.front().first, x1 = pts.back().first;
                const double W = 520, H = 220, L = 46, R = 12, Tp = 14, B = 34;
                ymax = std::ceil(ymax * 10.0) / 10.0;
                auto X = [&](double gc) { return L + (gc - x0) / std::max(1, x1 - x0) * (W - L - R); };
                auto Y = [&](double f) { return Tp + (1.0 - f / ymax) * (H - Tp - B); };
                h += "<h4>GC against read depth</h4>";
                h += "<svg class=\"ev-gc\" viewBox=\"0 0 520 220\" width=\"520\" height=\"220\" role=\"img\" "
                     "aria-label=\"Read depth relative to the median window, by window GC percent\">";
                h += "<title>Read depth relative to the median window, by GC percent of the 400 bp window</title>";
                h += "<line class=\"ax\" x1=\"" + num(L, 0) + "\" y1=\"" + num(H - B, 0) + "\" x2=\"" + num(W - R, 0) + "\" y2=\"" + num(H - B, 0) + "\"/>";
                h += "<line class=\"ax\" x1=\"" + num(L, 0) + "\" y1=\"" + num(Tp, 0) + "\" x2=\"" + num(L, 0) + "\" y2=\"" + num(H - B, 0) + "\"/>";
                const double ref = Y(1.0);
                h += "<line class=\"ax\" style=\"stroke-dasharray:2 3\" x1=\"" + num(L, 0) + "\" y1=\"" + num(ref, 1) + "\" x2=\"" + num(W - R, 0) + "\" y2=\"" + num(ref, 1) + "\"/>";
                h += "<text x=\"" + num(L - 6, 0) + "\" y=\"" + num(ref + 4, 1) + "\" text-anchor=\"end\">1.0</text>";
                h += "<text x=\"" + num(L - 6, 0) + "\" y=\"" + num(Tp + 4, 0) + "\" text-anchor=\"end\">" + num(ymax, 1) + "</text>";
                h += "<text x=\"" + num(L - 6, 0) + "\" y=\"" + num(H - B + 4, 0) + "\" text-anchor=\"end\">0</text>";
                std::string poly;
                for (const auto& pt : pts) poly += (poly.empty() ? "" : " ") + num(X(pt.first), 1) + "," + num(Y(pt.second), 1);
                h += "<polyline class=\"curve\" points=\"" + poly + "\"/>";
                {   // bins with too little mass of their own: dashed, drawn over the line
                    std::string ext;
                    for (const auto& pt : pts)
                        if (pt.first < static_cast<int>(gcModel.measured.size()) && !gcModel.measured[pt.first])
                            ext += (ext.empty() ? "" : " ") + num(X(pt.first), 1) + "," + num(Y(pt.second), 1);
                    if (!ext.empty())
                        h += "<polyline class=\"curve\" style=\"stroke-dasharray:3 3;stroke:#fff;opacity:.7\" points=\"" + ext + "\"/>";
                }
                for (const auto& pt : pts)
                    if ((pt.first - x0) % std::max(1, (x1 - x0) / 6) == 0 || pt.first == x1)
                        h += "<text x=\"" + num(X(pt.first), 1) + "\" y=\"" + num(H - B + 14, 0) + "\" text-anchor=\"middle\">" + std::to_string(pt.first) + "</text>";
                const int mk[2] = {gcModel.p50, gcModel.p95};
                const char* mkName[2] = {"median GC", "95th pct GC"};
                for (int m = 0; m < 2; ++m)
                    if (mk[m] >= x0 && mk[m] <= x1) {
                        h += "<line class=\"mk\" x1=\"" + num(X(mk[m]), 1) + "\" y1=\"" + num(Tp, 0) + "\" x2=\"" + num(X(mk[m]), 1) + "\" y2=\"" + num(H - B, 0) + "\"/>";
                        h += "<text x=\"" + num(X(mk[m]) + (m == 0 ? -3 : 3), 1) + "\" y=\"" + num(Tp + 10 + 11 * m, 0) + "\" text-anchor=\"" + (m == 0 ? "end" : "start") + "\">" + mkName[m] + "</text>";
                    }
                h += "<text x=\"" + num((L + W - R) / 2, 0) + "\" y=\"" + num(H - 4, 0) + "\" text-anchor=\"middle\">window GC (%)</text>";
                h += "<text x=\"12\" y=\"" + num((Tp + H - B) / 2, 0) + "\" text-anchor=\"middle\" transform=\"rotate(-90 12 " + num((Tp + H - B) / 2, 0) + ")\">depth / median</text>";
                h += "</svg>";
                h += "<p class=\"note\">A flat line near 1.0 means depth does not depend on GC. A rise at the GC-rich end "
                     "(GC-rich fragments sequenced deeper than the rest, a library coverage bias) makes unique GC-rich "
                     "sequence look like a repeat and breaks contigs there; the depth ratio of the 95th-percentile GC to the median GC is " + num(gcModel.bias, 2) + ".</p>";
            }
        }
        if (opt.events && !D.events.empty()) {
            h += "<h4>Events</h4><div class=\"tablewrap\"><table class=\"sortable\" id=\"ev-events\"><thead><tr>";
            const char* eh[] = {"Event", "Contig", "Start", "End", "Rows", "Kinds", "Verdict", "Pair span", "Enter/leave", "Segments", "Note"};
            for (const char* hd : eh) h += "<th>" + std::string(hd) + "<span class=\"ar\"></span></th>";
            h += "</tr></thead><tbody>";
            std::size_t shown = 0;
            for (const Event& E : D.events) {
                if (E.verdict == "UNVERIFIED" || E.verdict == "ALT") continue;
                if (++shown > 200) break;
                h += "<tr><td>" + std::to_string(E.id) + "</td><td>" + htmlEscape(firstWord(names[E.contig])) + "</td><td class=\"num\">" +
                     std::to_string(E.start + 1) + "</td><td class=\"num\">" + std::to_string(E.end) + "</td><td class=\"num\">" +
                     std::to_string(E.rows) + "</td><td>" + htmlEscape(E.kinds) + "</td><td class=\"ev-v-" + htmlEscape(E.verdict) + "\">" +
                     htmlEscape(E.verdict) + "</td><td class=\"num\">" + std::to_string(E.pp) + "</td><td class=\"num\">" +
                     std::to_string(E.pa) + "/" + std::to_string(E.ap) + "</td><td>" + htmlEscape(E.segments.empty() ? "." : E.segments) +
                     "</td><td>" + htmlEscape(E.note) + "</td></tr>";
            }
            h += "</tbody></table></div>";
        }
        if (!r.findings.empty()) {
            h += "<h4>Findings</h4><ul class=\"note\">";
            for (const std::string& f : r.findings) h += "<li>" + htmlEscape(f) + "</li>";
            h += "</ul>";
        }
        // Junction table with filters. Rows that need a look first, then the verified ones, capped.
        if (!D.junctions.empty()) {
            constexpr std::size_t kMaxRows = 3000;
            std::vector<const Junction*> order;
            for (int pass = 0; pass < 2; ++pass)
                for (const Junction& J : D.junctions) {
                    const bool ok = J.verdict == "VERIFIED";
                    if ((pass == 0) == ok) continue;
                    if (order.size() < kMaxRows) order.push_back(&J);
                }
            h += "<h4>Junctions</h4><div class=\"ev-filters\" id=\"ev-filters\">"
                 "<button type=\"button\" data-f=\"all\">All</button>"
                 "<button type=\"button\" data-f=\"REFUTED\">Refuted</button>"
                 "<button type=\"button\" data-f=\"UNVERIFIED\">Unverified</button>"
                 "<button type=\"button\" data-f=\"VERIFIED\">Verified</button>"
                 "<button type=\"button\" data-f=\"ALT\">Alternative</button>"
                 "<select id=\"ev-kind\"><option value=\"\">any kind</option><option>link</option><option>core</option>"
                 "<option>clip</option><option>clipcore</option><option>linkage</option>" +
                 std::string(r.compositeRows > 0 ? "<option>arm</option><option>composite</option>" : "") + "</select>"
                 "<input id=\"ev-q\" type=\"search\" placeholder=\"contig or segment\"><span id=\"ev-count\" class=\"note\"></span></div>";
            h += "<div class=\"tablewrap\"><table class=\"sortable\" id=\"ev-table\"><thead><tr>";
            const char* heads[] = {"Contig", "Kind", "Start", "End", "Segments", "Verdict", "Span", "Expected", "Pair span", "Enter/leave",
                                   "Clips", "Note"};
            for (const char* hd : heads) h += "<th>" + std::string(hd) + "<span class=\"ar\"></span></th>";
            h += "</tr></thead><tbody>";
            auto numCell = [&](double v, const std::string& t) { return "<td class=\"num\" data-v=\"" + num(v, 3) + "\">" + t + "</td>"; };
            for (const Junction* Jp : order) {
                const Junction& J = *Jp;
                h += "<tr data-v=\"" + htmlEscape(J.verdict) + "\" data-k=\"" + htmlEscape(J.kind) + "\">";
                h += "<td>" + htmlEscape(firstWord(names[J.contig])) + "</td><td>" + htmlEscape(J.kind) + "</td>";
                h += numCell(static_cast<double>(J.start + 1), std::to_string(J.start + 1));
                h += numCell(static_cast<double>(std::max(J.end, J.start + 1)), std::to_string(std::max(J.end, J.start + 1)));
                h += "<td>" + htmlEscape(J.segments.empty() ? "." : J.segments) + "</td>";
                h += "<td class=\"ev-v-" + htmlEscape(J.verdict) + "\">" + htmlEscape(J.verdict) + "</td>";
                h += numCell(J.span, std::to_string(J.span));
                h += numCell(J.controlSpan, num(J.controlSpan, 1));
                h += numCell(J.pairSpan, std::to_string(J.pairSpan));
                h += numCell(J.pa + J.ap, std::to_string(J.pa) + "/" + std::to_string(J.ap));
                h += numCell(J.clipLeft + J.clipRight, std::to_string(J.clipLeft) + "/" + std::to_string(J.clipRight));
                h += "<td>" + htmlEscape(J.note) + "</td></tr>";
            }
            h += "</tbody></table></div>";
            if (D.junctions.size() > order.size())
                h += "<p class=\"note\">The first " + std::to_string(order.size()) + " of " + std::to_string(D.junctions.size()) +
                     " rows are shown, problems first; all rows are in <code>evaluation.junctions.tsv</code>.</p>";
            const bool many = order.size() > 200;
            h += "<script>(function(){var t=document.getElementById('ev-table');if(!t)return;"
                 "var bs=document.querySelectorAll('#ev-filters button'),kd=document.getElementById('ev-kind'),"
                 "q=document.getElementById('ev-q'),ct=document.getElementById('ev-count'),f='";
            h += many ? "PROBLEMS" : "all";
            h += "';function apply(){var n=0,tot=0,s=q.value.toLowerCase();"
                 "Array.prototype.forEach.call(t.tBodies[0].rows,function(r){tot++;var v=r.getAttribute('data-v'),"
                 "ok=(f==='all')||(f==='PROBLEMS'?v!=='VERIFIED':v===f);"
                 "if(ok&&kd.value&&r.getAttribute('data-k')!==kd.value)ok=false;"
                 "if(ok&&s&&(r.cells[0].textContent+' '+r.cells[4].textContent).toLowerCase().indexOf(s)<0)ok=false;"
                 "r.style.display=ok?'':'none';if(ok)n++;});ct.textContent=n+' of '+tot+' rows';"
                 "Array.prototype.forEach.call(bs,function(b){b.className=b.getAttribute('data-f')===f?'on':'';});}"
                 "Array.prototype.forEach.call(bs,function(b){b.addEventListener('click',function(){f=b.getAttribute('data-f');apply();});});"
                 "kd.addEventListener('change',apply);q.addEventListener('input',apply);apply();})();</script>";
            if (many) h += "<p class=\"note\">Showing the rows that need a look; press All to see every row.</p>";
        }
        h += "<p class=\"note\">A junction is VERIFIED when reads or read pairs cross it the way the contig does, REFUTED when "
             "they demonstrably go another way, and UNVERIFIED when the library cannot tell (a repeat longer than its "
             "fragments). The read-supported N50 cuts every contig at its refuted junctions; the strict figure also cuts at "
             "unverified cores. Rows: <code>evaluation.junctions.tsv</code>, <code>evaluation.contigs.tsv</code>, "
             "<code>evaluation.disputed.tsv</code>, <code>evaluation.tsv</code>.</p>";
        r.html = h;
    }

    if (opt.verbose) {
        if (!r.readAudit) std::fprintf(stderr, "warning: [evaluate] %s\n", r.readAuditNote.c_str());
        std::fprintf(stderr,
                     "[evaluate] enabled=1 implemented=1 verdict=%s read_audit=%d mapper=%s records=%zu with_path=%zu "
                     "junctions=%zu cores=%zu verified=%zu unverified=%zu refuted=%zu unverified_cores=%zu "
                     "shared_unspanned=%zu breakpoints=%zu disputed=%zu mapped_pct=%.2f proper_pct=%.2f n50=%zu "
                     "rs_n50=%zu rs_n50_strict=%zu eval_gc_bias=%.2f sampled_depth=%.1f ledger_joins=%zu seconds=%.1f\n",
                     r.verdict.empty() ? "none" : r.verdict.c_str(), r.readAudit ? 1 : 0,
                     r.mapper.empty() ? "none" : r.mapper.c_str(), nRec, r.recordsWithPath, r.junctions, r.cores,
                     r.verified, r.unverified, r.refuted, r.unverifiedCores, r.suspectCores, r.breakpoints,
                     r.disputedSites, r.mappedPct, r.properPairPct, r.n50, r.readSupportedN50, r.readSupportedN50Strict,
                     r.gcBias, r.sampledDepth, ledgerInfo.accepted, r.seconds);
        if (r.linkageRan)
            std::fprintf(stderr, "[evaluate] linkage scan: stretches=%zu breaks_odd=%zu breaks_even=%zu\n", r.linkageStretches,
                         r.linkageBreaks, r.linkageMosaics);
    }
    return r;
}

void applyEvalRules(Options& opt) {
    const v18::EvalRules e = v18::evalRules();
    opt.linkAll = e.linkAll;
    opt.parityUnknown = e.parityUnknown;
    opt.r10 = e.r10;
    opt.arms = e.arms;
    opt.composite = e.composite;
    opt.events = e.events;
    opt.graphNa = e.graphNa;
    opt.gcFitLong = e.gcFitLong;
}

Result run(const Input& in) {
    const v18::Hooks h = v18::hooks();
    if (!h.evaluate) return Result();   // off: nothing is read, written or reported
    Options opt;
    applyEvalRules(opt);
    opt.mapper = h.evalMapper;
    opt.targetDepth = env::real("TESSERACT_EVAL_DEPTH", 125.0);
    return evaluateAssembly(in, opt, nullptr);
}

// --------------------------------------------------- `tesseract-asm evaluate`: any contigs.fasta

namespace {

void cliUsage(std::FILE* f) {
    std::fputs(
        "Usage: tesseract-asm evaluate --contigs <contigs.fasta> [--gfa <assembly_graph.gfa>]\n"
        "                              -1 <R1> -2 <R2> | --12 <interleaved> | -s <single>\n"
        "                              -o <dir> [options]\n"
        "\n"
        "Scores an assembly against its own reads: junction verdicts, read-disputed sites,\n"
        "breakpoints, a read-supported N50 and an integrity verdict (PASS, REVIEW, SUSPECT).\n"
        "Report only: the contigs are never changed. Works on any assembler's contigs; the\n"
        "junction inventory needs a TesserACT GFA (segments, links and P lines).\n"
        "\n"
        "  --contigs FILE   the contigs to score (FASTA, gzip accepted)\n"
        "  --gfa FILE       the graph the contigs are walks of; without it only reads are used\n"
        "  -1/-2 FILE       read pairs; --12 FILE interleaved pairs; -s FILE unpaired reads\n"
        "  -o DIR           where evaluation.tsv, evaluation.contigs.tsv,\n"
        "                   evaluation.junctions.tsv, evaluation.disputed.tsv, evaluation.events.tsv and\n"
        "                   evaluation.linkage.tsv are written\n"
        "  -t N             mapper threads (default 1)\n"
        "  --mapper PATH    minimap2 or bwa (default: TESSERACT_EVAL_MAPPER, else the PATH)\n"
        "  --depth X        read depth to sample to (default TESSERACT_EVAL_DEPTH or 125; 0 = all reads)\n"
        "  --sam FILE       use these alignments instead of running a mapper\n"
        "  --no-linkage     skip the linkage-break scan (a second mapping pass)\n"
        "  --fastg FILE     a SPAdes assembly_graph.fastg, as the graph (instead of --gfa)\n"
        "  --spades-paths FILE  a SPAdes contigs.paths: the walks of the contigs over the graph's edges\n"
        "  -k N             the k of the graph (default: the link overlap of the GFA plus one);\n"
        "                   with --fastg, the assembler's own K (SPAdes edges overlap by K bases)\n",
        f);
}

// The contigs, names as in the file without the '>'.
bool readFastaRecords(const std::string& path, std::vector<std::string>& names, std::vector<std::string>& seqs,
                      std::string& error) {
    RecordReader rd;
    if (!rd.open(path)) { error = "cannot read " + path; return false; }
    std::string seq, qual;
    while (rd.next(seq, qual, true)) {
        const std::string& h = rd.header();
        names.push_back(h.empty() ? std::string() : h.substr(1));
        seqs.push_back(seq);
    }
    if (rd.bad()) { error = path + " is not FASTA"; return false; }
    if (names.empty()) { error = path + " holds no record"; return false; }
    return true;
}

struct GfaData {
    UnitigGraph graph;
    std::vector<GfaPath> paths;
    std::vector<std::string> segmentNames;
    int overlap = -1;        // of the first L line with an <n>M overlap
    std::size_t links = 0;
    std::unordered_map<std::string, uint32_t> ids;   // segment name -> node (readFastg; filled on demand otherwise)
};

// A GFA1 as writeGfa (src/gfa.cpp) writes it: S lines with the sequence inline and a dp:f:
// depth, L lines with one <n>M overlap, P lines whose steps are segment names with a sign.
bool readGfa(const std::string& path, GfaData& out, std::string& error) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) { error = "cannot read " + path; return false; }
    gzbuffer(gz, 1u << 20);
    std::vector<std::string> lines[2];   // L and P lines, used once every segment is known
    std::unordered_map<std::string, uint32_t> id;
    std::string line;
    std::vector<char> buf(1u << 16);
    auto take = [&](const std::string& l) {
        if (l.empty()) return;
        if (l[0] == 'S') {
            const std::vector<std::string> f = util::split(l, '\t');
            if (f.size() < 3) return;
            Unitig u;
            u.seq = f[2] == "*" ? std::string() : f[2];
            double depth = 0, kc = -1;
            for (std::size_t i = 3; i < f.size(); ++i) {
                if (f[i].compare(0, 5, "dp:f:") == 0 || f[i].compare(0, 5, "DP:f:") == 0) depth = std::atof(f[i].c_str() + 5);
                else if (f[i].compare(0, 5, "KC:i:") == 0) kc = std::atof(f[i].c_str() + 5);
            }
            u.coverage = depth;
            if (depth <= 0 && kc > 0 && !u.seq.empty()) u.coverage = -kc;   // per k-mer once k is known
            id.emplace(f[1], static_cast<uint32_t>(out.graph.nodes.size()));
            out.segmentNames.push_back(f[1]);
            out.graph.nodes.push_back(std::move(u));
        } else if (l[0] == 'L') {
            lines[0].push_back(l);
        } else if (l[0] == 'P') {
            lines[1].push_back(l);
        }
    };
    for (;;) {
        const char* got = gzgets(gz, buf.data(), static_cast<int>(buf.size()));
        if (!got) break;
        line += got;
        if (line.empty() || line.back() != '\n') continue;   // a long line arrives in pieces
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        take(line);
        line.clear();
    }
    take(line);
    gzclose(gz);
    if (out.graph.nodes.empty()) { error = path + " holds no segment"; return false; }

    auto addOnce = [](std::vector<Link>& v, uint32_t to, int toEnd) {
        const Link l{to, static_cast<uint8_t>(toEnd)};
        if (std::find(v.begin(), v.end(), l) == v.end()) v.push_back(l);
    };
    for (const std::string& l : lines[0]) {
        const std::vector<std::string> f = util::split(l, '\t');
        if (f.size() < 6 || f[2].empty() || f[4].empty()) continue;
        const auto a = id.find(f[1]), b = id.find(f[3]);
        if (a == id.end() || b == id.end()) continue;
        // Leaving a segment forward is leaving through its end 1; entering one forward is
        // entering at its end 0 (the convention of src/gfa.cpp).
        const int exitEnd = f[2][0] == '+' ? 1 : 0, entryEnd = f[4][0] == '+' ? 0 : 1;
        addOnce(out.graph.nodes[a->second].ends[exitEnd], b->second, entryEnd);
        addOnce(out.graph.nodes[b->second].ends[entryEnd], a->second, exitEnd);
        ++out.links;
        if (out.overlap < 0 && f[5].size() >= 2 && f[5].back() == 'M') {
            bool digits = true;
            for (std::size_t i = 0; i + 1 < f[5].size(); ++i) digits = digits && f[5][i] >= '0' && f[5][i] <= '9';
            if (digits) out.overlap = std::atoi(f[5].c_str());
        }
    }
    for (const std::string& l : lines[1]) {
        const std::vector<std::string> f = util::split(l, '\t');
        if (f.size() < 3) continue;
        GfaPath p;
        p.name = f[1];
        bool ok = true;
        for (const std::string& step : util::split(f[2], ',')) {
            if (step.size() < 2 || (step.back() != '+' && step.back() != '-')) { ok = false; break; }
            const auto it = id.find(step.substr(0, step.size() - 1));
            if (it == id.end()) { ok = false; break; }
            p.oriented.push_back((static_cast<uint64_t>(it->second) << 1) | (step.back() == '-' ? 1u : 0u));
        }
        if (!ok || p.oriented.empty()) continue;
        p.gaps.assign(p.oriented.size(), 0);
        if (f.size() >= 4 && f[3] != "*") {
            const std::vector<std::string> ovs = util::split(f[3], ',');
            for (std::size_t i = 0; i < ovs.size() && i + 1 < p.oriented.size(); ++i) {
                if (!ovs[i].empty() && ovs[i].back() == 'N') p.gaps[i + 1] = std::max(1, std::atoi(ovs[i].c_str()));
            }
        }
        out.paths.push_back(std::move(p));
    }
    return true;
}

// v1.8 evaluation-8: a SPAdes assembly_graph.fastg. A record is an edge ("EDGE_<id>_length_<n>_cov_<c>", a
// trailing ' marks the reverse complement) and its header lists its successors after a colon. The edge
// ids are the segment names SPAdes writes in contigs.paths. Edges overlap by SPAdes' last k, which is
// found from the first links (the overlap of most of them) unless `overlapHint` > 0.
bool readFastg(const std::string& path, GfaData& out, int overlapHint, std::string& error) {
    RecordReader rd;
    if (!rd.open(path)) { error = "cannot read " + path; return false; }
    struct Rec { std::string id; bool rc; std::vector<std::pair<std::string, bool>> next; };
    std::vector<Rec> recs;
    std::unordered_map<std::string, uint32_t> id;
    auto parseName = [](std::string t, std::string& idOut, bool& rc, double& cov) {
        while (!t.empty() && (t.back() == ';' || t.back() == '\r')) t.pop_back();
        rc = !t.empty() && t.back() == '\'';
        if (rc) t.pop_back();
        const std::vector<std::string> f = util::split(t, '_');   // EDGE, id, length, n, cov, c
        if (f.size() < 2 || f[0] != "EDGE") return false;
        idOut = f[1];
        cov = f.size() >= 6 ? std::atof(f[5].c_str()) : 0.0;
        return true;
    };
    std::string seq, qual;
    while (rd.next(seq, qual, true)) {
        std::string h = rd.header();
        if (!h.empty() && h[0] == '>') h.erase(0, 1);
        const std::size_t colon = h.find(':');
        std::string self = colon == std::string::npos ? h : h.substr(0, colon);
        Rec rec;
        double cov = 0;
        if (!parseName(self, rec.id, rec.rc, cov)) continue;
        if (colon != std::string::npos) {
            for (const std::string& tok : util::split(h.substr(colon + 1), ',')) {
                std::string nid;
                bool nrc = false;
                double nc = 0;
                if (parseName(tok, nid, nrc, nc)) rec.next.emplace_back(nid, nrc);
            }
        }
        if (id.find(rec.id) == id.end()) {
            Unitig u;
            u.seq = rec.rc ? std::string(seq.rbegin(), seq.rend()) : seq;
            if (rec.rc) {
                for (char& c : u.seq) {
                    switch (c) { case 'A': c = 'T'; break; case 'C': c = 'G'; break; case 'G': c = 'C'; break; case 'T': c = 'A'; break; default: break; }
                }
            }
            u.coverage = cov;
            id.emplace(rec.id, static_cast<uint32_t>(out.graph.nodes.size()));
            out.segmentNames.push_back(rec.id);
            out.graph.nodes.push_back(std::move(u));
        }
        recs.push_back(std::move(rec));
    }
    if (out.graph.nodes.empty()) { error = path + " holds no edge"; return false; }
    auto addOnce = [](std::vector<Link>& v, uint32_t to, int toEnd) {
        const Link l{to, static_cast<uint8_t>(toEnd)};
        if (std::find(v.begin(), v.end(), l) == v.end()) v.push_back(l);
    };
    std::map<int, std::size_t> overlapVotes;
    for (const Rec& rec : recs) {
        const uint32_t a = id[rec.id];
        for (const auto& nx : rec.next) {
            const auto bi = id.find(nx.first);
            if (bi == id.end()) continue;
            const uint32_t b = bi->second;
            const int exitEnd = rec.rc ? 0 : 1, entryEnd = nx.second ? 1 : 0;
            addOnce(out.graph.nodes[a].ends[exitEnd], b, entryEnd);
            addOnce(out.graph.nodes[b].ends[entryEnd], a, exitEnd);
            ++out.links;
            if (overlapHint <= 0 && overlapVotes.size() < 64 && !rec.rc && !nx.second) {   // forward to forward: a plain suffix-prefix overlap
                const std::string &x = out.graph.nodes[a].seq, &y = out.graph.nodes[b].seq;
                for (int L = static_cast<int>(std::min<std::size_t>(std::min(x.size(), y.size()) - 1, 255)); L >= 15; --L) {
                    if (x.compare(x.size() - static_cast<std::size_t>(L), std::string::npos, y, 0, static_cast<std::size_t>(L)) == 0) { ++overlapVotes[L]; break; }
                }
            }
        }
    }
    if (overlapHint > 0) out.overlap = overlapHint;
    else {
        std::size_t best = 0;
        for (const auto& v : overlapVotes) if (v.second > best) { best = v.second; out.overlap = v.first; }
    }
    out.ids = id;
    return true;
}

// SPAdes contigs.paths: a header line, then the edge ids of the contig with a sign ('+' as in the FASTG, '-' its
// reverse complement); every contig is listed twice, the second time as NAME'. A path with a ';' (a scaffold gap)
// is left out: it has no plain walk.
std::size_t readSpadesPaths(const std::string& path, GfaData& g, std::string& error) {
    std::FILE* f = std::fopen(path.c_str(), "r");
    if (!f) { error = "cannot read " + path; return 0; }
    std::unordered_map<std::string, uint32_t> id = g.ids;
    if (id.empty()) for (std::size_t i = 0; i < g.segmentNames.size(); ++i) id.emplace(g.segmentNames[i], static_cast<uint32_t>(i));
    std::size_t n = 0;
    std::string name, line;
    std::vector<char> buf(1u << 20);
    bool wantPath = false, skip = false;
    while (std::fgets(buf.data(), static_cast<int>(buf.size()), f)) {
        line = buf.data();
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        if (line.empty()) continue;
        if (!wantPath) {
            skip = line.back() == '\'';
            name = line;
            wantPath = true;
            continue;
        }
        wantPath = false;
        if (skip || line.find(';') != std::string::npos) continue;
        GfaPath p;
        p.name = name;
        bool ok = true;
        for (const std::string& step : util::split(line, ',')) {
            if (step.size() < 2 || (step.back() != '+' && step.back() != '-')) { ok = false; break; }
            const auto it = id.find(step.substr(0, step.size() - 1));
            if (it == id.end()) { ok = false; break; }
            p.oriented.push_back((static_cast<uint64_t>(it->second) << 1) | (step.back() == '-' ? 1u : 0u));
        }
        if (!ok || p.oriented.empty()) continue;
        p.gaps.assign(p.oriented.size(), 0);
        g.paths.push_back(std::move(p));
        ++n;
    }
    std::fclose(f);
    return n;
}

}  // namespace

int cliMain(int argc, char** argv) {
    std::string contigsPath, gfaPath, outDir, mapper, samPath, fastgPath, spadesPaths;
    bool noLinkage = false;
    std::vector<Library> libs;
    int threads = 1, k = 0;
    double depth = -1;
    bool mapperGiven = false;
    auto need = [&](int& i) -> const char* {
        if (i + 1 >= argc) {
            std::fprintf(stderr, "error: %s needs a value\n", argv[i]);
            return nullptr;
        }
        return argv[++i];
    };
    std::string pendingR1;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "-h" || a == "--help") { cliUsage(stdout); return 0; }
        const char* v = nullptr;
        if (a == "--contigs" || a == "-c") { if (!(v = need(i))) return 2; contigsPath = v; }
        else if (a == "--gfa" || a == "-g") { if (!(v = need(i))) return 2; gfaPath = v; }
        else if (a == "-o" || a == "--out") { if (!(v = need(i))) return 2; outDir = v; }
        else if (a == "--mapper") { if (!(v = need(i))) return 2; mapper = v; mapperGiven = true; }
        else if (a == "--sam") { if (!(v = need(i))) return 2; samPath = v; }
        else if (a == "--fastg") { if (!(v = need(i))) return 2; fastgPath = v; }
        else if (a == "--spades-paths") { if (!(v = need(i))) return 2; spadesPaths = v; }
        else if (a == "--no-linkage") noLinkage = true;
        else if (a == "-t" || a == "--threads") { if (!(v = need(i))) return 2; threads = std::max(1, std::atoi(v)); }
        else if (a == "-k") { if (!(v = need(i))) return 2; k = std::atoi(v); }
        else if (a == "--depth") {
            if (!(v = need(i))) return 2;
            char* end = nullptr;
            depth = std::strtod(v, &end);
            if (end == v || *end != '\0' || !(depth >= 0)) { std::fprintf(stderr, "error: --depth needs a number >= 0\n"); return 2; }
        }
        else if (a == "-1") { if (!(v = need(i))) return 2; pendingR1 = v; }
        else if (a == "-2") {
            if (!(v = need(i))) return 2;
            if (pendingR1.empty()) { std::fprintf(stderr, "error: -2 needs a -1 before it\n"); return 2; }
            Library l;
            l.r1 = pendingR1;
            l.r2 = v;
            libs.push_back(l);
            pendingR1.clear();
        }
        else if (a == "--12") { if (!(v = need(i))) return 2; Library l; l.r1 = v; l.interleaved = true; libs.push_back(l); }
        else if (a == "-s") { if (!(v = need(i))) return 2; Library l; l.r1 = v; libs.push_back(l); }
        else { std::fprintf(stderr, "error: unknown option %s\n", a.c_str()); cliUsage(stderr); return 2; }
    }
    if (!pendingR1.empty()) { std::fprintf(stderr, "error: -1 needs a -2\n"); return 2; }
    if (contigsPath.empty() || outDir.empty()) { cliUsage(stderr); return 2; }
    if (libs.empty() && samPath.empty()) std::fprintf(stderr, "warning: no reads given: only the graph layer can run\n");
    if (env::validateEnvironment(stderr) != 0) return 2;

    std::string error;
    std::vector<std::string> names, seqs;
    if (!readFastaRecords(contigsPath, names, seqs, error)) { std::fprintf(stderr, "error: %s\n", error.c_str()); return 1; }
    GfaData gfa;
    const bool haveGfa = !gfaPath.empty() || !fastgPath.empty();
    if (haveGfa) {
        if (!fastgPath.empty()) {
            // with --fastg, -k is the assembler's own K: SPAdes edges overlap by K bases, so the engine's k (overlap k-1) is K+1
            if (!readFastg(fastgPath, gfa, k > 0 ? k : 0, error)) { std::fprintf(stderr, "error: %s\n", error.c_str()); return 1; }
            if (k > 0) k += 1;
        } else if (!readGfa(gfaPath, gfa, error)) { std::fprintf(stderr, "error: %s\n", error.c_str()); return 1; }
        if (!spadesPaths.empty()) {
            const std::size_t n = readSpadesPaths(spadesPaths, gfa, error);
            if (n == 0) { std::fprintf(stderr, "error: %s\n", error.empty() ? "no usable path in the contigs.paths file" : error.c_str()); return 1; }
        }
        if (k <= 0 && gfa.overlap >= 0) k = gfa.overlap + 1;
        if (k <= 1) std::fprintf(stderr, "warning: the GFA has no <n>M link overlap and no -k was given: no junction inventory\n");
        gfa.graph.setK(k);
        for (Unitig& u : gfa.graph.nodes) {   // a KC count becomes a per-k-mer depth
            if (u.coverage < 0) {
                const double kmers = static_cast<double>(u.seq.size()) - k + 1;
                u.coverage = kmers > 0 ? -u.coverage / kmers : 0.0;
            }
        }
        const std::string bad = gfa.graph.validate();
        if (!bad.empty()) { std::fprintf(stderr, "error: %s is not a consistent graph: %s\n", gfaPath.c_str(), bad.c_str()); return 1; }
    }
    std::error_code ec;
    std::filesystem::create_directories(outDir, ec);
    if (ec) { std::fprintf(stderr, "error: cannot create %s\n", outDir.c_str()); return 1; }

    Options opt;
    if (mapperGiven) opt.mapper = mapper;
    else if (const char* e = env::text("TESSERACT_EVAL_MAPPER"); e && *e) opt.mapper = e;
    else if (programExists("minimap2")) opt.mapper = "minimap2";
    else if (programExists("bwa")) opt.mapper = "bwa";
    opt.targetDepth = depth >= 0 ? depth : env::real("TESSERACT_EVAL_DEPTH", 125.0);
    opt.samPath = samPath;
    opt.linkage = !noLinkage;
    applyEvalRules(opt);

    Input in;
    in.outDir = outDir;
    in.contigsPath = contigsPath;
    in.gfaPath = gfaPath;
    in.names = &names;
    in.seqs = &seqs;
    if (haveGfa) {
        in.paths = &gfa.paths;
        in.graph = &gfa.graph;
        in.segmentNames = &gfa.segmentNames;
    }
    in.libraries = &libs;
    in.k = k;
    in.threads = threads;

    std::fprintf(stderr, "[evaluate] %s %s: %zu contigs%s, mapper %s, %d threads\n", "tesseract-asm evaluate", kVersion,
                 names.size(), haveGfa ? (", " + std::to_string(gfa.graph.nodes.size()) + " segments, " +
                                          std::to_string(gfa.paths.size()) + " paths").c_str() : "",
                 opt.mapper.empty() ? "none" : opt.mapper.c_str(), threads);
    Detail detail;
    const Result r = evaluateAssembly(in, opt, &detail);
    for (const std::string& f : r.findings) std::printf("%s\n", f.c_str());
    std::printf("verdict\t%s\n", r.verdict.empty() ? "none" : r.verdict.c_str());
    for (const std::string& reason : r.verdictReasons) std::printf("reason\t%s\n", reason.c_str());
    for (const std::string& f : r.filesWritten) std::printf("file\t%s/%s\n", outDir.c_str(), f.c_str());
    return 0;
}

}  // namespace evaluate
}  // namespace ts
