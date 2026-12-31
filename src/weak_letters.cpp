#include "weak_letters.h"

#include <algorithm>
#include <cstdlib>
#include <sstream>

#include "envflags.h"
#include "gene_veto.h"
#include "p2_ends.h"

namespace ts {
namespace weakletters {

namespace {
constexpr size_t kReach = p2::kEndsTipScan + p2::kK;      // no tip is longer
}

Found find(const std::vector<EmitPiece>& pieces, const std::vector<std::string>& records, const std::vector<certainty::Site>& sites, const std::vector<dsingle::Junction>& junctions, int threads) {
    Found f;
    std::vector<size_t> live;
    std::vector<std::string> text, names;
    const auto from = [&](const EmitPiece& p) { return p.objBegin + p.cutFrontSeq.size(); };
    for (size_t i = 0; i < pieces.size(); ++i) {
        const EmitPiece& p = pieces[i];
        if (p.drop || p.scaffold >= records.size() || from(p) > records[p.scaffold].size() || records[p.scaffold].compare(from(p), p.seq.size(), p.seq) != 0) continue;
        live.push_back(i);
        names.push_back(std::to_string(text.size()));
        text.push_back(p.seq);
        f.tips.push_back({p.scaffold, from(p), from(p) + std::min(p.seq.size(), kReach)});
        f.tips.push_back({p.scaffold, from(p) + p.seq.size() - std::min(p.seq.size(), kReach), from(p) + p.seq.size()});
    }
    const bool more = genes::vetoes() && env::on("TESSERACT_CUT_AT_N", false);      // a small letter may still become N, and the contig end there (gene_veto.h)
    for (const certainty::Site& s : sites)
        if (bool small = false; certainty::shownLetter(s, &small) == 'N' || (more && small)) f.tips.push_back({s.record, s.position - std::min<size_t>(s.position, kReach), s.position + 1 + kReach});
    if (junctions.empty()) return f;
    std::vector<std::string> written = text, rows;
    dsingle::markWeak(text, names, junctions, written, rows, threads, true);
    for (size_t j = 0; j < text.size(); ++j) {
        const EmitPiece& p = pieces[live[j]];
        for (size_t q = 0; q < written[j].size(); ++q) if (written[j][q] != text[j][q]) f.letters.push_back({p.scaffold, from(p) + q, 'b'});
    }
    for (const std::string& row : rows) {                     // record, feature, operation, start, end, letters: the tips lie on both sides of a junction
        std::istringstream in(row);
        std::string which, feature, operation;
        size_t a = 0, b = 0;
        if (!(in >> which >> feature >> operation >> a >> b) || operation == "read_disagrees" || operation == "weak_tip") continue;
        const EmitPiece& p = pieces[live[std::strtoull(which.c_str(), nullptr, 10)]];
        f.tips.push_back({p.scaffold, from(p) + a - std::min(a, kReach), from(p) + std::min(p.seq.size(), b + kReach)});
    }
    return f;
}

Hidden hidden(const std::vector<EmitPiece>& pieces, const std::vector<size_t>& live, const std::vector<std::string>& records, const std::vector<dsingle::Junction>& junctions,
              std::vector<std::string> marked, int threads) {
    Hidden h;
    std::vector<std::string> text, names, rows;
    for (const size_t i : live) { names.push_back(std::to_string(text.size())); text.push_back(pieces[i].seq); }
    if (!junctions.empty()) dsingle::markWeak(text, names, junctions, marked, rows, threads, true);
    const auto small = [](char c) { return c >= 'a' && c <= 'z'; };
    for (size_t j = 0; j < live.size(); ++j) {
        const EmitPiece& p = pieces[live[j]];
        const size_t from = p.objBegin + p.cutFrontSeq.size();
        for (size_t q = 0; q < text[j].size(); ++q) {
            if (!small(marked[j][q])) continue;
            const size_t at = p.scaffold < records.size() ? certainty::placeIn(records[p.scaffold], text[j], q, from) : std::string::npos;
            if (at == std::string::npos) h.beside.push_back({j, q});
            else h.letters.push_back({p.scaffold, at, 'e'});
        }
    }
    return h;
}

}  // namespace weakletters
}  // namespace ts
