// The records of an assembly as the last joining steps get them (oneplace::Records), for the tests of one_place and end_stage.
#pragma once
#include "one_place.h"

#include <string>
#include <vector>

namespace book {

using namespace ts;

// One scaffold per contig, as the assembler would hold them.
struct Book {
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags, judged;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks;
    std::vector<int> phases;
    std::vector<certainty::Site> uncertain;
    p2::RecordStageResult stage;
    oneplace::Records rec;
    explicit Book(std::vector<std::string> s) : scaffolds(std::move(s)) {
        tags.assign(scaffolds.size(), "_chr");
        covs.assign(scaffolds.size(), 30);
        paths.resize(scaffolds.size());
        blocks.assign(scaffolds.size(), 0);
        phases.assign(scaffolds.size(), 1);
        judged = scaffolds;
        pieces = splitAtGaps(scaffolds, tags, covs);
        for (size_t i = 0; i < pieces.size(); ++i) { p2::RecordRow r; r.piece = i; r.lenBefore = r.lenAfter = pieces[i].seq.size(); stage.rows.push_back(r); }
        rec.pieces = &pieces; rec.scaffolds = &scaffolds; rec.tags = &tags; rec.covs = &covs; rec.paths = &paths;
        rec.blocks = &blocks; rec.phases = &phases; rec.recordStage = &stage; rec.uncertain = &uncertain; rec.judged = &judged;
    }
    std::vector<std::string> texts() const { std::vector<std::string> t; for (const EmitPiece& p : pieces) if (!p.drop) t.push_back(p.seq); return t; }
    // Every table must speak of the same bases.
    bool sound(std::string* why = nullptr) const {
        auto no = [&](const std::string& w) { if (why) *why = w; return false; };
        const size_t n = scaffolds.size();
        if (tags.size() != n || covs.size() != n || paths.size() != n || blocks.size() != n || phases.size() != n || judged.size() != n) return no("sizes");
        size_t last = 0, end = 0, ordinal = 0, written = 0;
        for (size_t i = 0; i < pieces.size(); ++i) {
            const EmitPiece& p = pieces[i];
            if (p.scaffold >= n || p.scaffold < last || (i == 0 && p.scaffold != 0) || p.scaffold > last + 1) return no("order of pieces");
            if (p.scaffold != last) { if (end != scaffolds[last].size()) return no("end of scaffold"); end = 0; ordinal = 0; }
            last = p.scaffold;
            if (p.ordinal != ordinal++) return no("ordinal");
            const std::string whole = p.cutFrontSeq + p.seq + p.cutBackSeq;
            if (p.objBegin < end || p.objEnd != p.objBegin + whole.size() || p.objEnd > scaffolds[last].size()) return no("interval");
            if (scaffolds[last].compare(p.objBegin, whole.size(), whole) != 0) return no("bases of a piece");
            for (size_t b = end; b < p.objBegin; ++b) if (scaffolds[last][b] != 'N') return no("gap");
            size_t from = p.objBegin - end;                    // what is known of the gap lies in it, one part behind the other
            for (const GapNote& g : p.gap) {
                if (g.at > from || g.length > g.at || g.length == 0) return no("note of a gap");
                from = g.at - g.length;
            }
            end = p.objEnd;
            if (p.tag != tags[last]) return no("tag");
            written += !p.drop;
        }
        if (last + 1 != n || end != scaffolds[last].size()) return no("last scaffold");
        if (stage.rows.size() != written) return no("rows");
        for (const p2::RecordRow& r : stage.rows) if (r.piece >= pieces.size() || pieces[r.piece].drop || r.lenAfter != pieces[r.piece].seq.size()) return no("row");
        for (size_t s = 0; s + 1 < n; ++s) if (blocks[s] > blocks[s + 1]) return no("order of blocks");
        return true;
    }
};

}  // namespace book
