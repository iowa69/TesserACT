// The records of the finished assembly (one_place.h) once more. A late step works on the copy, which takes the place of the records at the
// very end: whatever goes wrong before, a read file that ends early or too little memory, leaves the assembly as it was.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "one_place.h"

namespace ts {

struct RecordsCopy {
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags, judged;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks;
    std::vector<int> phases;
    std::vector<certainty::Site> uncertain;
    p2::RecordStageResult stage;
    oneplace::Records rec;
    explicit RecordsCopy(const oneplace::Records& r)
        : pieces(*r.pieces), scaffolds(*r.scaffolds), tags(*r.tags), judged(*r.judged), covs(*r.covs), paths(*r.paths), blocks(*r.blocks),
          phases(*r.phases), uncertain(*r.uncertain), rec(r) {
        if (r.recordStage) { stage = *r.recordStage; rec.recordStage = &stage; }
        rec.pieces = &pieces; rec.scaffolds = &scaffolds; rec.tags = &tags; rec.judged = &judged; rec.covs = &covs; rec.paths = &paths;
        rec.blocks = &blocks; rec.phases = &phases; rec.uncertain = &uncertain;
    }
    RecordsCopy(const RecordsCopy&) = delete;                 // `rec` points into this very object
    RecordsCopy& operator=(const RecordsCopy&) = delete;
    void moveTo(oneplace::Records& r) {                       // nothing here can fail
        r.pieces->swap(pieces); r.scaffolds->swap(scaffolds); r.tags->swap(tags); r.judged->swap(judged); r.covs->swap(covs);
        r.paths->swap(paths); r.blocks->swap(blocks); r.phases->swap(phases); r.uncertain->swap(uncertain);
        r.groups = rec.groups;
        if (r.recordStage) std::swap(*r.recordStage, stage);
    }
};

}  // namespace ts
