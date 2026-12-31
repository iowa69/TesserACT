// The records of the finished assembly (one_place.h) once more. A late step works on the copy, which takes the place of the records at the
// very end: whatever goes wrong before, a read file that ends early or too little memory, leaves the assembly as it was. While a copy lives,
// r.uncertain and the letters of the records it was made of may be empty: ask the copy.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "one_place.h"
#include "texts_away.h"

namespace ts {

struct RecordsCopy {
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags, judged;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks;
    std::vector<int> phases;
    std::vector<certainty::Site> uncertain;
    certainty::PackedSites had;               // the list of the records themselves, as long as this copy lives, where it is a long one: nobody reads it there
    std::vector<certainty::Site>* own = nullptr;
    TextsAway letters;                        // ... and the letters of these records, where they are many
    p2::RecordStageResult stage;
    oneplace::Records rec;
    explicit RecordsCopy(const oneplace::Records& r)
        : pieces(*r.pieces), scaffolds(*r.scaffolds), tags(*r.tags), judged(*r.judged), covs(*r.covs), paths(*r.paths), blocks(*r.blocks),
          phases(*r.phases), rec(r) {
        if (r.recordStage) { stage = *r.recordStage; rec.recordStage = &stage; }
        letters.lay(textsOf(r));                              // where something fails behind this, they come back by themselves
        if (certainty::longList(*r.uncertain)) {              // last: from here on nothing can fail, and only a finished copy gives the list back
            had = certainty::PackedSites(*r.uncertain);
            own = r.uncertain;
            uncertain.swap(*r.uncertain);
        } else uncertain = *r.uncertain;
        rec.pieces = &pieces; rec.scaffolds = &scaffolds; rec.tags = &tags; rec.judged = &judged; rec.covs = &covs; rec.paths = &paths;
        rec.blocks = &blocks; rec.phases = &phases; rec.uncertain = &uncertain;
    }
    ~RecordsCopy() {                                          // not taken: the letters and the list go back to where they were, into the room that this copy had
        if (!own && !letters.away()) return;
        std::vector<certainty::Site>().swap(uncertain);
        std::vector<EmitPiece>().swap(pieces);
        for (std::vector<std::string>* v : {&scaffolds, &tags, &judged}) std::vector<std::string>().swap(*v);
        std::vector<GfaPath>().swap(paths);
        letters.back();
        if (own) had.intoOrEnd(*own);
    }
    RecordsCopy(const RecordsCopy&) = delete;                 // `rec` points into this very object
    RecordsCopy& operator=(const RecordsCopy&) = delete;
    void moveTo(oneplace::Records& r) {                       // nothing here can fail
        r.pieces->swap(pieces); r.scaffolds->swap(scaffolds); r.tags->swap(tags); r.judged->swap(judged); r.covs->swap(covs);
        r.paths->swap(paths); r.blocks->swap(blocks); r.phases->swap(phases); r.uncertain->swap(uncertain);
        r.groups = rec.groups;
        if (r.recordStage) std::swap(*r.recordStage, stage);
        own = nullptr;
        had = certainty::PackedSites();
        letters.forget();
    }
};

}  // namespace ts
