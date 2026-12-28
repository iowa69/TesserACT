// evidence-check: runs src/evidence.{h,cpp} on a prepared sample and prints the
// answer for every candidate, so that another model and the engine's code can be compared number by number.
//   evidence-check sample.txt > answers.tsv
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

#include "evidence.h"

namespace ev = ts::evidence;

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: evidence-check sample.txt\n"); return 2; }
    std::ifstream in(argv[1]);
    if (!in) { std::fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
    ev::Counts c;
    std::vector<ev::Candidate> cs;
    std::string word;
    std::size_t n = 0;
    while (in >> word) {
        if (word == "readLength") in >> c.readLength;
        else if (word == "seed") in >> c.seed;
        else if (word == "ends") in >> c.ends;
        else if (word == "fragments") { in >> n; c.fragments.resize(n); for (auto& v : c.fragments) in >> v; }
        else if (word == "outX") { in >> n; c.outX.resize(n); for (auto& v : c.outX) in >> v; }
        else if (word == "readsOfEnd") { in >> n; c.readsOfEnd.resize(n); for (auto& v : c.readsOfEnd) in >> v; }
        else if (word == "fitInside") for (auto& v : c.fitInside) in >> v;
        else if (word == "deep") in >> c.deepReads >> c.deepStrays;
        else if (word == "letters") in >> c.lettersCompared >> c.lettersDiffering;
        else if (word == "composition") for (auto& v : c.composition) in >> v;
        else if (word == "decoy") { in >> c.decoyTried >> n; c.decoyHits.resize(n); for (auto& v : c.decoyHits) in >> v; }
        else if (word == "overlapLengths") { in >> n; c.overlapLengths.resize(n); for (auto& v : c.overlapLengths) in >> v; }
        else if (word == "links") { in >> n; c.links.resize(n); for (auto& l : c.links) in >> l.a >> l.b >> l.x >> l.y >> l.fitA >> l.fitB; }
        else if (word == "candidates") {
            in >> n; cs.resize(n);
            for (auto& k : cs) {
                std::size_t np, na, nb; int known, behind;
                in >> k.a >> k.b >> known >> k.gap >> k.shared >> k.differ >> k.beyond >> k.lengthA >> k.lengthB >> behind >> k.array >> np >> na >> nb;
                k.gapKnown = known != 0; k.behind = behind != 0;
                k.pairs.resize(np); k.awayA.resize(na); k.awayB.resize(nb);
                for (auto& p : k.pairs) in >> p.x >> p.y >> p.fit;
                for (auto& v : k.awayA) in >> v;
                for (auto& v : k.awayB) in >> v;
            }
        } else { std::fprintf(stderr, "unknown word %s\n", word.c_str()); return 2; }
    }
    const ev::Sample s = ev::learnSample(c);
    const ev::State st = ev::fit(s, cs);
    std::fprintf(stderr, "reach %d anchor %d falseEnds %.3f (seen %.0f) pileUp %.4f straysInside %.6f letterError %.6f chanceSame %.4f | fixed point: share %.4f eps %.5f falseEnds %.3f rho %.4f T0 %.2f\n",
                 s.reach, s.anchor, s.falseEnds, s.impossibleEnds, s.pileUp, s.straysInside, s.letterError, s.chanceSame, st.share, st.eps, st.falseEnds, st.rho, st.T[0]);
    std::printf("logOdds\tp\tpPair\tgapMean\tcell\n");
    for (const auto& k : cs) std::printf("%.6g\t%.9g\t%.9g\t%.4f\t%d\n", k.logOdds, k.p, k.pPair, k.gapMean, k.cell);
    return 0;
}
