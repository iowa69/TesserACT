// The assembler with a list of joins and links from a file in place of the second layer's vote. For tests only: `make second-layer-feed`
// builds it as build/tesseract-asm-feed; nothing of it is in tesseract-asm, which has no such way in.
//
//   SECOND_LAYER_FEED=joins.tsv TESSERACT_ASM=.../build/tesseract-asm-feed TESSERACT_SECOND_LAYER=1 tesseract -1 ... -2 ... -o ...
//
// One line per record, as in second_layer_join.h, the contigs by their number in the contigs.fasta of a run with the layer off:
//   a <tab> b <tab> gap <tab> trimA <tab> trimB <tab> text, "-" for none <tab> 1 = join, 0 = link <tab> spread <tab> p <tab> reason
// a and b: 12R = right end of NODE_12. Columns 11 and 12 (may be missing): the lengths of the two contigs; a feed made for another
// assembly is refused.
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "../src/second_layer_apply.h"

#define main tesseract_main
#include "../src/main.cpp"
#undef main

namespace {

int endOf(const std::string& s) { return 2 * (std::stoi(s) - 1) + (s.back() == 'R'); }

ts::secondlayer::Decided fed(const ts::oneplace::Written& now, const ts::oneplace::Records&, const std::vector<ts::certainty::Library>&, int) {
    ts::secondlayer::Decided d;
    const char* path = std::getenv("SECOND_LAYER_FEED");
    std::ifstream in(path ? path : "");
    if (!in) { d.idle = "no feed"; return d; }
    for (std::string line; std::getline(in, line);) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> f;
        std::istringstream row(line);
        for (std::string x; std::getline(row, x, '\t');) f.push_back(x);
        ts::secondlayer::Join j;
        j.a = endOf(f.at(0));
        j.b = endOf(f.at(1));
        j.gap = std::stoi(f.at(2));
        j.trimA = std::stoi(f.at(3));
        j.trimB = std::stoi(f.at(4));
        j.text = f.at(5) == "-" ? "" : f[5];
        j.exact = f.at(6) == "1";
        j.spread = std::stod(f.at(7));
        j.p = std::stod(f.at(8));
        j.reason = f.size() > 9 ? f[9] : "";
        if (f.size() > 11)
            for (int k = 0; k < 2; ++k) {
                const size_t c = static_cast<size_t>((k ? j.b : j.a) >> 1);
                if (c >= now.texts.size() || now.texts[c].size() != std::stoul(f[10 + k])) { ts::secondlayer::Decided no; no.idle = "the feed is of another assembly"; return no; }
            }
        (j.exact ? d.joins : d.links).push_back(j);
    }
    d.log.push_back("fed joins=" + std::to_string(d.joins.size()) + " links=" + std::to_string(d.links.size()));
    return d;
}

}  // namespace

int main(int argc, char** argv) {
    ts::secondlayer::voter() = fed;
    return tesseract_main(argc, argv);
}
