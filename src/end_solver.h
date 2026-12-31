// What follows every contig end, and how sure that is.
//
// An end is asked with its own molecules: those with one read surely in this copy of the contig's bases. The graph behind the end is laid
// out as a tree of walks; every walk is a hypothesis, and so is "something that the graph does not hold". Each molecule weighs them by
// the fit of its bases and by its length; the share of foreign molecules, the reading errors, the lengths and how often two versions
// stand behind one end are learned from the library. Walks into the same contig end at the same distance are one possible join, and its
// posterior is that of "this, and nothing else, follows": p; or of "this follows at least one of the copies": exist.
//
// A join is written from p = 0.99 on. What can only take it back: bases or lengths of the molecules that the way does not explain; the
// partner's own molecules; a partner whose beginning stands twice while the whole of it does not (by depth); a chain that would lead
// from one copy of a repeat into another; a loop. Where the graph has no way on, end_bridge.h is asked.
//
// The answer is the same with every number of threads, and in every order and on either strand of the contigs.
#pragma once

#include <functional>

#include "end_relatives.h"
#include "end_state.h"

namespace ts {
namespace endsolver {

using endstate::Answer;
using endstate::Decision;
using endstate::State;
using endstate::string;
using endstate::vector;

struct Params {                      // for tests: one part of it at a time
    bool forkCheck = true;           // the question whether the partner's beginning stands twice
    bool bridges = true;             // the places without a way in the graph
    double relatives = 0;            // a join that holds in a part of the sample is given up when a relative that the assembly does not hold
                                     // is behind its molecules more often than once in so many + 1 (end_relatives.h); 0: not asked
    std::function<bool(double, const char*)> room;      // --meta: asked before a part takes so many bytes; false: it is left out
};

struct Way {                         // walks that enter the same contig end by the same segments
    int b = -1;                      // the contig end entered; -1: unknown, or it leaves the graph; -2: several contig ends fit
    int gap = 0;                     // bases between the two ends (negative: they overlap)
    vector<int> walk;                // oriented segments strictly between the two that the contigs stop in
    double mass = 0;                 // unnormalised: sum over its hypotheses of prior * likelihood
    double shared = 0;               // ... and of "this and another way of the same join, both in the sample"
    double lbest = -1e300;
    int best = -1;                   // its best hypothesis (node of the tree)
    int b2 = -1, gap2 = 0;           // the contig end entered after b has been passed whole (-1: none within the horizon)
    vector<int> walk2;
};
struct Partner {                     // all ways to the same contig end at the same distance: one possible join
    int b = -1, gap = 0;
    double p = 0;                    // posterior of "this, and nothing else, follows the end"
    double exist = 0;                // posterior of "this follows the end in at least a part of the sample"
    double sup = 0, against = 0;     // molecules that speak for it alone; that it cannot explain although another hypothesis can
    vector<int> cls;                 // its ways, the best first
    string text, guess;              // N where ways of weight differ; the letters of the best way
    int trimA = 0, trimB = 0;
    bool textOk = false;
    bool denied = false;             // all of the molecules, but for as many as are foreign, show another base or another distance
    int b2 = -1, gap2 = 0;           // what follows the partner when it is passed whole, and the same for that
    double p2 = 0;
    string text2, guess2;
    int trimA2 = 0, trimB2 = 0;
    bool ok2 = false;
    vector<endrelatives::Witness> seen;  // its molecules, laid on the contig and the way: only when asked for
};
struct EndResult {
    int a = -1;
    bool asked = false;
    string note;
    int horizon = 0, mols = 0;
    vector<Way> cls;
    vector<Partner> grp;             // the best first
    double pBoth = 0;                // posterior of "the sample holds two different continuations"
    bool loop = false;               // a walk out of this end comes back to the piece it left (tandem repeat, small circle)
    int ways = 0, nAll = 0, nLow = 0;// contig ends the graph offers; molecules; those that the heaviest of them cannot explain
};

Answer solve(const State& state, int threads, const Params& params = {}, vector<EndResult>* keep = nullptr);

}  // namespace endsolver
}  // namespace ts
