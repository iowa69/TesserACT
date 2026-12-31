// Where a solver for the knots of the assembly graph is plugged in (TESSERACT_ROUTE_SOLVER, route_knots.h).
//
// A knot is what lies between long single-copy pieces of the graph (its ends): repeats, bubbles, loops. The
// genome enters by one end and leaves by another; the solver says by which one, and over which pieces.
// This file holds the questions and the answers only, so that the solver behind it can be exchanged:
//   - the graph side (route_knots.cpp) knows no solver: it cuts the knots out, reads the read files, asks,
//     compares the two ends of a join and hands the walks to the resolver;
//   - a solver knows no unitig, no file and no flag.
// To try another solver: derive from Solver, write a make...() for it, name it in makeKnotSolver().
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace ts {
namespace knots {

// A piece of the graph in one direction: 2 * i = piece i as written, 2 * i + 1 = its reverse complement.
using Side = int;

struct Piece {
    std::string seq;
    double depth = 0;
    bool end = false;           // long and single-copy: a walk starts and ends here and never runs through it
};
struct Link { Side from, to; int overlap; };        // the last `overlap` bases of `from` are the first of `to`
struct Pair { std::string a, b; };                  // both reads as sequenced

struct Knot {
    std::vector<Piece> pieces;
    std::vector<Link> links;                        // each link once, in either reading direction or both
    std::vector<Side> exits;                        // the ends, turned so that the knot follows them
    std::vector<Pair> pairs;                        // every pair with a read on a piece of the knot (more do no harm)
    std::function<int(const std::string&)> elsewhere;   // fewest mismatches of a read anywhere in the whole graph; 1000 = nowhere
};

// The solver's word on one exit. `walk` runs from `from` to another end; empty = it has none to offer.
struct Answer {
    Side from = 0;
    std::vector<Side> walk, second;                 // the likeliest walk and the runner-up
    double p = 0, p2 = 0;                           // probability that the walk is right, letter by letter, and that the second is
    std::string why;                                // what stands against the walk most; for the log
    std::string more;                               // the solver's own numbers, "name=value ..."; for the log
    double work = 0;                                // what was spent on it, in the unit of makeRouteSolver's limit; for the log
};

// What there is to learn from, once per library.
struct Library {
    std::vector<std::string> single;                // single-copy pieces of the graph
    std::vector<Pair> pairs;                        // pairs drawn at random from all of the library
    double kept = 1;                                // the share of the library's pairs that was drawn
    int word = 0;                                   // k of the graph (overlap + 1)
    int threads = 1;                                // to learn with; what is learned does not depend on it
};

class Solver {
public:
    virtual ~Solver() = default;
    virtual const char* name() const = 0;
    // Learns the library and examines itself on it. False: not to be asked for this library, `report` says why.
    virtual bool learn(Library&& library, std::string& report) = 0;
    // One answer per exit, in the order of `exits`. Many threads ask at once; the same knot gives the same
    // answer whatever else runs. Must come to an end by itself: work is limited, not time.
    virtual std::vector<Answer> solve(Knot&& knot) const = 0;
};

// limit: work allowed for a single solve, about the seconds it takes on a machine of 2024.
std::unique_ptr<Solver> makeRouteSolver(double limit = 60);     // route_solver.cpp
std::unique_ptr<Solver> makeKnotSolver();           // the one the engine uses

}  // namespace knots
}  // namespace ts
