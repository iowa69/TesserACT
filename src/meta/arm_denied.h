// TESSERACT_ARM_DENIED: a join over a shared piece that the arm's own fragments deny. For --meta alone.
//
// Two arms lead into a shared piece, one way leads out of it. The resolver joins one of the arms with the way behind the piece, by pairs and depth, and is right in 9 of 10
// cases. Where it is not, the way of that arm was lost from the graph, and in 4 of 5 cases it is the other arm that goes on. Nothing in the
// graph says so; the arm's own fragments do (own_fragments.h). Every such join in the finished chains is asked, for the arm that was taken and for its rivals:
//   the arm goes on                                            nothing changes
//   it does not, and the fragments of a rival do not speak against it      the rival takes its place, if its end there is free
//   both are denied, or the rival is joined to something else there        the place stays open
//
// What a denial is worth is measured in the sample, not set. One fragment of twelve is little and five of five are much, but how much depends on the errors, on
// glued fragments, on strangers that share the arm's last letters, and all of them are there as well where nothing can be wrong: inside a unitig. So
// the same own fragments are asked in the other direction, too, over as many letters of the arm itself; where it is too short, those of a letter inside another unitig.
// How often a letter that one own fragment reaches, or two, or four, is denied there says what a denial means that means nothing, against the letters of the question that no more reach:
// the far end of what the fragments show is misread more often than the rest. What a denial looks like where an arm does not go on is learned from all forks together, with
// how often the arm that was taken goes on, a rival, both or none (expectation-maximisation; no fork is judged by what itself has told). It is told by the own fragments, by those of
// them at the denied place, by how often the other letter stands in the whole sample against the arm's own depth (once: an error; as deep as the arm: its own; far deeper: a
// stranger's), and by the place.
//
// It runs on the finished chains and not in the search for a partner: the right arm is often no candidate there (deeper than one molecule may be), and only now is it
// known whether its end is taken. The end of a contig may absorb the piece and the way behind it (the common prefix); that is the same claim, and it is asked too.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "graph.h"
#include "own_fragments.h"

namespace ts {
namespace armdenied {

// ---- what a denial is worth ---------------------------------------------------------------------
struct Sign { uint32_t own = 0, denied = 0, other = 0, at = 0; std::array<uint16_t, ownfrag::kReached> reached{}; };      // ownfrag::Answer
inline Sign signOf(const ownfrag::Answer& a) { return {a.fragments, a.denied, a.other, a.at, a.reached}; }
enum class Do { Keep, Swap, Open };
class Worth {
public:
    // `inside`: measures(). `forks`: the arm that was taken and its rival; no own fragments (own = 0): nothing known of it, or no rival.
    void learn(const std::vector<Sign>& inside, const std::vector<std::pair<Sign, Sign>>& forks);
    double goesOn(const Sign& taken, const Sign& rival) const { return look(taken, rival).taken; }      // P(some molecule of the arm that was taken goes on)
    double rivalGoesOn(const Sign& taken, const Sign& rival) const { return look(taken, rival).rival; }
    Do what(const Sign& taken, const Sign& rival) const;     // what is likelier than not
    double both = 0.25, taken = 0.25, rival = 0.25, none = 0.25;
    uint32_t middle = 0;                                     // half of the denied places are nearer than this one
private:
    struct Cell { int own = 0, denied = 0, kind = 0; bool operator<(const Cell& o) const { return own != o.own ? own < o.own : denied != o.denied ? denied < o.denied : kind < o.kind; } };
    struct Seen {                                            // arms with a sign, and how they add up
        std::map<Cell, double> cell;
        std::map<std::pair<int, int>, double> group;         // own fragments, denied ones
        std::map<int, double> own, kind;
        double denied = 0;
        void add(const Cell& c, double n);
    };
    struct Case { double taken = 1, rival = 1, against = 1; };      // against: P(the rival's sign | it does not go on) / P(... | it does)
    struct Side {                                            // one arm of a fork
        Cell cell;                                           // own < 0: nothing is known of it
        double inside = 1;                                   // P(its sign | it goes on); 1 where it is not denied: what does not go on is, and that alone tells
        bool operator<(const Side& o) const { return cell < o.cell || (!(o.cell < cell) && inside < o.inside); }
    };
    using Two = std::pair<Side, Side>;
    Cell cellOf(const Sign& s) const;
    Side sideOf(const Sign& s) const;
    double misread(const Sign& s, const Cell& c) const;      // P(denied so | it goes on)
    double gone(const Cell& c, double without) const;        // P(denied so | it does not)
    Case look(const Two& f, std::pair<double, double> without, double* sums = nullptr) const;
    Case look(const Sign& taken, const Sign& rival) const;
    using Reached = std::array<double, ownfrag::kReached>;
    Seen inside_, every_, lost_;                             // the measures, and all of them as if they had one depth (own = 0)
    std::map<int, Reached> letters_, wrong_;                 // of the measures, by own fragments (-1: all): letters that so many own fragments reach, arms that so many of them deny
    std::map<int, int> alikeDenied_, kinds_;                 // the classes of denials there are for each class of own fragments; the kinds
    std::map<std::pair<int, int>, int> groups_;
    std::map<Two, std::pair<double, double>> gave_;          // what one such fork gave to lost_: the arm that was taken, the rival
};

// Letters inside the unitigs, for the arms that are too short to be asked in themselves: any letter that has as many behind it in its unitig as the question.
class Inside {
public:
    explicit Inside(const UnitigGraph& g);
    double places(size_t letters) const;                     // side by side
    ownfrag::View view(double at, size_t letters) const;     // at: 0 to 1, over all of them
private:
    const UnitigGraph& g_;
    std::vector<uint32_t> unitig_;                           // the longest first
    std::vector<size_t> before_;                             // letters of those before it, and of all
    size_t longEnough(size_t letters) const;
};
// The views that measure: for every question (letters asked, letters its arm has itself before its last own one) one as long, of the arm itself (`self`) or, evenly spread, from inside a
// unitig. `reach`: how far a question may reach at all, as far as there is room for as many measures as questions. Farther away one fragment is often all there is, and one misread letter of it denies.
struct Asked { size_t letters = 0, within = 0; };
std::vector<ownfrag::View> measures(const UnitigGraph& g, const std::vector<Asked>& questions, size_t least, size_t& reach, const std::function<ownfrag::View(size_t question, size_t letters)>& self);

// ---- on the chains ------------------------------------------------------------------------------
using Path = std::vector<uint64_t>;                          // unitig << 1 | orientation, as in resolve.cpp
struct Bars {                                                 // where the end of a contig does not go on into what the graph offers as its only way
    std::map<std::pair<uint64_t, uint64_t>, bool> at;        // (arm, piece), read outward: true: not even into the piece; false: not beyond it
    bool into(uint64_t arm, uint64_t piece) const { const auto i = at.find({arm, piece}); return i != at.end() && i->second; }
    bool beyond(uint64_t arm, uint64_t piece) const { return at.count({arm, piece}) > 0; }
};
struct Setting {
    bool act = false;                                        // false: only the log
    bool trace = false;                                      // a line for every fork
    int threads = 1;
    size_t reach = 0;                                        // letters behind the arm that a fragment can show
    double prefix = 0;                                       // letters that the end of a contig absorbs at most
    double perDepth = 1;                                     // reads over a letter, per unit of a unitig's depth
};
struct Stats {
    size_t forks = 0, joined = 0, inside = 0, reach = 0;     // places asked, those that a chain has joined; letters asked where nothing can be wrong; letters behind the arm at most
    size_t swapped = 0, opened = 0, taken = 0, barred = 0, moved = 0;      // opened: with `taken`, where the rival is joined to something else; moved: changed before
    Worth worth;
    ownfrag::Stats asked;
    double bytes = 0;
    bool room = true;
};
using Room = std::function<bool(double bytes)>;              // may it take so much?
Stats run(const UnitigGraph& g, std::vector<Path>& chains, const Setting& s, const ownfrag::Fragments& fragments, Bars& bars, const Room& room = {});
void logStats(const Stats& s, bool act);
// The same question where there is no other arm to ask, of the letters that a copy writes behind an arm (own_copy.h): for every way the first letter from text[own] on that its
// arm does not go on with, SIZE_MAX where it does. `inside`: measures().
struct Ends { std::vector<size_t> at; std::vector<Sign> signs; Worth worth; ownfrag::Stats asked; };
Ends ends(const std::vector<ownfrag::View>& ways, const std::vector<ownfrag::View>& inside, size_t skip, const ownfrag::Fragments& fragments, int threads);

// The change of one place where a chain goes arm, piece, next. Swap: the rival's chain takes the arm's side of it, if the rival's end there is free or its chain goes the same
// way already. Otherwise the place is opened. False: no chain goes there any more.
class Chains {
public:
    Chains(std::vector<Path>& chains, const std::vector<uint32_t>& unitigs);  // those that change() will be asked about
    enum class Done { Swapped, Opened, Taken, Moved };       // Taken: opened, for the rival is joined to something else
    Done change(uint64_t arm, uint64_t piece, uint64_t next, uint64_t rival, bool swap);
private:
    void forget(uint32_t c);
    void add(uint32_t c);
    std::vector<Path>& chains_;
    std::map<uint32_t, std::vector<uint32_t>> where_;        // unitig -> the chains that hold it
};

}  // namespace armdenied
}  // namespace ts
