// Where the reads are kept for the steps that go through all of them again and again (memory_plan.h: place()), asked anew at the beginning of every
// large step: what is free, for the machine, for a box or container and by --max-memory, and what the step needs. Reads that stand in the way leave the memory
// for a file beside the results, and where the disk has no room either, the gz files are read again. No letter of the result depends on it.
#pragma once

#include <string>
#include <vector>

#include "base_certainty.h"
#include "memory_plan.h"

namespace ts {
class SequenceStore;
namespace readsplace {

// For --meta alone (memplan::lean()): one genome keeps its reads as assembler.cpp's keepReads() says, and all below does nothing.
// At the start of a run, which holds the folder: that of the results. None, and nothing is written to the disk. Forgets the run before, and removes what
// a killed one has left there.
void folder(const std::string& path);
void none();                                              // a run that asks for nothing of this: the rest does nothing
void leave(double bytes);                                 // on that disk, for the results that are still to be written

// The letters and the qualities as sequenced, hidden from every step but the judge of the ladder (SequenceStore::hideOriginals()), who goes through them in order once or
// twice a rung: into a file beside the results until the last rung is done, where they are many and the machine has no room to spare for them.
void laySequenced(SequenceStore& reads);

// Before the first of these steps: unpacks and packs the reads once, if they are kept.
void begin(std::vector<certainty::Library>& libraries, const memplan::Late& s, const char* step);
// Before a large step of this kind on the same records; or one that knows what it needs beside the reads and what is in use, and for all calls at once.
void again(const std::vector<certainty::Library>& libraries, memplan::Work kind, const char* step);
void again(const std::vector<certainty::Library>& libraries, double needs, double calls, const char* step);
double needed(const std::vector<certainty::Library>& libraries, memplan::Work kind);      // what the first of the two asks for; 0 where nothing is asked
// Whether a step can have so many bytes at all: of the machine with its free swap, or of a box. For a step that is left out where it cannot, for the system
// ends a program that takes more than there is. --max-memory does not count here: nobody ends a run for it, and no letter of the result depends on it.
bool possible(double bytes);
void atMost(double bytes);                                // for tests: possible() finds no more than that; 0: what there is

// All that is kept in memory goes, and the gz files are read again: when a list that has to come back finds no room. While nobody reads. False: nothing was there.
bool letGo();

// What was chosen, step by step, for report.json: a list of objects. Empty: nothing was asked.
std::string json();

}  // namespace readsplace
}  // namespace ts
