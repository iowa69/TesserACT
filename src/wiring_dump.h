// TESSERACT_WIRING_DUMP=PREFIX: the graph and the reads as the wiring step (core_wiring.h) finds them, so that the step can be run again
// by itself. For development; the assembly does not change.
//   PREFIX.before.gfa   H k K | W letter_error E | S unitig letters depth | E unitig end other_unitig other_end
//   PREFIX.reads        number of reads and of paired reads, then one read a line; letters the engine does not trust are small
#pragma once

#include "graph.h"
#include "seqio.h"

#include <string>

namespace ts {
namespace wiringdump {

// False when a file could not be written whole; `error` says which.
bool write(const std::string& prefix, const UnitigGraph& g, const SequenceStore& reads, double letterError, std::string& error);

}  // namespace wiringdump
}  // namespace ts
