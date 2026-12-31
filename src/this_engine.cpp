// Which engine writes a save point (save_point.h): the checksum is that of the sources of this program, and so differs between the two.
#include "save_point.h"

#include "p2_provenance.h"
#include "version.h"

#ifndef TS_SOURCES
#define TS_SOURCES "unknown"      // the Makefile gives it (build/for_.../sources.h)
#endif

namespace ts { namespace save {

Engine thisEngine() { return {kVersion, TS_SOURCES, p2::gitCommit()}; }

}}  // namespace ts::save
