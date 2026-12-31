# TesserACT - de novo short-read assembler
#
# Two programs from one source: tesseract for isolates, metatesseract for metagenomes. Each has an engine of its own, and what only one of them
# needs is not in the other. The third engine has everything and is for the tests alone (src/program.h).

BIN       := tesseract-asm
METABIN   := metatesseract-asm
TRIALBIN  := tesseract-trial
MODELBIN  := tesseract-model
SRCDIR    := src
# What only one kind of sample needs has a folder of its own: isolates, metagenomes. All else is shared.
SRCDIRS   := $(SRCDIR) $(SRCDIR)/isolate $(SRCDIR)/meta
BUILDDIR  := build
PREFIX    ?= /usr/local

SOURCES   := $(foreach d,$(SRCDIRS),$(wildcard $(d)/*.cpp))
HEADERS   := $(foreach d,$(SRCDIRS),$(wildcard $(d)/*.h $(d)/*.inc))

# The files with a branch for one of the two programs. They are compiled for each of them (src/program.h says how), all others once.
BRANCHED  := assembler base_certainty carry_gate core_wiring end_solver end_stage envflags evidence_stage graph late_steps main one_place p2_emit \
             resolve resolve_odds rule_count rules strain_phase this_engine

objects    = $(patsubst $(SRCDIR)/%.cpp,$(BUILDDIR)/%.o,$(1))
branched   = $(patsubst %,$(BUILDDIR)/for_$(1)/%.o,$(BRANCHED))
# model_main.o owns a second main(); it links only into the model builder.
COREOBJS  := $(filter-out $(patsubst %,$(BUILDDIR)/%.o,model_main $(BRANCHED)),$(call objects,$(wildcard $(SRCDIR)/*.cpp)))
ISOOBJS   := $(call objects,$(wildcard $(SRCDIR)/isolate/*.cpp))
METAOBJS  := $(call objects,$(wildcard $(SRCDIR)/meta/*.cpp))
# The late steps are not cut up yet and call the isolate ones by name: until then these are in both engines.
OBJECTS   := $(COREOBJS) $(call branched,isolate) $(ISOOBJS)
METALINK  := $(COREOBJS) $(call branched,meta) $(METAOBJS) $(filter-out %/isolate_rules.o,$(ISOOBJS))
TRIALLINK := $(COREOBJS) $(call branched,trial) $(ISOOBJS) $(METAOBJS)
# The unit tests and the tools link against everything but the two files that own main().
UNITOBJS  := $(filter-out $(BUILDDIR)/for_trial/main.o,$(TRIALLINK))
MODELOBJS := $(UNITOBJS) $(BUILDDIR)/model_main.o
ALLOBJS   := $(sort $(OBJECTS) $(METALINK) $(TRIALLINK) $(MODELOBJS))
DEPS      := $(ALLOBJS:.o=.d)

UNITSRC   := tests/test_units.cpp
UNITBIN   := $(BUILDDIR)/test_units

CXX       ?= g++
CXXSTD    := -std=c++17
WARN      := -Wall -Wextra -Wno-unused-parameter
OPT       ?= -O3
# a*b+c stays two operations. A compiler that may use FMA instructions (-march=native, x86-64-v3 as the default of a system,
# every ARM) makes one of them with one rounding less, and then the same reads give other numbers on another computer.
FP        := -ffp-contract=off
INC       := $(addprefix -I,$(SRCDIRS))
CXXFLAGS  += $(CXXSTD) $(WARN) $(OPT) $(FP) $(INC) -pthread -MMD -MP
LDFLAGS   += -pthread
LDLIBS    += -lz

.PHONY: trial programcheck placescheck portcheck componenttest all native debug asan clean install uninstall test unittest check model flagcheck \
        envguard pytest recipecheck runnercheck savecheck staticcheck

# The model builder is deliberately NOT part of `all` or `install`. A model's value
# is in how its panel was assembled and what was withheld from it; a file of the
# right shape built from an arbitrary panel yields confident joins with nothing
# behind them. Users get bundled, checksummed models with `tesseract models download` and
# select them with --organism. Build the tool with `make model` if you are the one
# curating the panels.
all: $(BIN)

# Each of these rebuilds from scratch with different flags. Sub-makes rather
# than "clean $(BIN)" prerequisites, which make is free to run in either order
# under -j and which can therefore leave no binary at all.
native:
	@$(MAKE) --no-print-directory clean
	@$(MAKE) --no-print-directory OPT="-O3 -march=native -mtune=native" all

debug:
	@$(MAKE) --no-print-directory clean
	@$(MAKE) --no-print-directory OPT="-O0 -g3 -fno-omit-frame-pointer" all

# The model builder is linked here too: `make test` needs it (run_tests.sh builds a track
# model), and linking it later from these objects without the sanitizer flags fails.
# -fno-sanitize-recover: an UndefinedBehaviorSanitizer report ends the run. Recoverable, it
# went to stderr, which the end-to-end suite captures and discards, and the run exited 0.
asan:
	@$(MAKE) --no-print-directory clean
	@$(MAKE) --no-print-directory OPT="-O1 -g3 -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer" \
	         LDFLAGS="$(LDFLAGS) -fsanitize=address,undefined" all trial model

$(BIN): $(OBJECTS)
	$(CXX) $(OBJECTS) $(LDFLAGS) $(LDLIBS) -o $@

$(METABIN): $(METALINK)
	$(CXX) $(METALINK) $(LDFLAGS) $(LDLIBS) -o $@

# Every rule of both kinds, switched on by name on any sample; --meta asks for a metagenome. For the tests: never installed.
trial: $(TRIALBIN)
$(TRIALBIN): $(TRIALLINK)
	$(CXX) $(TRIALLINK) $(LDFLAGS) $(LDLIBS) -o $@

model: $(MODELBIN)

# The second layer (src/isolate/second_layer.h) on a finished run, a program of its own like the model builder.
second-layer: tools/second_layer_main.cpp $(UNITOBJS)
	$(CXX) $(CXXFLAGS) -MF $(BUILDDIR)/second_layer_main.d $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# All late steps (src/late_steps.h) on a finished run.
late-steps: tools/late_steps_main.cpp $(UNITOBJS)
	$(CXX) $(CXXFLAGS) -MF $(BUILDDIR)/late_steps_main.d $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# Every molecule its own copy of a shared piece (src/meta/own_copy.h) on a finished run.
own-copy: tools/own_copy_main.cpp $(UNITOBJS)
	$(CXX) $(CXXFLAGS) -MF $(BUILDDIR)/own_copy_main.d $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# The step of shared_flow.h on a finished graph and its reads, for checking its decisions against a truth.
shared-flow: tools/shared_flow_main.cpp $(UNITOBJS)
	$(CXX) $(CXXFLAGS) -MF $(BUILDDIR)/shared_flow_main.d $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# The question at the open contig ends (src/evidence_stage.h) on a finished run: for measuring, writes no assembly.
evidence-stage: tools/evidence_stage_main.cpp $(UNITOBJS)
	$(CXX) $(CXXFLAGS) -MF $(BUILDDIR)/evidence_stage_main.d $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# src/evidence.{h,cpp} on a prepared sample: the same numbers from both.
# Needs nothing but its own two files.
evidence-check: tools/evidence_main.cpp $(SRCDIR)/evidence.cpp $(SRCDIR)/evidence.h | $(BUILDDIR)
	$(CXX) $(CXXSTD) $(WARN) $(OPT) $(FP) -I$(SRCDIR) tools/evidence_main.cpp $(SRCDIR)/evidence.cpp -o $@

$(MODELBIN): $(MODELOBJS)
	$(CXX) $(MODELOBJS) $(LDFLAGS) $(LDLIBS) -o $@

$(BUILDDIR)/%.o: $(SRCDIR)/%.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

OBJDIRS   := $(addprefix $(BUILDDIR)/,isolate meta for_isolate for_meta for_trial)
$(BUILDDIR) $(OBJDIRS):
	@mkdir -p $@
$(ALLOBJS): | $(OBJDIRS)

$(BUILDDIR)/for_isolate/%.o: $(SRCDIR)/%.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -DTS_FOR_ISOLATES=1 -DTS_FOR_METAGENOMES=0 -c $< -o $@
$(BUILDDIR)/for_meta/%.o: $(SRCDIR)/%.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -DTS_FOR_ISOLATES=0 -DTS_FOR_METAGENOMES=1 -c $< -o $@
$(BUILDDIR)/for_trial/%.o: $(SRCDIR)/%.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -DTS_FOR_ISOLATES=1 -DTS_FOR_METAGENOMES=1 -c $< -o $@

# Phase 2 emit-B (F10 provenance): report.json records the commit the binary was built from. The
# commit goes into a generated header that is rewritten only when it changes, so p2_provenance.o is
# rebuilt exactly when the commit (or the dirty state of src/ and the Makefile) changes. Outside a
# checkout of this tree it reads "unknown".
GIT_TOP    := $(shell git -C $(CURDIR) rev-parse --show-toplevel 2>/dev/null)
GIT_HEAD   := $(if $(filter $(realpath $(CURDIR)),$(realpath $(GIT_TOP))),$(shell git -C $(CURDIR) rev-parse --short=12 HEAD 2>/dev/null))
GIT_DIRTY  := $(if $(GIT_HEAD),$(shell git -C $(CURDIR) diff --quiet HEAD -- src Makefile 2>/dev/null || echo +dirty))
GIT_COMMIT := $(or $(GIT_HEAD)$(GIT_DIRTY),unknown)
.PHONY: gitcommit-force
gitcommit-force:
$(BUILDDIR)/git_commit.h: gitcommit-force | $(BUILDDIR)
	@c='#define TS_GIT_COMMIT "$(GIT_COMMIT)"'; [ -f $@ ] && [ "$$(cat $@)" = "$$c" ] || echo "$$c" > $@
$(BUILDDIR)/p2_provenance.o: $(BUILDDIR)/git_commit.h
$(BUILDDIR)/p2_provenance.o: CXXFLAGS += -include $(BUILDDIR)/git_commit.h

# A save point says which engine wrote it (src/save_point.h): a checksum of all sources of this program and of this file, their names with them, so
# that two builds of the same sources are the same engine also without git, and any change makes another one. In a header like the commit above.
# SOURCESUM=... on the command line gives both programs the same word: with it, and with GIT_COMMIT=..., tests/check_programs.py --since compares engines.
sumof      = $(or $(SOURCESUM),$(shell cd $(CURDIR) && ls $(1) Makefile | LC_ALL=C sort | xargs cksum 2>/dev/null | cksum | cut -d' ' -f1),unknown)
SUM_isolate := $(call sumof,$(filter-out $(SRCDIR)/meta/%.cpp $(SRCDIR)/meta/%.inc,$(SOURCES) $(HEADERS)))
SUM_meta    := $(call sumof,$(filter-out %/isolate_rules.cpp,$(SOURCES) $(HEADERS)))
SUM_trial   := $(call sumof,$(SOURCES) $(HEADERS))
$(BUILDDIR)/for_%/sources.h: gitcommit-force | $(BUILDDIR)
	@mkdir -p $(@D); c='#define TS_SOURCES "$(SUM_$*)"'; [ -f $@ ] && [ "$$(cat $@)" = "$$c" ] || echo "$$c" > $@
define stamped
$(BUILDDIR)/for_$(1)/this_engine.o: $(BUILDDIR)/for_$(1)/sources.h
$(BUILDDIR)/for_$(1)/this_engine.o: CXXFLAGS += -include $(BUILDDIR)/for_$(1)/sources.h
endef
$(foreach v,isolate meta trial,$(eval $(call stamped,$(v))))

-include $(DEPS)
-include $(BUILDDIR)/test_units.d
-include $(BUILDDIR)/second_layer_main.d

# The tests that try the rules of both kinds, or ask for --meta, run on the trial engine; that the two engines which people get do the same as this one is
# the matter of programcheck.
#
# run_tests.sh builds a track model with tesseract-model (test 15c fails without it), and
# `check` reaches `test` before `flagcheck`, so the model builder is a prerequisite here.
test: $(BIN) $(METABIN) $(MODELBIN)
	@bash tests/run_tests.sh

flagcheck: $(TRIALBIN) $(MODELBIN) late-steps
	@bash tests/check_flags.sh ./$(TRIALBIN) ./$(MODELBIN)

# Tests run with every ambient TESSERACT_* removed, so an exported experiment environment can
# neither fail them nor mask what they check. Each test main() also clears the environment
# itself (tests/test_env.h); `envguard` below checks that the binaries do so on their own.
TESTENV = env $$(env | sed -n 's/^\(TESSERACT_[A-Za-z0-9_]*\)=.*/-u \1/p')

unittest: $(UNITBIN)
	@$(TESTENV) $(UNITBIN)

# Standalone component tests. Each owns main() and links against the library objects.
# Until 1.3.0 none of these had a build target, so none of them ever ran in `make check`.
# test_dev_fork_batch is a helper driven by tests/test_dev_fork_batch.py, not a test.
COMPSRC   := $(filter-out tests/test_units.cpp tests/test_dev_fork_batch.cpp,$(wildcard tests/test_*.cpp))
COMPBINS  := $(patsubst tests/%.cpp,$(BUILDDIR)/%,$(COMPSRC))

$(BUILDDIR)/test_%: tests/test_%.cpp $(UNITOBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# $(BIN) too (N14): test_v3_io_cli and test_v3_rel_coupling drive the built binary, and without
# it a fresh `make unittest componenttest` let test_v3_io_cli SKIP.
componenttest: $(BIN) $(COMPBINS)
	@set -e; for t in $(COMPBINS); do $(TESTENV) $$t; done

# Hostile-environment guard: every unit and component test, run directly (no TESTENV), must
# still pass (a) under the K2 experiment arm's environment, which aborted three resolver tests
# before they cleared it, and (b) with every TESSERACT_* name the sources read set to 1.
SRCFLAGS  = $(shell grep -ohE '"TESSERACT_[A-Z0-9_]+"' $(SOURCES) $(HEADERS) | tr -d '"' | sort -u)
K2ENV     := TESSERACT_COMMON_PREFIX=0 TESSERACT_MIN_FALLBACK_DEST=1000000000 \
             TESSERACT_REQUIRE_SUPPORT_SINGLE=1 TESSERACT_EXCLUDE_SHARED_REPEAT_SUPPORT=1
envguard: $(UNITBIN) $(COMPBINS)
	@set -e; mkdir -p $(BUILDDIR)/envguard; \
	for e in k2 all1; do \
	  if [ $$e = k2 ]; then vars="$(K2ENV)"; else vars="$(addsuffix =1,$(SRCFLAGS))"; fi; \
	  for t in $(UNITBIN) $(COMPBINS); do \
	    log=$(BUILDDIR)/envguard/$$(basename $$t).$$e.log; \
	    env $$vars $$t > $$log 2>&1 || { echo "envguard: $$t failed under the $$e environment:"; tail -5 $$log; exit 1; }; \
	  done; \
	done; \
	echo "envguard: $(words $(UNITBIN) $(COMPBINS)) tests pass under the K2 environment and with $(words $(SRCFLAGS)) source flags set to 1"

# The python integration tests. The fork-batch helper #includes dev_fork_batch.cpp, so it
# links without dev_fork_batch.o (the test_% pattern rule would give duplicate symbols).
# PYTEST_BASELINE defaults to the binary under test, and then the A/B identity checks prove
# self-consistency only; point it at a release binary for a real A/B comparison.
FORKOBJS  := $(filter-out $(BUILDDIR)/dev_fork_batch.o,$(UNITOBJS))
FORKBIN   := $(BUILDDIR)/test_dev_fork_batch
PYTEST_BASELINE ?= $(CURDIR)/$(BIN)
$(FORKBIN): tests/test_dev_fork_batch.cpp $(FORKOBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) $< $(FORKOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# The assembler with a list of joins from a file in place of the second layer's vote (tests/second_layer_feed.cpp).
FEEDBIN   := $(BUILDDIR)/tesseract-asm-feed
.PHONY: second-layer-feed
second-layer-feed: $(FEEDBIN)
$(FEEDBIN): tests/second_layer_feed.cpp $(UNITOBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) $< $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

pytest: $(BIN) $(FORKBIN)
	@python3 tests/test_check_outputs.py
	@d=$$(mktemp -d "$${TMPDIR:-/tmp}/tesseract-pytest.XXXXXXXX"); set -e; \
	python3 tests/test_ec_memory_budget.py $(CURDIR)/$(BIN) $(PYTEST_BASELINE) $$d/ec > $$d/ec.log; \
	python3 tests/test_dev_fork_batch.py --binary $(CURDIR)/$(BIN) --baseline $(PYTEST_BASELINE) \
	        --helper $(CURDIR)/$(FORKBIN) --out $$d/fb; \
	rm -rf $$d; echo "python integration tests passed (EC memory budget, dev fork batch)"

# The conda recipe, checked against this tree: version, installed files, test commands and
# the package test, with the compile replaced by the binary already built here.
recipecheck: $(BIN) $(METABIN)
	@bash tests/check_conda_recipe.sh

# The bash runner against a stand-in engine (retries, option parsing, figure quoting, summary lines).
runnercheck:
	@bash tests/check_runner.sh

# Header dependencies of the test binaries (tests/test_env.h and the library headers).
-include $(patsubst %,%.d,$(COMPBINS) $(FORKBIN) $(FEEDBIN))

$(UNITBIN): $(UNITSRC) $(UNITOBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) $(UNITSRC) $(UNITOBJS) $(LDFLAGS) $(LDLIBS) -o $@

# The C++ libraries of Linux and of a Mac put equal items in different orders and draw different random numbers, and then the
# same reads give two assemblies. src uses steady_sort.h and steady_random.h instead. (The sorts in selfcal.cpp have no equals.)
portcheck:
	@if grep -nE 'std::(sort|shuffle|sample|[a-z_]+_distribution) *[(<]' $(filter-out $(SRCDIR)/selfcal.cpp $(SRCDIR)/steady_sort.h $(SRCDIR)/steady_random.h,$(SOURCES) $(HEADERS)); then \
	  echo "portcheck: FAILED, use steady::sort (steady_sort.h) or the draws of steady_random.h"; exit 1; else echo "portcheck: passed"; fi

# Small cases that show what one rule does at one place (tests/places). The drawn ones run everywhere, the real ones where their reads are.
placescheck: $(TRIALBIN)
	@python3 tests/places/run.py --asm $(CURDIR)/$(TRIALBIN)

# A run that goes on from a save point is the run in one piece; and every object that lives outside of a run is known (save_point.h).
savecheck: $(TRIALBIN)
	@python3 tests/check_save_points.py --asm $(CURDIR)/$(TRIALBIN)
staticcheck: $(TRIALBIN)
	@python3 tests/check_statics.py $(BUILDDIR)

# Each program holds nothing of the other, and does what the trial engine does for its kind of sample.
programcheck: $(BIN) $(METABIN) $(TRIALBIN)
	@python3 tests/check_programs.py

# Everything: unit tests then the end-to-end suite.
check: portcheck unittest componenttest envguard test flagcheck pytest recipecheck runnercheck placescheck staticcheck savecheck programcheck

# `tesseract` and `metatesseract` are the only commands on the PATH. What they share, their engines and the model fetcher are helpers in
# libexec/tesseract; the organism-detection sketch goes to share/tesseract.
LIBEXEC := $(DESTDIR)$(PREFIX)/libexec/tesseract
SHARE   := $(DESTDIR)$(PREFIX)/share/tesseract
install: $(BIN)
	@install -d $(DESTDIR)$(PREFIX)/bin $(LIBEXEC) $(SHARE)
	@install -m 755 tesseract $(DESTDIR)$(PREFIX)/bin/tesseract
	@install -m 644 scripts/tesseract-run $(LIBEXEC)/tesseract-run
	@install -m 755 $(BIN) $(LIBEXEC)/$(BIN)
	@install -m 755 scripts/tesseract-get-models $(LIBEXEC)/tesseract-get-models
	@install -m 755 scripts/tesseract-draw-graph $(LIBEXEC)/tesseract-draw-graph
	@install -m 644 scripts/models.sha256 $(LIBEXEC)/models.sha256
	@install -m 644 models/om2detect.sketch $(SHARE)/om2detect.sketch
	@echo "installed $(DESTDIR)$(PREFIX)/bin/tesseract"

uninstall:
	@rm -f $(DESTDIR)$(PREFIX)/bin/tesseract $(DESTDIR)$(PREFIX)/bin/metatesseract
	@rm -rf $(LIBEXEC) $(SHARE)

clean:
	@rm -rf $(BUILDDIR) $(BIN) $(METABIN) $(TRIALBIN) $(MODELBIN) second-layer late-steps own-copy shared-flow evidence-stage evidence-check

.PHONY: om2clonaltest
# C4 end-to-end test on synthetic clonal panels (a clone, a novel IS, a clone missing an IS, a rearranged clone),
# with and without the layout; drives the built binaries. Not part of `check` (about 5 minutes).
om2clonaltest: $(BIN) $(MODELBIN)
	@d=$$(mktemp -d "$${TMPDIR:-/tmp}/tesseract-om2clonal.XXXXXXXX"); set -e; \
	python3 tests/om2_clonal_e2e.py --asm $(CURDIR)/$(BIN) --model $(CURDIR)/$(MODELBIN) --out $$d --threads 2; \
	rm -rf $$d
