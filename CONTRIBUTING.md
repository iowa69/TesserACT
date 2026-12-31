# Contributing

Thanks for looking. A few things worth knowing before you start.

## The standard this project holds itself to

Every claim about behaviour in this repository is expected to be backed by a
measurement, and the measurement is expected to be on enough data to mean
something. Several changes in this codebase looked like clear wins on five
isolates and turned out to be neutral or harmful on forty. If you are changing
anything that affects an assembly, say what you measured it on.

That cuts both ways: an alternative that measures worse is a useful result, and
a comment recording the alternative and the number that rejected it is worth
keeping so the same argument does not have to be made twice.

## Before opening a pull request

```sh
make check      # unit tests, end-to-end tests, the flag suite, and the smaller checks
```

All of it must pass. `make asan` builds with AddressSanitizer and
UndefinedBehaviorSanitizer if you are chasing something subtle.

The main suites cover different things:

- `make unittest` — k-mer encoding at every k that spans a word boundary, the
  open-addressed table against `std::unordered_map`, the banded identity, and
  the bidirected graph invariant after every simplification operation.
- `make test` — end-to-end on synthetic genomes it generates itself, including
  that a repeat the fragments *cannot* span is left unjoined rather than
  guessed at.
- `make flagcheck` — every documented flag parses, changes behaviour, and
  rejects nonsense. A flag that is documented but silently ignored fails
  nothing at runtime, which is why this suite exists.

## Two programs from one source

`tesseract` assembles isolates, `metatesseract` metagenomes. Each has an engine of
its own, `tesseract-asm` and `metatesseract-asm`. A change for metagenomes must not
reach an isolate, so where a thing goes matters:

- **A new file** that only one of them needs goes to `src/isolate` or `src/meta`,
  all others to `src`. Move a file in a commit of its own, without edits: open
  branches then follow it.
- **A switch** (`TESSERACT_...`) that only metagenomes have is a row in
  `src/meta/meta_switches.inc`, any other one in `src/envflags.cpp`. `tesseract-asm`
  does not know the first kind and stops if its code asks for one.
- **A default** is a row in the table of the program: `src/isolate/isolate_rules.cpp`
  or `src/meta/meta_rules.cpp`. The tables are complete and do not inherit from each
  other. When a rule is new for isolates, `tests/test_rules.cpp` fails until the table
  for metagenomes says something about it, too: on or off.
- **A call from a shared file into `src/meta`** is written
  `if constexpr (kMeta) if (...) { ... }`, and a switch is asked with
  `kMeta && env::on("TESSERACT_...")`. The file needs `#include "program.h"` and its
  name in the list `BRANCHED` of the Makefile; it is then compiled for each program.
  Without the branch `tesseract-asm` does not link. Never put an `else` behind such a
  branch: an isolate would lose it.
- **Tests and experiments** run on `tesseract-trial` (`make trial`). It holds the rules
  of both, takes `--meta`, and is never installed. `make programcheck` shows that the
  two real engines do what it does, and that neither holds what is not its own.

After a change for metagenomes, `python3 tests/check_programs.py --since COMMIT` says
whether `tesseract-asm` is still the same file. If it is, nothing that was measured on
isolates has to be measured again. If it is not, it was not a change for metagenomes
alone.

## Style

Match the surrounding code. Comments explain *why*, not *what* — the code
already says what it does. If a constant is load-bearing, the comment should
say what happens when it moves, ideally with the number that was measured.

## Reporting a problem

An assembly that comes out wrong is much easier to diagnose with:

- the exact command line,
- the TesserACT version (`tesseract --version`),
- `report.json` from the output directory,
- read length, approximate coverage, and expected genome size.

If the reads can be shared, that helps enormously. If they cannot — which is
often the case for clinical isolates — `report.json` plus the command line is
usually enough to narrow it down.

## Licence

MIT. By contributing you agree your contribution is licensed under it.
