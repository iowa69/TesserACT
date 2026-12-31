#!/usr/bin/env bash
# Install TesserACT.
#
#   ./install.sh                 in a terminal, walks you through it step by step;
#                                anywhere else (a script, CI, a pipe) installs
#                                straight into the active conda env, or into
#                                ~/.local if conda is not active
#   ./install.sh --guided        force the step-by-step version
#   ./install.sh --no-prompt     force the silent version, never asks anything
#   ./install.sh --prefix DIR    install into DIR/bin
#   ./install.sh --conda-env NAME
#                                create (or reuse) that conda environment from
#                                conda/environment.yml, then install into it
#
# TesserACT needs only a C++17 compiler, zlib and pthreads. The conda environment
# is for the tools around it -- mash to choose a model panel, QUAST to score
# against a reference, Bandage to look at the graph.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
prefix=""
env_name=""
guided=""
nargs=$#

while [ $# -gt 0 ]; do
    case "$1" in
        --prefix)     prefix="${2:?--prefix needs a directory}"; shift 2 ;;
        --conda-env)  env_name="${2:?--conda-env needs a name}"; shift 2 ;;
        --guided)     guided=1; shift ;;
        --no-prompt|--yes) guided=0; shift ;;
        -h|--help)    sed -n '2,17p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *)            echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

# Guided by default, but only when there is a person there to answer. A script, a CI job or
# `curl ... | bash` has no terminal on stdin, so it gets exactly the old silent behaviour and
# nothing ever blocks waiting for an answer that cannot come. Passing any flag also means the
# caller already knows what they want, so it stays silent then too.
if [ -z "$guided" ]; then
    if [ "$nargs" -eq 0 ] && [ -t 0 ] && [ -t 1 ]; then guided=1; else guided=0; fi
fi

cxx="${CXX:-g++}"

say() { printf '\033[36m==>\033[0m %s\n' "$*"; }
die() { printf '\033[31merror:\033[0m %s\n' "$*" >&2; exit 1; }
ok()  { printf '  \033[32m[ok]\033[0m   %s\n' "$*"; }
bad() { printf '  \033[31m[--]\033[0m   %s\n' "$*"; }
step() { printf '\n\033[1m%s\033[0m\n' "$*"; }

# Reads one line from the terminal, not from stdin: stdin may be the pipe this script was
# fetched through, and reading the rest of the script as an answer is a memorable way to
# break an install. Returns the default on EOF or an empty line -- and `read` returning
# non-zero at EOF must not trip `set -e`, hence the `|| true`.
ask() {
    local promptline="$1" default="$2" reply=""
    printf '%s [%s]: ' "$promptline" "$default" > /dev/tty
    IFS= read -r reply < /dev/tty || true
    printf '%s' "${reply:-$default}"
}

yesno() {
    local promptline="$1" default="$2" reply
    reply="$(ask "$promptline" "$default")"
    # tr rather than ${reply,,}: that expansion is bash 4 and this script runs under whatever
    # /usr/bin/env bash finds, which on macOS is still 3.2 -- where it is a parse error, so it
    # would kill the script outright, guided or not.
    reply="$(printf '%s' "$reply" | tr '[:upper:]' '[:lower:]')"
    case "$reply" in y|yes) return 0 ;; *) return 1 ;; esac
}

# zlib is the only dependency beyond a compiler, and the way it goes missing is not "not
# installed" -- it is installed under a conda prefix that the system compiler does not search.
# That is the default state of a machine with miniconda on it. The README documented the CPATH
# workaround and left the installer to fail mid-build with a bare
# `zlib.h: No such file or directory`, which is the least actionable error a first-time user
# can be handed. Probe it, apply the conda fix here, and only give up if that does not work.
zlib_ready() {
    printf '#include <zlib.h>\nint main(){ return zlibVersion() == 0; }\n' \
        | "$cxx" -std=c++17 -x c++ - -lz -o /dev/null 2>/dev/null
}

ensure_zlib() {
    zlib_ready && return 0
    if [ -n "${CONDA_PREFIX:-}" ] && [ -r "$CONDA_PREFIX/include/zlib.h" ]; then
        export CPATH="$CONDA_PREFIX/include${CPATH:+:$CPATH}"
        export LIBRARY_PATH="$CONDA_PREFIX/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"
        zlib_ready && return 0
    fi
    return 1
}

zlib_advice() {
    printf '\n'
    say "TesserACT needs the zlib development headers. Copy the line for your system:"
    printf '\n      Ubuntu / Debian   sudo apt install zlib1g-dev\n'
    printf '      Fedora / RHEL     sudo dnf install zlib-devel\n'
    printf '      conda             conda install -c conda-forge zlib\n'
    printf '      macOS             xcode-select --install\n\n'
}

# Plain ASCII on purpose. This is the first thing a new user sees, and it is seen over ssh,
# in a Windows terminal and in whatever locale the machine happens to have; box-drawing
# characters turn into mojibake in all three.
banner() {
cat <<'BANNER'

        #####################################
        ##                                 ##
        ##\  ###########################  /##
        ##   ##                       ##   ##
        ##   ##   T E S S E R A C T   ##   ##
        ##   ##                       ##   ##
        ##/  ###########################  \##
        ##                                 ##
        #####################################

  A short-read assembler for bacterial genomes.
  Giovanni Lorenzin, IOWA-BioTech

BANNER
}

[ "$guided" = 1 ] && banner

# ---- what this machine has -------------------------------------------------
# Checked up front and all at once. The alternative -- failing at the first missing tool --
# makes someone install one thing, re-run, and discover the next one; five minutes each time.
if [ "$guided" = 1 ]; then
    step "Step 1 of 5: checking what this computer already has"
    missing=()
    shatool=sha256sum; command -v sha256sum >/dev/null 2>&1 || ! command -v shasum >/dev/null 2>&1 || shatool=shasum   # macOS
    for tool in "$cxx" make curl "$shatool"; do
        if command -v "$tool" >/dev/null 2>&1; then ok "$tool"; else bad "$tool -- missing"; missing+=("$tool"); fi
    done
    if [ "${#missing[@]}" -gt 0 ]; then
        printf '\n'
        say "Some tools are missing. On Ubuntu or Debian, copy this line and run it:"
        printf '\n      sudo apt install build-essential curl coreutils\n\n'
        say "On a Mac: xcode-select --install"
        die "install those first, then run ./install.sh again"
    fi
    # Checked here rather than at the build, so every missing piece is reported while the user
    # is still being asked questions instead of three minutes into a compile.
    if ensure_zlib; then
        ok "zlib${CPATH:+ (found in your conda environment)}"
    else
        bad "zlib headers -- missing"
        zlib_advice
        die "install zlib, then run ./install.sh again"
    fi
fi

# ---- create the environment if asked -------------------------------------
if [ -n "$env_name" ]; then
    command -v conda >/dev/null 2>&1 || die "conda not found on PATH"
    # Captured and matched in the shell rather than piped into `grep -q`. Under
    # `set -o pipefail` -- which this script sets -- grep -q exits at the first match and
    # closes the pipe, the producer takes SIGPIPE and exits 141, and the pipeline as a whole
    # reports failure even though the match succeeded. The `if` would then take the wrong
    # branch and try to create an environment that already exists, which conda refuses,
    # which `set -e` turns into a dead install. It needs a long list to fire -- around ten
    # thousand lines, so not at any plausible number of conda environments -- but the
    # construct is wrong regardless and costs nothing to remove.
    existing=$(conda env list | awk '{print $1}')
    if [[ $'\n'"$existing"$'\n' == *$'\n'"$env_name"$'\n'* ]]; then
        say "reusing conda environment '$env_name'"
    else
        say "creating conda environment '$env_name'"
        conda env create -n "$env_name" -f "$here/conda/environment.yml"
    fi
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$env_name"
fi

# ---- where to install ------------------------------------------------------
if [ -z "$prefix" ]; then
    if [ -n "${CONDA_PREFIX:-}" ]; then
        default_prefix="$CONDA_PREFIX"
    else
        default_prefix="$HOME/.local"
    fi
    if [ "$guided" = 1 ]; then
        step "Step 2 of 5: where to put it"
        if [ -n "${CONDA_PREFIX:-}" ]; then
            printf '  You have a conda environment active, so that is the natural home.\n'
        else
            printf '  No conda environment is active, so this goes in your own home directory.\n'
            printf '  Nothing is installed system-wide and no password is needed.\n'
        fi
        printf '\n'
        prefix="$(ask "  Install into" "$default_prefix")"
    else
        prefix="$default_prefix"
        if [ -n "${CONDA_PREFIX:-}" ]; then
            say "installing into the active conda environment: $prefix"
        else
            say "no conda environment active; installing into $prefix"
        fi
    fi
fi

# ---- check the compiler ----------------------------------------------------
command -v "$cxx" >/dev/null 2>&1 || die "no C++ compiler found (set CXX, or install g++)"
if ! echo 'int main(){return 0;}' | "$cxx" -std=c++17 -x c++ - -o /dev/null 2>/dev/null; then
    die "$cxx does not accept -std=c++17"
fi
# Also in the silent path, where nothing ran the preflight check. ensure_zlib is idempotent and
# exports the conda paths as a side effect, so make below inherits them either way.
if ! ensure_zlib; then
    zlib_advice
    die "cannot compile against zlib.h"
fi

# ---- build -----------------------------------------------------------------
[ "$guided" = 1 ] && step "Step 3 of 5: building the assembler (a minute or two)"
say "building with $cxx"
make -C "$here" -j"$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)" CXX="$cxx"

# ---- install ---------------------------------------------------------------
[ "$guided" = 1 ] && step "Step 4 of 5: installing the commands"
# One command on the PATH: `tesseract`. The engine and the model fetcher are its helpers in
# libexec/tesseract (the fetcher reads models.sha256 from beside itself); the organism-detection
# sketch goes to share/tesseract. The same layout as `make install` and the conda package.
mkdir -p "$prefix/bin" "$prefix/libexec/tesseract" "$prefix/share/tesseract"
install -m 0755 "$here/tesseract"                     "$prefix/bin/tesseract"
install -m 0644 "$here/scripts/tesseract-run"         "$prefix/libexec/tesseract/tesseract-run"
install -m 0755 "$here/tesseract-asm"                 "$prefix/libexec/tesseract/tesseract-asm"
install -m 0755 "$here/scripts/tesseract-get-models"  "$prefix/libexec/tesseract/tesseract-get-models"
install -m 0755 "$here/scripts/tesseract-draw-graph"    "$prefix/libexec/tesseract/tesseract-draw-graph"
install -m 0644 "$here/scripts/models.sha256"         "$prefix/libexec/tesseract/models.sha256"
install -m 0644 "$here/models/om2detect.sketch"       "$prefix/share/tesseract/om2detect.sketch"
say "installed tesseract into $prefix/bin"

# ---- verify ----------------------------------------------------------------
for f in tesseract; do
    "$prefix/bin/$f" --version >/dev/null 2>&1 || die "the installed command $f does not run"
done
say "$("$prefix/bin/tesseract" --version | head -1)"

on_path=1
case ":$PATH:" in
    *":$prefix/bin:"*) ;;
    *) on_path=0 ;;
esac

if [ "$on_path" = 0 ]; then
    if [ "$guided" = 1 ]; then
        rc="$HOME/.bashrc"
        [ -n "${ZSH_VERSION:-}" ] && rc="$HOME/.zshrc"
        case "${SHELL:-}" in */zsh) rc="$HOME/.zshrc" ;; esac
        printf '\n'
        printf '  The commands are installed, but your shell does not know where to find them yet.\n'
        printf '  This is one line added to %s.\n\n' "$rc"
        if yesno "  Add it for me?" "yes"; then
            printf '\n# added by TesserACT install.sh\nexport PATH="%s/bin:$PATH"\n' "$prefix" >> "$rc"
            ok "added to $rc -- it applies to new terminals, or run: source $rc"
        else
            printf '\n  Then add this yourself, to %s:\n      export PATH="%s/bin:$PATH"\n' "$rc" "$prefix"
        fi
    else
        printf '\n\033[33mnote:\033[0m %s is not on your PATH. Add it with:\n      export PATH="%s/bin:$PATH"\n' "$prefix/bin" "$prefix"
    fi
fi

# ---- models ----------------------------------------------------------------
if [ "$guided" = 1 ]; then
    step "Step 5 of 5: the organism models (optional)"
    printf '  TesserACT is complete without these. A model lays the chromosome out from the\n'
    printf '  conserved gene order of thousands of closed genomes of one species, for\n'
    printf '  Klebsiella, E. coli, Enterobacter, Acinetobacter, Pseudomonas, S. aureus,\n'
    printf '  Enterococcus and Salmonella: more contiguous, at some risk of joins seen in\n'
    printf '  other genomes rather than in your reads. About 1.7 GB, downloaded once, and\n'
    printf '  used only when you ask for it (--organism).\n\n'
    if yesno "  Download them now?" "no"; then
        printf '\n'
        # Not fatal. A failed download is a network problem, not an install problem: the
        # assembler is already installed and working, and the fetch is one command to retry.
        if "$prefix/bin/tesseract" models download; then
            ok "models are in ${TESSERACT_MODEL_DIR:-$HOME/.tesseract/models}"
        else
            printf '\n'
            say "the download did not finish. Nothing is broken -- retry any time with:"
            printf '      tesseract models download\n'
        fi
    else
        say "skipped. TesserACT works fully without them. To add them later: tesseract models download"
    fi
fi

if [ "$guided" = 1 ]; then
cat <<EOF

$(printf '\033[1mDone.\033[0m') Assemble a genome like this:

  tesseract -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -o my_result

The assembly is then  my_result/contigs.fasta  and  my_result/SUMMARY.txt  says what was checked.
  tesseract --help     every option, explained
EOF
else
cat <<EOF

Next:
  tesseract -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -o my_result
  tesseract --help                       every option, explained

Organism models are optional, and nothing above needs them. None was downloaded.
To add them (about 1.7 GB, once), then use one by name:
  tesseract models download
  tesseract -1 R1.fq.gz -2 R2.fq.gz -o my_result --organism kpneumoniae
EOF
fi
