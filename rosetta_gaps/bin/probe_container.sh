#!/bin/bash
# Report what is actually inside the Rosetta image, before any flag file is
# written against it. Read-only: this script never writes into the container
# and never launches a modelling run.
#
# Run on the CLUSTER, from the project directory on BeeGFS:
#     module load singularity
#     bash rosetta_gaps/bin/probe_container.sh
#
# Everything the generator needs is unverifiable from outside the image:
# the binary suffix (linuxgccrelease / default.linuxgccrelease / static),
# the release, the database path, and whether the blueprint helper ships.
# Paste the output back before trusting any generated flag file.
set -euo pipefail

# Default is the published upstream image, the same reference the submit
# scripts use. A local .sif path is still accepted.
# UNVERIFIED: the tag was not checked against docker.io from the cloud session.
SIF="${1:-docker://rosettacommons/rosetta:serial}"
case "$SIF" in
    *://*) : ;;
    *) [ -f "$SIF" ] || { echo "no such image: $SIF" >&2; exit 1; } ;;
esac
export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-$PWD/.singularity/cache}"
mkdir -p "$SINGULARITY_CACHEDIR"

# Every section below is a diagnostic: a section that finds nothing must not
# abort the probe. Verified: with no candidate database holding chemical/, the
# previous version exited 1 partway through and never printed the sections after
# it - including the option check, which is the one that matters most.
run() { singularity exec "$SIF" "$@" || true; }

echo "=== image"
echo "$SIF"
# `singularity inspect` takes an image FILE, not a docker:// URI: given one it
# fails with "failed to retrieve path for docker://..." because it tries to
# lstat the reference as a path. Inspect only when given a local file.
case "$SIF" in
    *://*) echo "    (registry reference; inspect needs a local image file)" ;;
    *) singularity inspect "$SIF" 2>&1 | sed 's/^/    /' || true ;;
esac

echo
echo "=== loopmodel / remodel binaries on PATH and in common prefixes"
# `command -v` only finds what is on PATH; Rosetta images often leave the
# binaries outside it, so look in the usual prefixes too. -maxdepth keeps this
# from walking the whole filesystem.
for app in loopmodel remodel relax score_jd2; do
    printf '%-12s PATH: ' "$app"
    run bash -lc "command -v $app || command -v $app.linuxgccrelease || command -v $app.default.linuxgccrelease || echo '(not on PATH)'"
done
echo "--- find, depth-limited"
run bash -lc 'for d in /opt /usr/local /rosetta /software /app; do
    [ -d "$d" ] || continue
    find "$d" -maxdepth 6 -type f \( -name "loopmodel*" -o -name "remodel*" \) 2>/dev/null
done | head -40'

echo
echo "=== version / release"
# -version is the documented way to get the release string. If the binary name
# guessed above is wrong this prints nothing, which is itself the answer.
run bash -lc 'for b in loopmodel loopmodel.linuxgccrelease loopmodel.default.linuxgccrelease \
                       loopmodel.static.linuxgccrelease; do
    command -v "$b" >/dev/null 2>&1 || continue
    echo "binary: $b"
    "$b" -version 2>&1 | head -20
    break
done'

echo
echo "=== database"
# ASK THE BINARY FIRST. Rosetta prints the database it resolved on startup -
#   core.init: found database environment variable ROSETTA3_DB: /usr/local/database
# - and that is authoritative. Searching the filesystem is not: in
# rosettacommons/rosetta:serial, /usr/local/database is a symlink, `find -type d`
# does not match a symlink to a directory, and the search instead returns
# PyRosetta's own copy under dist-packages. Passing that to -database would be
# a different database with no error. The find below is a fallback only, and
# now uses -L so a symlink is matched.
echo "--- what the binary itself resolves (authoritative)"
run bash -lc 'b=$(command -v loopmodel || command -v loopmodel.linuxgccrelease \
                  || command -v loopmodel.default.linuxgccrelease || true)
    [ -n "$b" ] || { echo "(no loopmodel binary found)"; exit 0; }
    "$b" -version 2>&1 | grep -iE "database" || echo "(no database line in -version output)"'
echo "--- fallback search"
# ROSETTA3 / ROSETTA_DATABASE are conventions, not guarantees. A database
# directory is identifiable by its chemical/ subtree.
run bash -lc 'echo "ROSETTA3=${ROSETTA3:-unset}"
              echo "ROSETTA_DATABASE=${ROSETTA_DATABASE:-unset}"
              for d in /opt /usr/local /rosetta /software /app; do
                  [ -d "$d" ] || continue
                  find -L "$d" -maxdepth 6 -type d -name database 2>/dev/null
              done | head -20'
echo "--- does a candidate database hold chemical/ ?"
run bash -lc 'for d in $(for p in /opt /usr/local /rosetta /software /app; do
                  [ -d "$p" ] && find -L "$p" -maxdepth 6 -type d -name database 2>/dev/null
              done | head -20); do
                  [ -d "$d/chemical" ] && echo "YES $d"
              done'

echo
echo "=== blueprint helper (needed to seed blueprints from coordinates)"
# The docs spell this both getBlueprintFromCoords.pl and
# getBluePrintFromCoords.pl. Match case-insensitively rather than guessing.
run bash -lc 'for p in /opt /usr/local /rosetta /software /app; do
                  [ -d "$p" ] || continue
                  find "$p" -maxdepth 8 -iname "getblueprintfromcoords.pl" 2>/dev/null
              done | head
              command -v perl >/dev/null 2>&1 && echo "perl: $(perl --version | sed -n 3p)" || echo "perl: ABSENT (the helper cannot run)"'

echo
echo "=== do the NGK options exist in this build?"
# NOT by grepping -help: in rosettacommons/rosetta:serial that printed nothing
# for options the binary demonstrably accepts. Instead hand the binary the real
# flag set. It parses options before it needs an input structure, and it reports
# an unknown option as "Option matching -x not found", so what matters is
# whether any such line appears BEFORE the complaint about missing input.
# -allow_omega_move is the one worth watching: the demo documents it
# unprefixed, some forum posts write -loops:allow_omega_move.
run bash -lc 'b=$(command -v loopmodel || command -v loopmodel.linuxgccrelease \
                  || command -v loopmodel.default.linuxgccrelease || true)
    [ -n "$b" ] || { echo "(no loopmodel binary found; skipping)"; exit 0; }
    out=$("$b" -loops:remodel perturb_kic -loops:refine refine_kic \
               -loops:kic_rama2b -loops:kic_omega_sampling \
               -allow_omega_move true -loops:ramp_fa_rep -loops:ramp_rama \
               2>&1 | head -60)
    bad=$(printf "%s\n" "$out" | grep -iE "not found in command line|unrecognized option" || true)
    if [ -n "$bad" ]; then
        echo "REJECTED OPTION(S):"
        printf "%s\n" "$bad"
    else
        echo "all NGK options accepted by this build"
    fi
    printf "%s\n" "$out" | grep -E "Loop protocol|remodel +|refine +|SCOREFUNCTION" || true'

echo "=== threading / MPI"
# Rosetta is single-threaded per process unless built with extras. If this is
# an MPI build the array job should still run one rank per task.
run bash -lc 'b=$(command -v loopmodel || command -v loopmodel.linuxgccrelease \
                  || command -v loopmodel.default.linuxgccrelease || true)
    [ -n "$b" ] && ldd "$b" 2>/dev/null | grep -iE "mpi|omp" || echo "(no mpi/omp libraries linked)"'

echo
echo "=== done. Paste everything above back before any flag file is trusted."
