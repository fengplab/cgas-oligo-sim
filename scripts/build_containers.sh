#!/usr/bin/env bash
# Build and publish the Singularity images in .singularity/recipes/ with Wave.
#
# One-off setup step, run on the image build platform (not inside the pipeline).
# Each recipe <name>.def is built with
#   wave -f <name>.def --singularity --freeze --build-repo <namespace>/<name> --await
# and frozen as a public ORAS artifact in its own repository, e.g.
#   oras://docker.io/bradlem9/ptm-python:<tag>
# Wave CLI options and output checked against wave-cli 1.9.0 (App.java): without
# -o, a successful build prints only the image URI on stdout; any failure prints
# the reason on stderr and exits 1.
#
# The result is recorded in docs/containers.tsv together with the SHA-256 of the
# recipe it was built from, so `--check` can tell which images are out of date.
#
# Usage:
#   scripts/build_containers.sh [options] [name ...]
#     name ...          recipes to build (file name without .def); default: all
#   Options:
#     --list            list the recipes and exit
#     --check           report which images need a rebuild (exit 1 if any); no build
#     --dry-run         show the wave commands without running them
#     --namespace NS    registry namespace (default: docker.io/bradlem9)
#     -h, --help        show this help
#
# Requirements (build): the wave CLI on PATH; TOWER_ACCESS_TOKEN set to a Seqera
# Platform access token (free Cloud Basic account; 250 builds/hour with a token);
# Docker Hub credentials for NS stored in Seqera Platform. Run from a clone of
# the repository on the image build platform. Portable to bash 3.2 and Linux.
#
# When to rebuild (maintainers; external users never build):
#   - after any change to a recipe in .singularity/recipes/;
#   - after any change to pixi.toml or pixi.lock: first update PTM_PIXI_COMMIT
#     and both PTM_PIXI_*_SHA256 values in each recipe that pins them (the
#     commit must be pushed to GitHub), then rebuild those recipes.
#   `--check` lists what is out of date: UP TO DATE, REBUILD (recipe changed
#   since the recorded build), NOT BUILT, or STALE PIN (recipe pins outdated
#   pixi files; builds are refused until the pins are updated).
#
# After a build:
#   1. make the Docker Hub repository public if it is new;
#   2. commit docs/containers.tsv: processes read their image from it by name
#      (params.containers in nextflow.config), so no module needs editing;
#   3. update the image tables in README.md and docs/containers.md.
set -euo pipefail

NAMESPACE="docker.io/bradlem9"
MODE="build"
NAMES=""   # space-separated; recipe names contain no spaces (validated below)

usage() { sed -n '2,/^set -euo pipefail/p' "$0" | sed -e '$d' -e 's/^# \{0,1\}//'; }
die() { echo "ERROR: $*" >&2; exit 1; }

while [ "$#" -gt 0 ]; do
    case "$1" in
        --list) MODE="list" ;;
        --check) MODE="check" ;;
        --dry-run) MODE="dry-run" ;;
        --namespace)
            [ "$#" -ge 2 ] || die "--namespace needs a value"
            NAMESPACE="$2"; shift ;;
        -h|--help) usage; exit 0 ;;
        -*) die "unknown option: $1 (see --help)" ;;
        *)
            case "$1" in *[!A-Za-z0-9._-]*) die "invalid recipe name: $1" ;; esac
            NAMES="$NAMES $1" ;;
    esac
    shift
done

# Work from the repository root, whatever the caller's directory.
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$ROOT"
RECIPE_DIR=".singularity/recipes"
RECORD="docs/containers.tsv"

sha256() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    elif command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$1" | awk '{print $1}'
    else
        die "neither sha256sum nor shasum found"
    fi
}

all_recipes() {
    for f in "$RECIPE_DIR"/*.def; do
        [ -e "$f" ] || continue
        basename "$f" .def
    done
}

recorded_field() {  # name, column number -> value or empty
    [ -f "$RECORD" ] || return 0
    awk -F'\t' -v n="$1" -v c="$2" 'NR > 1 && $1 == n { v = $c } END { if (v != "") print v }' "$RECORD"
}

# A recipe that pins pixi.toml / pixi.lock must pin the files as they are now;
# otherwise the image would be built from an older lock file.
check_pins() {  # name -> prints problems, returns 1 if any
    local def="$RECIPE_DIR/$1.def" bad=0 want have
    for pair in "PTM_PIXI_TOML_SHA256:pixi.toml" "PTM_PIXI_LOCK_SHA256:pixi.lock"; do
        var="${pair%%:*}"; file="${pair#*:}"
        want="$(sed -n "s/^[[:space:]]*${var}=\([0-9a-f]\{64\}\)[[:space:]]*$/\1/p" "$def")"
        [ -n "$want" ] || continue
        have="$(sha256 "$file")"
        if [ "$want" != "$have" ]; then
            echo "  $1: $var in the recipe is $want but $file is now $have;" \
                 "update PTM_PIXI_COMMIT and the checksums first" >&2
            bad=1
        fi
    done
    return "$bad"
}

ALL="$(all_recipes)"
[ -n "$ALL" ] || die "no recipes in $RECIPE_DIR"
if [ -z "${NAMES# }" ]; then
    NAMES="$ALL"
else
    for n in $NAMES; do
        [ -f "$RECIPE_DIR/$n.def" ] || die "no recipe $RECIPE_DIR/$n.def (available: $(printf '%s' "$ALL" | tr '\n' ' '))"
    done
fi

if [ "$MODE" = "list" ]; then
    for n in $ALL; do echo "$n"; done
    exit 0
fi

if [ "$MODE" = "check" ]; then
    stale=0
    for n in $NAMES; do
        cur="$(sha256 "$RECIPE_DIR/$n.def")"
        rec="$(recorded_field "$n" 3)"
        img="$(recorded_field "$n" 2)"
        if ! check_pins "$n"; then
            echo "STALE PIN   $n (recipe does not pin the current pixi.toml/pixi.lock)"
            stale=1
        elif [ -z "$rec" ]; then
            echo "NOT BUILT   $n"
            stale=1
        elif [ "$rec" != "$cur" ]; then
            echo "REBUILD     $n (recipe changed since $img)"
            stale=1
        else
            echo "UP TO DATE  $n -> $img"
        fi
    done
    exit "$stale"
fi

# build / dry-run
for n in $NAMES; do
    check_pins "$n" || die "recipe $n pins outdated pixi files"
done

if [ "$MODE" = "dry-run" ]; then
    for n in $NAMES; do
        echo "wave -f $RECIPE_DIR/$n.def --singularity --freeze --build-repo $NAMESPACE/$n --await"
    done
    exit 0
fi

command -v wave >/dev/null 2>&1 || die "wave CLI not found on PATH"
[ -n "${TOWER_ACCESS_TOKEN:-}" ] || die "TOWER_ACCESS_TOKEN is not set (Seqera Platform access token)"

mkdir -p logs
LOG="logs/build_containers_$(date -u +%Y%m%d-%H%M%S).log"
# One log per run, stdout and stderr combined (the token is never printed).
exec > >(tee -a "$LOG") 2>&1
WAVE_VERSION="$(wave --version 2>&1 | head -n 1)"
echo "build_containers: $(date -u +%Y-%m-%dT%H:%M:%SZ) namespace=$NAMESPACE"
echo "wave: $WAVE_VERSION"
echo "recipes: ${NAMES# }"

if [ ! -f "$RECORD" ]; then
    printf 'name\timage\trecipe_sha256\tbuilt_utc\twave_cli\n' > "$RECORD"
fi

failed=""
for n in $NAMES; do
    def="$RECIPE_DIR/$n.def"
    repo="$NAMESPACE/$n"
    recipe_sha="$(sha256 "$def")"
    echo "== $n: building $def -> $repo (recipe sha256 $recipe_sha)"
    if ! out="$(wave -f "$def" --singularity --freeze --build-repo "$repo" --await)"; then
        echo "FAILED $n: wave exited non-zero (reason above)"
        failed="$failed $n"
        continue
    fi
    image="$(printf '%s\n' "$out" | awk 'NF { last = $0 } END { print last }')"
    case "$image" in
        "oras://$repo:"*) ;;
        *)
            echo "FAILED $n: unexpected wave output (expected oras://$repo:<tag>): $out"
            failed="$failed $n"
            continue ;;
    esac
    built="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    tmp="$RECORD.tmp.$$"
    awk -F'\t' -v n="$n" 'NR == 1 || $1 != n' "$RECORD" > "$tmp"
    printf '%s\t%s\t%s\t%s\t%s\n' "$n" "$image" "$recipe_sha" "$built" "$WAVE_VERSION" >> "$tmp"
    mv "$tmp" "$RECORD"
    echo "OK $n -> $image"
done

echo "record: $RECORD; log: $LOG"
if [ -n "$failed" ]; then
    echo "FAILED:$failed"
    exit 1
fi
echo "Next: commit $RECORD (processes read their image from it) and update the image tables in README.md and docs/containers.md."
