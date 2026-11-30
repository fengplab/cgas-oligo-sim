#!/bin/bash
# Stage 2: next-generation KIC resamples every inserted span.
# One array task per row of jobs.tsv. Submit from the project directory on
# BeeGFS, after stage 1 has produced insert_selected.pdb:
#
#   sbatch --array=1-$(( $(wc -l < rosetta_gaps/work/jobs.tsv) - 1 )) \
#          rosetta_gaps/submit_ngk.sbatch rosetta_gaps/work
#
# Run `mkdir -p logs` first: --output is opened at submission time.
#
#SBATCH --job-name=rosetta-ngk
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%A_%a.log
#
# 12G because -loops:kic_rama2b is documented to raise memory use to about 6G,
# and KIC-with-fragments also holds a fragment library. No time limit, by
# project rule.
#
# UNVERIFIED: nothing in this repository has run Rosetta. Read MaxRSS off the
# first array with `sacct -j <jobid> --format=JobID,MaxRSS,State` and lower it.
# One --output and no --error, so both streams land in the same file and the
# order between a tool's progress output and its error survives.
#
# Slurm opens that file at SUBMISSION, not when the task starts, so logs/ must
# exist beforehand or every task dies instantly with no log to say why. The
# usage line above creates it; this script cannot.
set -euo pipefail

ROOT="${1:?usage: submit_ngk.sbatch <jobs root> [image]}"
TASK="${SLURM_ARRAY_TASK_ID:?this script must be submitted as an array}"
# Image reference. Default is the published upstream image; a local .sif path is
# still accepted so a pre-pulled file can be used instead.
#
# UNVERIFIED: the tag was not checked against docker.io from the cloud session
# (the registry is unreachable there). It is the image pulled with
#   singularity pull containers/rosetta.sif docker://rosettacommons/rosetta:serial
#
# `serial` is a MUTABLE tag, which departs from the project rule that every
# image is pinned to an exact tag or digest: a rebuild upstream changes what
# this runs without changing anything here. Deliberate, and recorded. To pin,
# resolve the digest once and use
#   docker://rosettacommons/rosetta@sha256:<digest>
IMAGE="${2:-docker://rosettacommons/rosetta:serial}"
case "$IMAGE" in
    *://*) : ;;                                   # registry reference
    *) [ -f "$IMAGE" ] || { echo "no such image file: $IMAGE" >&2; exit 1; } ;;
esac

# Singularity pulls a registry reference into its cache on first use. Keep that
# cache inside the project on BeeGFS, never in the home directory or on NFS.
# One array task per pull would otherwise have every task racing on the same
# cache entry, so warm it once before submitting (see the README).
export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-$PWD/.singularity/cache}"
mkdir -p "$SINGULARITY_CACHEDIR"


case "$PWD" in
    /home/*/isilon/*) echo "Launch from BeeGFS, not NFS." >&2; exit 1 ;;
esac

JOBS="$ROOT/jobs.tsv"
[ -f "$JOBS" ] || { echo "no $JOBS; run bin/make_inputs.py first" >&2; exit 1; }

read -r WORK FLAGS STYLE NSTRUCT ROW_TASK < <(
    awk -F'\t' -v want="$TASK" '
        NR==1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        NR - 1 == want { print $col["work_dir"], $col["flags"],
                               $col["style"], $col["nstruct"], $col["task"] }
    ' "$JOBS")
[ -n "${WORK:-}" ] || { echo "array task $TASK has no row in $JOBS" >&2; exit 1; }

PROJECT="$(pwd -P)"
# The PHYSICAL path, not $PWD: $PWD is the shell's logical path and can run
# through a symlink or a second mount of the same filesystem. Binding a logical
# path that does not exist by that name inside the container is how the working
# directory silently ends up somewhere else.
case "$WORK" in
    /*) WORK_ABS="$WORK" ;;
    *)  WORK_ABS="$PROJECT/$WORK" ;;
esac
[ -d "$WORK_ABS" ] || { echo "no work directory $WORK_ABS" >&2; exit 1; }

module load singularity

# Every task runs in its own directory. Rosetta's output names restart at
# _0001 in each task, so a shared directory would have tasks overwriting each
# other's models - and the score file would then describe the wrong structure.
RUN="$WORK_ABS/runs/t${TASK}_${STYLE}"
mkdir -p "$RUN"
cd "$RUN"
for item in insert_selected.pdb loops "$FLAGS"; do
    [ -e "$WORK_ABS/$item" ] || {
        echo "missing $WORK_ABS/$item" >&2
        [ "$item" = insert_selected.pdb ] && echo "stage 1 produced no \
insert_selected.pdb: run submit_insert.sbatch and read its insert_report.tsv" >&2
        exit 1; }
    ln -sfn "$WORK_ABS/$item" "./$(basename "$item")"
done

LOOPMODEL="${LOOPMODEL_BIN:-loopmodel}"

# A seed that depends on the array index: without -run:constant_seed Rosetta
# seeds from the system device and the run is not reproducible, and with a
# constant seed every task would produce the SAME models and the ensemble
# would be an illusion.
SEED=$(( 1111111 + TASK ))

ARGS=( "@$(basename "$FLAGS")" -nstruct "$NSTRUCT"
       -run:constant_seed -run:jran "$SEED" )

if [ "$STYLE" = "kicfrag" ]; then
    # UNVERIFIED: KIC with fragments needs fragment files, and where they come
    # from depends on the image. Set FRAG_FILES and FRAG_SIZES before
    # submitting a kicfrag task, e.g.
    #   export FRAG_FILES=/path/frags.200.9mers FRAG_SIZES=9
    : "${FRAG_FILES:?kicfrag needs FRAG_FILES (see the comment above)}"
    : "${FRAG_SIZES:?kicfrag needs FRAG_SIZES (see the comment above)}"
    ARGS+=( -loops:frag_files "$FRAG_FILES" -loops:frag_sizes "$FRAG_SIZES" )
fi

# --pwd sets the working directory INSIDE the container. Without it singularity
# inherits the host CWD only when that path resolves identically inside, and
# otherwise lands elsewhere - at which point the @flag file is not found and
# every model Rosetta writes goes to the wrong place. Stage 1 failed exactly
# that way: "Option file open failed for: 'flags.remodel'".
echo "task $TASK: $STYLE nstruct=$NSTRUCT seed=$SEED in $RUN"
echo "exec: pwd=$RUN bind=$PROJECT image=$IMAGE"
singularity exec --cleanenv -B "$PROJECT" --pwd "$RUN" "$IMAGE" \
    "$LOOPMODEL" "${ARGS[@]}"

echo "task $TASK done. When the whole array has finished, run:"
echo "  python3 rosetta_gaps/bin/check_models.py --work-dir $WORK_ABS --stage ngk"
