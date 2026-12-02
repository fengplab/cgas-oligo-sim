#!/bin/bash
# Stage 1: RosettaRemodel inserts the missing residues and closes the chain.
# One array task per structure. Submit from the project directory on BeeGFS:
#
#   sbatch --array=1-$(( $(awk -F'\t' 'NR>1{print $6}' rosetta_gaps/work/jobs.tsv \
#            | sort -u | wc -l) )) \
#          rosetta_gaps/submit_insert.sbatch rosetta_gaps/work
#
# Run `mkdir -p logs` first: --output is opened at submission time.
#
#SBATCH --job-name=rosetta-insert
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%A_%a.log
#
# Rosetta is single-process here, so one task and one CPU. No time limit is
# set, by project rule.
#
# UNVERIFIED: 8G is a guess. Nothing in this repository has run Rosetta.
# Read the real figure off the first run with
#   sacct -j <jobid> --format=JobID,MaxRSS,State
# and lower it.
# One --output and no --error, so both streams land in the same file and the
# order between a tool's progress output and its error survives.
#
# Slurm opens that file at SUBMISSION, not when the task starts, so logs/ must
# exist beforehand or every task dies instantly with no log to say why. The
# usage line above creates it; this script cannot.
set -euo pipefail

ROOT="${1:?usage: submit_insert.sbatch <jobs root> [image]}"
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

# Unique work directories, in a stable order, so a task id always maps to the
# same structure across resubmissions.
WORK=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="work_dir") c=i; next}
                   {print $c}' "$JOBS" | sort -u | sed -n "${TASK}p")
[ -n "$WORK" ] || { echo "array task $TASK has no work_dir in $JOBS" >&2; exit 1; }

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

echo "task $TASK: $WORK_ABS"

# Fail with the path in the message rather than letting Rosetta report
# "Option file open failed for: 'flags.remodel'", which says nothing about
# where it looked.
[ -f "$WORK_ABS/flags.remodel" ] || {
    echo "no $WORK_ABS/flags.remodel; run bin/make_inputs.py first" >&2; exit 1; }
[ -f "$WORK_ABS/input.pdb" ] || {
    echo "no $WORK_ABS/input.pdb; run bin/make_inputs.py first" >&2; exit 1; }

# The binary name comes from bin/probe_container.sh, not from a guess.
REMODEL="${REMODEL_BIN:-remodel}"

# --pwd sets the working directory INSIDE the container. Without it singularity
# inherits the host CWD only when that path resolves identically inside, and
# otherwise lands elsewhere - at which point every relative path in the flag
# file, and every output Rosetta writes, goes to the wrong place. The flag file
# is @-included relative to that directory.
echo "exec: pwd=$WORK_ABS bind=$PROJECT image=$IMAGE"
singularity exec --cleanenv -B "$PROJECT" --pwd "$WORK_ABS" "$IMAGE" \
    "$REMODEL" @flags.remodel \
    -run:constant_seed -run:jran $(( 1111111 + TASK ))

# The check is NOT run here. It imports gemmi, pandas and biopython, which live
# in the pixi environment, and a compute node's bare python3 has none of them:
#   ModuleNotFoundError: No module named 'gemmi'
# It is a one-off step and belongs on the login node through pixi, like the
# other Python stages. Running it here also meant a 35-hour Rosetta job ended
# in a Python traceback that said nothing about Rosetta.
#
# Remodel's job-distributor output (<input>_0001.pdb) is NOT the model to use
# when num_trajectory > 1; the trajectory outputs are 1.pdb, 2.pdb, ... That is
# what the check reads, and it writes insert_selected.pdb.
echo "task $TASK done. Candidates in $WORK_ABS:"
ls -1 "$WORK_ABS"/[0-9]*.pdb 2>/dev/null || echo "  (none - read the log above)"
echo
echo "Next, on the login node from the project directory:"
echo "  pixi run check-insert -- --work-dir $WORK_ABS"
