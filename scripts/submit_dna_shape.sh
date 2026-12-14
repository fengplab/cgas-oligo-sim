#!/bin/bash
#SBATCH --job-name=dna_shape
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
#
# Submit the DNA shape step for a whole panel. Every argument is passed
# straight through to scripts/run_dna_shape.sh, so:
#
#   sbatch scripts/submit_dna_shape.sh \
#       --fasta-dir data/panel_fasta \
#       --publish-dir /path/on/nfs \
#       --setup-dir /path/on/nfs/<run>/genesis_setup
#
# A handful of oligos does not need this: run_dna_shape.sh runs on the login
# node for up to --max-login-builds (3) of them. Submit when the whole panel
# has to be built.
#
# WHERE THESE NUMBERS COME FROM. Measured on one build of a 60-mer with
# genesis_cg_tool 52b13a3a and Julia 1.10, outside Slurm and outside the
# container, so treat them as the right order rather than exact for this site:
#
#   build_dna.jl, per oligo   25.9 s wall, 841 MB peak RSS, 95-98% of one core
#   dna_shape.py, 20 oligos    0.5 s wall,  39 MB
#   dna_shape_gallery.py       0.03 s wall, 15 MB
#   published output          2.8 MB for 20 oligos
#
# cpus-per-task=1: the build is single-threaded, and the thread variables
#   below stop a library deciding otherwise on a node where more cores are
#   visible than Slurm allocated. Pinning them was checked to produce a
#   byte-identical topology.
# mem=2G: 841 MB measured, so about 2.4x headroom for a different Julia build
#   and the container. Raise it before widening the panel a long way.
# No time limit, by project rule. The builds are sequential, so a 20-oligo
#   panel is about 9 minutes of wall clock; reusing what GENESIS_SETUP already
#   built takes that down. Check the partition's DefaultTime covers it.
set -euo pipefail

case "$PWD" in
    /home/bradlem9/isilon/*|*/isilon/*)
        echo "Submit from BeeGFS, not NFS: the work directory needs file locking" >&2
        exit 1 ;;
esac

module load singularity

# One allocated core means one thread. Without this a BLAS or Julia default
# can size itself from the node's visible cores and oversubscribe the
# allocation, which shows up as a slow job rather than as an error.
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

mkdir -p logs
exec bash "$(dirname "$0")/run_dna_shape.sh" "$@"
