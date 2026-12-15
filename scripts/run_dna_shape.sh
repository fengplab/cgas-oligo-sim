#!/bin/bash
# Intrinsic curvature and bendability of each oligo, from its sequence alone.
#
# Two stages, because two toolchains are involved:
#   build    build_dna.jl, which needs Julia - it lives only in the
#            genesis-cg image, so this runs through `singularity exec`
#   analyse  bin/dna_shape.py, which needs numpy - that comes from pixi
#
# Oligos already built by GENESIS_SETUP are reused, not rebuilt: their
# <prefix>_dna_cg.itp and .gro are already published and are the same files
# this step would make.
#
# Run from the project directory on BeeGFS. Outputs are published to NFS so
# they open on the laptop. One combined log per run goes to logs/.
#
# Login-node policy: a build takes ~26 s and ~0.8 GB, so a handful is fine on
# the login node but a full panel is not. The script refuses more than
# --max-login-builds unless --force, and tells you to use sbatch instead.
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage: run_dna_shape.sh --fasta-dir DIR --publish-dir DIR [options]

  --fasta-dir DIR      one <id>.fa per oligo (prepare_sequences.py --out-fasta-dir)
  --publish-dir DIR    where results go, on NFS; a dna_shape/ is made inside it
  --image PATH         genesis-cg .img/.sif  (default: read from docs/containers.tsv)
  --setup-dir DIR      published genesis_setup/ to reuse builds from
  --ids "a b c"        only these oligos (default: every FASTA in --fasta-dir)
  --work-dir DIR       scratch on BeeGFS (default: ./work_dna_shape)
  --max-login-builds N refuse more than this many builds outside Slurm (default 3)
  --force              build anyway
  --clean              remove models from a previous run that this one does
                       not name (otherwise such a run is refused)
  --atract-min N       shortest A-tract (default 4)
  --helical-repeat X   bp per turn for the phasing score (default 10.5)
  -h, --help           this message
USAGE
}

FASTA_DIR=""; PUBLISH_DIR=""; IMAGE=""; SETUP_DIR=""; IDS=""
WORK_DIR="./work_dna_shape"; MAX_LOGIN=3; FORCE=0; ATRACT_MIN=4; REPEAT=10.5
CLEAN=""
while [ $# -gt 0 ]; do
    case "$1" in
        --fasta-dir) FASTA_DIR="$2"; shift 2 ;;
        --publish-dir) PUBLISH_DIR="$2"; shift 2 ;;
        --image) IMAGE="$2"; shift 2 ;;
        --setup-dir) SETUP_DIR="$2"; shift 2 ;;
        --ids) IDS="$2"; shift 2 ;;
        --work-dir) WORK_DIR="$2"; shift 2 ;;
        --max-login-builds) MAX_LOGIN="$2"; shift 2 ;;
        --force) FORCE=1; shift ;;
        --clean) CLEAN="--clean"; shift ;;
        --atract-min) ATRACT_MIN="$2"; shift 2 ;;
        --helical-repeat) REPEAT="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done
[ -n "$FASTA_DIR" ] && [ -n "$PUBLISH_DIR" ] || { usage >&2; exit 2; }
[ -d "$FASTA_DIR" ] || { echo "--fasta-dir $FASTA_DIR is not a directory" >&2; exit 1; }

PROJ="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$PROJ/logs"
LOG="$PROJ/logs/dna_shape_$(date +%Y%m%d-%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1          # one log, stdout and stderr together
echo "[dna_shape] started $(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "[dna_shape] project=$PROJ fasta=$FASTA_DIR publish=$PUBLISH_DIR log=$LOG"

case "$PROJ" in
    /home/bradlem9/isilon/*|*/isilon/*)
        echo "Run from BeeGFS, not NFS: the work directory needs file locking" >&2
        exit 1 ;;
esac

# The image address is the one docs/containers.tsv records, never hard-coded.
if [ -z "$IMAGE" ]; then
    TSV="$PROJ/docs/containers.tsv"
    [ -f "$TSV" ] || { echo "no --image and no $TSV" >&2; exit 1; }
    IMAGE=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="name")n=i;if($i=="image")m=i};next}
                        $n=="genesis-cg"{print $m; exit}' "$TSV")
    [ -n "$IMAGE" ] || { echo "no genesis-cg row in $TSV" >&2; exit 1; }
    echo "[dna_shape] image from docs/containers.tsv: $IMAGE"
fi

if [ -n "$IDS" ]; then
    LIST="$IDS"
else
    LIST=$(find "$FASTA_DIR" -maxdepth 1 -name '*.fa' -exec basename {} .fa \; | sort)
fi
[ -n "$LIST" ] || { echo "no oligos found in $FASTA_DIR" >&2; exit 1; }
echo "[dna_shape] oligos: $(echo "$LIST" | wc -w)"

mkdir -p "$WORK_DIR/builds"
TODO=""; REUSED=0
for id in $LIST; do
    fa="$FASTA_DIR/$id.fa"
    [ -f "$fa" ] || { echo "missing FASTA for $id: $fa" >&2; exit 1; }
    if [ -f "$WORK_DIR/builds/${id}_cg.itp" ] && [ -f "$WORK_DIR/builds/${id}_cg.gro" ]; then
        REUSED=$((REUSED + 1)); continue
    fi
    # GENESIS_SETUP writes <id>_<arm>_dna_cg.{itp,gro}; the DNA half of those
    # is identical to what this step would build, so reuse the first match.
    if [ -n "$SETUP_DIR" ]; then
        found=$(find "$SETUP_DIR" -name "${id}_*_dna_cg.itp" | sort | head -1)
        if [ -n "$found" ] && [ -f "${found%.itp}.gro" ]; then
            cp "$found" "$WORK_DIR/builds/${id}_cg.itp"
            cp "${found%.itp}.gro" "$WORK_DIR/builds/${id}_cg.gro"
            echo "[dna_shape] $id: reused $(basename "$found")"
            REUSED=$((REUSED + 1)); continue
        fi
    fi
    TODO="$TODO $id"
done
N_TODO=$(echo "$TODO" | wc -w)
echo "[dna_shape] reusing $REUSED, building $N_TODO"

if [ "$N_TODO" -gt "$MAX_LOGIN" ] && [ -z "${SLURM_JOB_ID:-}" ] && [ "$FORCE" -eq 0 ]; then
    cat >&2 <<EOF
$N_TODO builds at ~26 s each is about $((N_TODO * 26 / 60)) minutes, past what a login
node should carry. Submit this script with sbatch instead (--ntasks=1
--cpus-per-task=1 --mem=4G --partition=defq), or pass --force.
EOF
    exit 1
fi

command -v singularity >/dev/null || { echo "singularity not found; module load singularity" >&2; exit 1; }
for id in $TODO; do
    echo "[dna_shape] building $id"
    singularity exec --cleanenv \
        --bind "$(cd "$FASTA_DIR" && pwd)":/fa:ro \
        --bind "$(cd "$WORK_DIR/builds" && pwd)":/out \
        "$IMAGE" bash -lc "set -euo pipefail; cd /out; \
            /opt/genesis_cg_tool/tools/modeling/DNA_general/build_dna.jl \
            -s /fa/$id.fa -C -t 1 -o $id"
    for f in "$WORK_DIR/builds/${id}_cg.itp" "$WORK_DIR/builds/${id}_cg.gro"; do
        [ -s "$f" ] || { echo "build_dna.jl produced no $f for $id" >&2; exit 1; }
    done
done

OUT="$PUBLISH_DIR/dna_shape"
mkdir -p "$OUT"
BUILDS=""
for id in $LIST; do BUILDS="$BUILDS --build $id=$WORK_DIR/builds/$id"; done
SHA=$(cut -d' ' -f1 "$PROJ/assets/3Dmol-3.0.0.min.js.sha256")

# shellcheck disable=SC2086  # $BUILDS and $CLEAN are deliberately word-split
pixi run --manifest-path "$PROJ/pixi.toml" python3 "$PROJ/bin/dna_shape.py" \
    $BUILDS $CLEAN --out-dir "$OUT" \
    --viewer-js "$PROJ/assets/3Dmol-3.0.0.min.js" --viewer-sha256 "$SHA" \
    --atract-min "$ATRACT_MIN" --helical-repeat "$REPEAT"
pixi run --manifest-path "$PROJ/pixi.toml" python3 "$PROJ/bin/dna_shape_gallery.py" \
    --summary "$OUT/dna_shape_summary.tsv" --out "$OUT/dna_shape_index.html"

echo "[dna_shape] outputs in $OUT"
echo "[dna_shape]   dna_shape_index.html   gallery, open this first"
echo "[dna_shape]   dna_shape_summary.tsv  one row per oligo"
echo "[dna_shape]   dna_shape_per_bp.tsv   one row per base pair"
echo "[dna_shape]   oligos/<id>_shape.html rotatable 3D model per oligo"
echo "[dna_shape] finished $(date -u +%Y-%m-%dT%H:%M:%SZ)"
