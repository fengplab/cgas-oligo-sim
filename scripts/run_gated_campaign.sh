#!/bin/bash
#SBATCH --job-name=gated_campaign
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
#
# Smoke run, then gates, then the campaign - as one unattended job.
#
# WHY THIS EXISTS. The checks that matter can only be run on real trajectories,
# and the campaign takes days. Running them by hand means being present twice,
# a week apart. This runs the smoke, refuses to continue if it fails a gate,
# and otherwise rolls straight into the campaign in the same work directory, so
# the smoke's replicates are the campaign's first replicates rather than
# throwaway work.
#
# WHAT GATES AND WHAT DOES NOT.
#   check_placement     GATE. Starts not on the shell invalidate the design.
#   check_run_health    GATE. A melted duplex, a periodic artifact, duplicate
#                       seeds or a truncated trajectory invalidate the data.
#   bound rate          GATE. Below --min-bound-rate the campaign is
#                       underpowered and should not start; see below.
#   calibrate_thresholds  REPORT, NOT A GATE. contact_cutoff and footprint_min
#                       enter only the ANALYSIS steps, so the surface can be
#                       read on return and extraction re-run with -resume
#                       against the same trajectories. Nothing is lost by
#                       simulating first. If it errors, that is logged and the
#                       campaign still proceeds.
#
# WHY THE SMOKE IS NOT WASTED. A replicate's seed is keyed on its index, not on
# the total count, so replicates 1..N of the smoke are byte-identical to the
# first N of the campaign and -resume reuses them. Measured in a stub run:
# raising the replicate count cached 7 of 9 simulation tasks. The same holds
# for raising --null_shuffles later, because GENESIS_SETUP carries
# cache 'deep'; without that directive every shuffle would be re-simulated.
#
# This means: do NOT clear .nextflow/ or the work directory between the two
# stages. Clear once, before this script runs, if you want a fresh start.
#
# MAIL. The header asks for --mail-type=END, the project's convention, which
# reports when the job ends however it ends. If you would rather be told
# specifically that a gate stopped it, submit with
#   sbatch --mail-type=END,FAIL scripts/run_gated_campaign.sh ...
#
# NO TIME LIMIT is set, by project rule. The campaign is expected to run for
# days; check your site's policy for the partition's own maximum.
#
# USAGE
#   sbatch scripts/run_gated_campaign.sh \
#       --smoke-oligos data/smoke_oligo.tsv \
#       --oligos data/oligos.tsv \
#       --prepared-structures data/prepared_structures.tsv \
#       --panel data/panel.tsv \
#       --structures config/structures.tsv \
#       --outdir /home/bradlem9/isilon/cGAS/cgas-oligo-sim/k4 \
#       --work-dir work_k4 \
#       --replicates 100 --shuffles 50 --null-replicates 20
#
# The smoke's PANEL is derived from --smoke-oligos automatically, because
# ENUMERATE_ARMS enumerates arms from the panel and main.nf fails the run if any
# enumerated (oligo, arm) cannot be joined to --oligos. Handing the campaign's
# four-oligo panel to a one-oligo smoke loses six of eight combinations and
# dies. Pass --smoke-panel to override.
#
# --smoke-oligos is a ONE-ROW copy of --oligos: the smoke runs a single oligo
# so that 30 replicates is 30 runs, not 30 per oligo. Its row must be one of
# the campaign's rows, byte for byte, or nothing caches.
#
# WHY --simulate_only IS PASSED BY DEFAULT. Without it main.nf requires
# params.rmsd_cutoff, which has no default because it can only be chosen FROM
# simulated poses - as main.nf puts it, requiring it up front "made the first
# real run impossible". simulate_only stops after occupancy extraction, which is
# exactly what this campaign produces. Re-running the same command later without
# the flag, with -resume, reuses every simulation task and carries on into pose
# clustering and the ChIP comparison. Pass --full-pipeline to turn it off, and
# then supply --rmsd_cutoff yourself after --.
#
# Anything after a bare -- is passed to both nextflow invocations.

set -euo pipefail

usage() {
    # The header comment, minus the #SBATCH directives, which are for the
    # scheduler rather than the reader.
    sed -n '2,/^set -euo/p' "$0" \
        | grep -v '^#SBATCH' \
        | sed 's/^#\{1,2\} \{0,1\}//; $d'
}

die() { echo "ERROR: $*" >&2; exit 1; }

SMOKE_OLIGOS=""; OLIGOS=""; PREPARED=""; PANEL=""; SMOKE_PANEL=""; STRUCTURES=""
OUTDIR=""; WORKDIR=""; BEAD_MAP=""
SMOKE_REPLICATES=30; SMOKE_SHUFFLES=1; SMOKE_NULL_REPLICATES=5
REPLICATES=100; SHUFFLES=50; NULL_REPLICATES=20
MIN_BOUND_RATE=0.20
BOX=550; CUTOFF_ELE=52; CONTACT_CUTOFF=12; EQUIL_FRAC=0.2
# nextflow.config still carries footprint_min = 12. The native 6CT9 footprint
# measured 10 bp at 12 A, and the occupancy surface reads 0.000 at
# (12 A, fp=12) - the native complex itself fails that gate - so 12 would
# reject native-like binding. The launcher forwards 10 explicitly rather than
# leaving the config default to apply silently. Change both together.
FOOTPRINT_MIN=10
SITE_REF=""          # enables SITE_OCCUPANCY (see main.nf); off when empty
SMOKE_ONLY=0
# The gate scripts import numpy, scipy and gemmi. The head job has none of
# them: `module load nextflow singularity` provisions neither, so a bare
# `python3` is the system interpreter and check_run_health.py dies with
# ModuleNotFoundError AFTER the smoke has already simulated. pixi is this
# project's route for standalone steps (see pixi.toml's [tasks]); override with
# --python-cmd to use a container instead, e.g.
#   --python-cmd "singularity exec -B $PWD <image> python3"
PY_CMD="pixi run python3"
START_MIN_GAP=52; START_SHELL_MAX=80
NSTEPS=3000000; CRDOUT_PERIOD=10000
PROFILE=slurm
SIMULATE_ONLY=1
DRY_RUN=0
PASSTHROUGH=""

while [ $# -gt 0 ]; do
    case "$1" in
        --smoke-oligos) SMOKE_OLIGOS="$2"; shift 2 ;;
        --oligos) OLIGOS="$2"; shift 2 ;;
        --prepared-structures) PREPARED="$2"; shift 2 ;;
        --panel) PANEL="$2"; shift 2 ;;
        --smoke-panel) SMOKE_PANEL="$2"; shift 2 ;;
        --structures) STRUCTURES="$2"; shift 2 ;;
        --outdir) OUTDIR="$2"; shift 2 ;;
        --work-dir) WORKDIR="$2"; shift 2 ;;
        --bead-map) BEAD_MAP="$2"; shift 2 ;;
        --smoke-replicates) SMOKE_REPLICATES="$2"; shift 2 ;;
        --smoke-shuffles) SMOKE_SHUFFLES="$2"; shift 2 ;;
        --smoke-null-replicates) SMOKE_NULL_REPLICATES="$2"; shift 2 ;;
        --replicates) REPLICATES="$2"; shift 2 ;;
        --shuffles) SHUFFLES="$2"; shift 2 ;;
        --null-replicates) NULL_REPLICATES="$2"; shift 2 ;;
        --min-bound-rate) MIN_BOUND_RATE="$2"; shift 2 ;;
        --box-angstrom) BOX="$2"; shift 2 ;;
        --cutoff-ele) CUTOFF_ELE="$2"; shift 2 ;;
        --contact-cutoff) CONTACT_CUTOFF="$2"; shift 2 ;;
        --footprint-min) FOOTPRINT_MIN="$2"; shift 2 ;;
        --site-reference-structure) SITE_REF="$2"; shift 2 ;;
        --smoke-only) SMOKE_ONLY=1; shift ;;
        --python-cmd) PY_CMD="$2"; shift 2 ;;
        --equil-frac) EQUIL_FRAC="$2"; shift 2 ;;
        --start-min-gap) START_MIN_GAP="$2"; shift 2 ;;
        --start-shell-max) START_SHELL_MAX="$2"; shift 2 ;;
        --nsteps) NSTEPS="$2"; shift 2 ;;
        --crdout-period) CRDOUT_PERIOD="$2"; shift 2 ;;
        --profile) PROFILE="$2"; shift 2 ;;
        --full-pipeline) SIMULATE_ONLY=0; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        -h|--help) usage; exit 0 ;;
        --) shift; PASSTHROUGH="$*"; break ;;
        *) die "unknown argument: $1 (try --help)" ;;
    esac
done

for pair in "smoke-oligos:$SMOKE_OLIGOS" "oligos:$OLIGOS" \
            "prepared-structures:$PREPARED" "panel:$PANEL" \
            "structures:$STRUCTURES" "outdir:$OUTDIR" "work-dir:$WORKDIR"; do
    name=${pair%%:*}; value=${pair#*:}
    [ -n "$value" ] || die "--$name is required (try --help)"
done
for f in "$SMOKE_OLIGOS" "$OLIGOS" "$PREPARED" "$PANEL" "$STRUCTURES"; do
    [ -f "$f" ] || die "$f: no such file"
done
# Checked here rather than by Nextflow's checkIfExists, which would fail after
# the smoke has already been simulated.
if [ -n "$SITE_REF" ]; then
    [ -f "$SITE_REF" ] || die "--site-reference-structure $SITE_REF: no such file"
fi

# The smoke's oligo must be one of the campaign's, byte for byte, or the
# campaign will not reuse a single replicate. Checked here rather than
# discovered a week later.
smoke_rows=$(grep -c . < "$SMOKE_OLIGOS")
[ "$smoke_rows" -eq 2 ] || die \
    "--smoke-oligos should hold a header and exactly ONE oligo; found \
$((smoke_rows - 1)) oligo row(s). The smoke runs every oligo in the sheet, so \
a longer sheet multiplies the smoke by that many."
smoke_row=$(sed -n '2p' "$SMOKE_OLIGOS")
grep -Fxq "$smoke_row" "$OLIGOS" || die \
    "the row in --smoke-oligos does not appear verbatim in --oligos, so the \
campaign would re-simulate the smoke instead of resuming it"

# ENUMERATE_ARMS enumerates arms from the PANEL, and main.nf fails the run if
# any enumerated (oligo, arm) cannot be joined to --oligos. So every
# sequence_id in a panel must appear in the oligos sheet it is paired with. A
# four-oligo panel against a one-oligo smoke sheet loses six of eight
# combinations and dies after BUILD_NULL_PANEL - minutes in, but only after a
# scheduler round trip.
panel_subset_of() {  # panel, oligos
    awk -F'\t' 'NR==FNR{if (FNR > 1) have[$1]; next}
                 FNR > 1 && !($1 in have) {print $1}' "$2" "$1"
}

# The smoke runs ONE oligo, so it needs a one-oligo panel. Derived from
# --smoke-oligos rather than asked for, because a mismatch here is invisible
# until the run dies.
smoke_id=$(printf '%s' "$smoke_row" | cut -f1)
if [ -z "$SMOKE_PANEL" ]; then
    SMOKE_PANEL="${SMOKE_OLIGOS%.tsv}_panel.tsv"
    if [ "$DRY_RUN" -eq 0 ]; then
        printf 'sequence_id\n%s\n' "$smoke_id" > "$SMOKE_PANEL"
    fi
fi
[ "$DRY_RUN" -eq 1 ] || [ -f "$SMOKE_PANEL" ] || die "$SMOKE_PANEL: no such file"

if [ "$DRY_RUN" -eq 0 ]; then
    for pair in "$SMOKE_PANEL:$SMOKE_OLIGOS" "$PANEL:$OLIGOS"; do
        pnl=${pair%%:*}; olg=${pair#*:}
        missing=$(panel_subset_of "$pnl" "$olg")
        [ -z "$missing" ] || die "these sequence_id(s) are in $pnl but not in \
$olg, so the run would lose those arms at the join and fail: \
$(printf '%s' "$missing" | tr '\n' ' ')"
    done
fi

case "$PWD" in
    /home/bradlem9/isilon/*)
        die "Launch from BeeGFS, not NFS (no file locking)" ;;
esac
case "$WORKDIR" in
    /home/bradlem9/isilon/*)
        die "--work-dir must be on BeeGFS, not NFS (no file locking)" ;;
esac

mkdir -p logs
STAMP=$(date +%Y%m%d-%H%M%S)
LOG="logs/gated_campaign_${STAMP}.log"

say() { echo "[gated $(date +%H:%M:%S)] $*" | tee -a "$LOG"; }

run() {
    say "+ $*"
    if [ "$DRY_RUN" -eq 1 ]; then return 0; fi
    "$@" 2>&1 | tee -a "$LOG"
}

nf_run() {  # replicates, shuffles, null_replicates, oligos, panel, extra...
    local reps="$1" shuf="$2" nullreps="$3" oligos="$4" panel="$5"; shift 5
    local sim_flag=""
    [ "$SIMULATE_ONLY" -eq 1 ] && sim_flag="--simulate_only"
    local site_flag=""
    [ -n "$SITE_REF" ] && site_flag="--site_reference_structure $SITE_REF"
    # shellcheck disable=SC2086  # PASSTHROUGH, sim_flag and site_flag are
    # deliberately split into separate words
    run nextflow run main.nf -profile "$PROFILE" $sim_flag \
        --oligos "$oligos" \
        --prepared_structures "$PREPARED" \
        --panel "$panel" \
        --structures "$STRUCTURES" \
        --cg_replicates "$reps" \
        --null_shuffles "$shuf" \
        --null_replicates "$nullreps" \
        --cg_box_size "$BOX" \
        --cg_start_min_gap "$START_MIN_GAP" \
        --cg_start_shell_max "$START_SHELL_MAX" \
        --cg_nsteps "$NSTEPS" \
        --cg_crdout_period "$CRDOUT_PERIOD" \
        --contact_cutoff "$CONTACT_CUTOFF" \
        --footprint_min "$FOOTPRINT_MIN" \
        --equil_frac "$EQUIL_FRAC" \
        $site_flag \
        --outdir "$OUTDIR" \
        -work-dir "$WORKDIR" \
        "$@" $PASSTHROUGH
}

say "project $PWD"
say "outdir  $OUTDIR"
say "workdir $WORKDIR"
say "smoke   ${SMOKE_REPLICATES} replicates, ${SMOKE_SHUFFLES} shuffle(s) x ${SMOKE_NULL_REPLICATES}"
say "campaign ${REPLICATES} replicates, ${SHUFFLES} shuffles x ${NULL_REPLICATES}"
say "smoke panel ${SMOKE_PANEL} (oligo ${smoke_id})"
say "gates: placement, run health, bound rate >= ${MIN_BOUND_RATE}"
if [ "$SIMULATE_ONLY" -eq 1 ]; then
    say "mode: --simulate_only (stops after occupancy extraction; rerun without"
    say "      it and with -resume to continue into pose clustering)"
else
    say "mode: full pipeline; main.nf will require --rmsd_cutoff"
fi
# Expected, not a fault: the power analysis puts the knee of the null's noise
# at R_null ~ 20 against R_obs 100, so nextflow warns that the two differ. Said
# here so a returning reader does not take it for a problem.
if [ "$NULL_REPLICATES" != "$REPLICATES" ]; then
    say "note: nextflow will warn that null_replicates (${NULL_REPLICATES})"
    say "      differs from cg_replicates (${REPLICATES}). That is deliberate:"
    say "      R_null ~ 20 is where the null's threshold noise flattens, so"
    say "      matching them costs ~5x the compute for ~0.01 of threshold."
fi

if [ "$DRY_RUN" -eq 0 ]; then
    module load nextflow singularity
    export SINGULARITY_CACHEDIR="$PWD/.singularity/cache"
fi

# ---------------------------------------------------------------- stage 0
# Proving the gate interpreter works costs two seconds. Discovering it does not
# costs the whole smoke: the first time stage 3 was ever reached, the smoke had
# already burned 46 minutes and 40 CPU hours before ModuleNotFoundError.
say "=== stage 0/5: gate interpreter ==="
if [ "$DRY_RUN" -eq 1 ]; then
    say "+ (dry run) $PY_CMD -c 'import numpy, scipy, gemmi'"
else
    say "+ $PY_CMD -c 'import numpy, scipy, gemmi'"
    # shellcheck disable=SC2086  # PY_CMD is deliberately word-split
    if ! $PY_CMD -c 'import numpy, scipy, gemmi' >> "$LOG" 2>&1; then
        die "the gate scripts cannot run: '$PY_CMD' failed to import numpy, \
scipy and gemmi. The head job provisions neither pixi nor a Python \
environment by itself. Either make pixi available (pixi.toml pins all three), \
or pass a container, e.g. --python-cmd \"singularity exec -B \$PWD \
oras://docker.io/bradlem9/cgas-python:<tag> python3\". Checked here so the \
smoke is not simulated first."
    fi
    say "gate interpreter OK: $PY_CMD has numpy, scipy and gemmi"
fi

# ---------------------------------------------------------------- stage 1
say "=== stage 1/5: smoke run ==="
nf_run "$SMOKE_REPLICATES" "$SMOKE_SHUFFLES" "$SMOKE_NULL_REPLICATES" \
    "$SMOKE_OLIGOS" "$SMOKE_PANEL"

RUN_DIR="$OUTDIR/genesis_cg_run"
OCC_DIR="$OUTDIR/extract_occupancy"
SETUP_DIR="$OUTDIR/genesis_setup"

if [ "$DRY_RUN" -eq 0 ]; then
    [ -d "$RUN_DIR" ] || die "$RUN_DIR not created; the smoke run published nothing"
    if [ -z "$BEAD_MAP" ]; then
        # A one-oligo smoke still sets up TWO sequences: the oligo and its
        # shuffle, which runs as <sequence_id>__sh<k> (SEP in
        # bin/shuffle_panel.py). So there are always at least two bead maps and
        # an earlier version of this script refused every real run at this
        # point, after the whole smoke had finished.
        #
        # Take the OBSERVED oligo's map: the shuffle's duplex is the same
        # length, so the health checks would read alike either way, but the
        # observed arm is the one the gates are about and the choice has to be
        # deterministic. awk rather than grep -v, because grep exits non-zero
        # on no match and would abort under set -e inside a substitution.
        n_maps=$(find "$SETUP_DIR" -name '*_bead_map.tsv' \
                 | awk '!/__sh/{n++} END{print n+0}')
        [ "$n_maps" -eq 1 ] || die \
            "found $n_maps observed-oligo bead maps under $SETUP_DIR (expected \
one, for the smoke's single oligo); pass --bead-map to choose"
        BEAD_MAP=$(find "$SETUP_DIR" -name '*_bead_map.tsv' \
                   | awk '!/__sh/{print; exit}')
    fi
    [ -f "$BEAD_MAP" ] || die "$BEAD_MAP: no such file"
    say "bead map $BEAD_MAP"
fi

# ---------------------------------------------------------------- stage 2
say "=== stage 2/5: placement gate ==="
# shellcheck disable=SC2086  # PY_CMD is deliberately word-split
    run $PY_CMD bin/check_placement.py \
    --placement-dir "$RUN_DIR" --occ-dir "$OCC_DIR" \
    --expect-min "$START_MIN_GAP" --expect-max "$START_SHELL_MAX"

# ---------------------------------------------------------------- stage 3
say "=== stage 3/5: run health gate ==="
# shellcheck disable=SC2086  # PY_CMD is deliberately word-split
    run $PY_CMD bin/check_run_health.py \
    --run-dir "$RUN_DIR" --occ-dir "$OCC_DIR" --bead-map "$BEAD_MAP" \
    --box-angstrom "$BOX" --cutoff-ele "$CUTOFF_ELE" \
    --contact-cutoff "$CONTACT_CUTOFF" --equil-frac "$EQUIL_FRAC" \
    --nsteps "$NSTEPS" --crdout-period "$CRDOUT_PERIOD" \
    --out "$OUTDIR/run_health_${STAMP}.tsv"

# ---------------------------------------------------------------- stage 4
say "=== stage 4/5: bound-rate gate ==="
# Every budget rests on this number. The shell start projects ~35%; well below
# that and the campaign cannot answer its question however long it runs, so it
# is better not to start than to find out in a week.
if [ "$DRY_RUN" -eq 1 ]; then
    say "+ (dry run) bound rate from $OCC_DIR vs $MIN_BOUND_RATE"
else
    BOUND_RATE=$(python3 - "$OCC_DIR" <<'PY'
import glob, json, os, sys
d = sys.argv[1]
files = glob.glob(os.path.join(d, "**", "*_occupancy_summary.json"), recursive=True)
if not files:
    sys.stderr.write(f"ERROR: no *_occupancy_summary.json under {d}\n")
    sys.exit(1)
obs = [f for f in files if "__sh" not in os.path.basename(f)]
if not obs:
    sys.stderr.write("ERROR: no OBSERVED summaries; all of them look like shuffles\n")
    sys.exit(1)
bound = 0
for f in obs:
    with open(f) as fh:
        bound += 0 if json.load(fh)["no_binding_events"] else 1
print(f"{bound / len(obs):.4f} {bound} {len(obs)}")
PY
    )
    rate=$(echo "$BOUND_RATE" | cut -d' ' -f1)
    n_bound=$(echo "$BOUND_RATE" | cut -d' ' -f2)
    n_obs=$(echo "$BOUND_RATE" | cut -d' ' -f3)
    say "bound rate $rate ($n_bound of $n_obs observed replicates)"
    # bash cannot compare floats; awk's exit status carries the verdict.
    if awk -v r="$rate" -v m="$MIN_BOUND_RATE" 'BEGIN{exit !(r < m)}'; then
        die "bound rate $rate is below --min-bound-rate $MIN_BOUND_RATE. The \
campaign would be underpowered: replicates where cGAS never touches the DNA \
carry no information about sequence. Not starting it. The trajectories are \
kept, so re-run the gates after changing the placement or the run length."
    fi
fi

# ---------------------------------------------------------------- stage 5
say "=== stage 5/5: threshold calibration (report only) ==="
# Deliberately not a gate: these thresholds enter only the analysis steps, so
# the surface can be read on return and extraction re-run against the same
# trajectories with -resume.
# shellcheck disable=SC2086  # PY_CMD is deliberately word-split
if [ "$DRY_RUN" -eq 1 ]; then
    say "+ (dry run) calibrate_thresholds"
elif $PY_CMD bin/calibrate_thresholds.py \
        --run-dir "$RUN_DIR" --bead-map "$BEAD_MAP" \
        --box-angstrom "$BOX" --equil-frac "$EQUIL_FRAC" \
        --out-grid "$OUTDIR/threshold_surface_${STAMP}.tsv" \
        --out-distances "$OUTDIR/contact_distances_${STAMP}.tsv" \
        2>&1 | tee -a "$LOG"; then
    say "calibration written; read it before trusting any occupancy number"
else
    say "WARNING: calibrate_thresholds failed. It is a report, not a gate, so \
the campaign continues; the thresholds are unchanged and can be calibrated \
later against the same trajectories."
fi

# ------------------------------------------------- stage 5b (if enabled)
# SITE_OCCUPANCY writes one table per replicate. Pooling them here is what
# makes the breakdown readable from a smoke run without a separate step: the
# per-replicate files stay published for anything finer.
SITE_DIR="$OUTDIR/site_occupancy"
if [ -n "$SITE_REF" ] && [ "$DRY_RUN" -eq 0 ]; then
    say "=== per-site contact breakdown (report only) ==="
    if [ -d "$SITE_DIR" ]; then
        n_site=$(find "$SITE_DIR" -name '*_site_occupancy.tsv' | wc -l)
        say "pooling $n_site per-replicate table(s) from $SITE_DIR"
        # Mean of each metric's mean across replicates. awk, not python, so
        # this cannot fail for a reason unrelated to the numbers.
        find "$SITE_DIR" -name '*_site_occupancy.tsv' -exec cat {} + \
            | awk -F'\t' '
                $1 != "metric" && $1 != "" {
                    key = $1 "\t" $2; sum[key] += $3; n[key]++
                    if ($6 != "") denom[key] = $6
                }
                END {
                    printf "  %-18s %-26s %8s %8s\n", "metric", "name",
                           "mean", "denom"
                    for (k in sum) {
                        split(k, f, "\t")
                        printf "  %-18s %-26s %8.3f %8s\n", f[1], f[2],
                               sum[k] / n[k], (k in denom ? denom[k] : "-")
                    }
                }' | sort | tee -a "$LOG"
        say "judge on/off-surface by share_structural_element, not by \
share_key_residues: the key residues are a sparse marker set and read low \
even for a native complex (6CT9 scores 0.072 at 12 A)."
    else
        say "WARNING: --site-reference-structure was given but $SITE_DIR does \
not exist. SITE_OCCUPANCY is gated on params.site_table as well; check that \
docs/cgas_sites.tsv is present."
    fi
fi

if [ "$SMOKE_ONLY" -eq 1 ]; then
    say "=== --smoke-only: stopping before the campaign ==="
    say "Gates passed. To run the campaign over the SAME work directory, \
re-run this script without --smoke-only; the campaign stage resumes, so the \
smoke's replicates become its first replicates rather than throwaway work. \
Do NOT clear $WORKDIR or .nextflow/ in between."
    exit 0
fi

# ---------------------------------------------------------------- campaign
say "=== gates passed: starting the campaign ==="
nf_run "$REPLICATES" "$SHUFFLES" "$NULL_REPLICATES" "$OLIGOS" "$PANEL" -resume

say "=== campaign finished ==="
say "KEEP $WORKDIR: it holds the trajectories, and extending the null panel \
later resumes from it."
