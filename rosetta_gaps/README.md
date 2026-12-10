# rosetta_gaps

Rebuild the unmodelled loops of the structures named in `config/structures.tsv`,
and write the repaired coordinates back as mmCIF for `structures.tsv` to point
at. Standalone: nothing here is a Nextflow module and `main.nf` does not call
it. It reads the same samplesheet the pipeline reads and writes a file the
pipeline can consume, and that is the whole coupling.

## Why two Rosetta stages

Next-generation KIC cannot build a residue that is not already in the pose. The
`loopmodel` documentation is explicit that the input is a *"Template pdb file
with real coordinates for all residues plus the first and last residue of each
loop region"*, and KIC moves are local perturbations in which the C-alpha of a
loop's first and last residue stays fixed. A residue absent from the crystal is
absent from the pose, so there is nothing to perturb.

So:

| stage | tool | job |
| - | - | - |
| 1 | `remodel` | insert the missing residues from a blueprint (`-remodel:quick_and_dirty true`, fragment insertion only) |
| 2 | `loopmodel` | build and close each span with NGK, `extend` set |

Stage 1 does **not** close the loops, on purpose. `-remodel:quick_and_dirty
true` is Rosetta's "only do fragment insertion", and stage 2's `extend` flag
discards whatever conformation stage 1 produced, so refining toward a 0.07 A
closure in stage 1 is work whose entire product is thrown away. A first attempt
without it spent 35 hours in `design_refine`, missed the closure threshold by
0.034 A, and kept zero poses.

Consequently `check_models.py --stage insert` **tolerates a break inside a loop
span** and records it as a note, while refusing one outside. Stage 2 tolerates
nothing: its output is what gets promoted, and `genesis_cg_tool` records the
measured C-alpha distance as the bond's `r0`, so a break that survives becomes a
stretched equilibrium bond with no restoring force and no error anywhere.

Stage 2's loop file sets the extend flag, which randomises the span with
idealised geometry before sampling. Stage 1's conformation is therefore
discarded: Remodel supplies connectivity, NGK does the modelling.

All of a chain's gaps go in **one** blueprint and **one** loop file. Pose
numbering shifts by the number of residues inserted below a position, so
inserting gaps in separate runs would leave every later loop file pointing at
the wrong residues — which Rosetta cannot detect. One gap-free pose also means
one output structure carries every rebuilt loop, instead of several structures
that each rebuilt a different one.

## Three numbering systems

Never mixed implicitly, because this is where this kind of code goes wrong:

| name | what it is | who uses it |
| - | - | - |
| author | the numbering in the deposited file; may be non-contiguous | `config/structures.tsv`, `gaps.tsv`, the repaired mmCIF |
| input pose | 1..N over **observed** residues only | the blueprint, Remodel |
| full pose | 1..M over observed **+** inserted | the loop file, loopmodel |

`numbering.tsv` records all three for every residue, and every loop file is
checked against it before it is written. Residue indices in a Rosetta loop file
are in Rosetta numbering, which runs continuously across chains — which is why
the protein chain is written first.

## Run order

This is a **one-off step**, not a pipeline. Everything runs on the cluster from
the project directory on BeeGFS.

The Python stages run on the **login node**: each is single-threaded, holds
well under 4 GB and downloads nothing. They go through `bin/run_step.sh`, which
writes `logs/<step>_<YYYYmmdd-HHMMSS>.log` with stdout and stderr combined and
records the command, the inputs and the versions of gemmi, pandas, numpy and
biopython before running anything. One file per invocation, so a re-run after a
fix does not overwrite the evidence of what the first run did. It refuses to
start from NFS.

The two **Rosetta stages are submitted with `sbatch`**, because `nstruct 500`
of `loopmodel` is neither single-threaded-for-a-few-minutes nor polite on a
login node.

One stage sits on the line: `check_models.py --stage ngk` reads and superposes
every model, so for several structures at `nstruct 500` it can run past a few
minutes. Time it on one structure first; if it is slow, submit it with the
standard header rather than leaving it on the login node.

Once `pixi.toml` exists these become `pixi run <task>`, each task calling
`bin/run_step.sh`. Until then, call the wrapper directly as shown.

```bash
# 0. Warm the image cache ONCE, then see what is actually in it. Both scripts
#    default to docker://rosettacommons/rosetta:serial; without this pull, every
#    array task would try to fetch it at the same time and race on one cache
#    entry. The flag files are written against this output, not against a guess.
mkdir -p logs          # every step below writes here; sbatch needs it to exist
module load singularity
export SINGULARITY_CACHEDIR="$PWD/.singularity/cache"
singularity pull --force "$SINGULARITY_CACHEDIR/rosetta_serial.sif" \
    docker://rosettacommons/rosetta:serial
bash rosetta_gaps/bin/probe_container.sh \
    > logs/probe_$(date +%Y%m%d-%H%M%S).log 2>&1
tail -40 logs/probe_*.log

#    Read the three values it reports into step 2: the database path the
#    BINARY resolves (not the one the fallback search prints), the binary
#    names, and whether every NGK option was accepted.

# 1. Enumerate the gaps of the UNCOMMENTED rows only (commented rows are
#    skipped).                                      [cluster, login node]
bash rosetta_gaps/bin/run_step.sh find_gaps \
  python3 rosetta_gaps/bin/find_gaps.py \
    --samplesheet config/structures.tsv \
    --out rosetta_gaps/work/gaps.tsv

# 2. Generate the job tree. --rosetta-db and the binary names come from step 0.
#    Add --clean when regenerating over a tree a Rosetta stage has already
#    run in: without it this step refuses, because the old models outlive
#    the blueprint they were built against.        [cluster, login node]
bash rosetta_gaps/bin/run_step.sh make_inputs \
  python3 rosetta_gaps/bin/make_inputs.py \
    --gaps rosetta_gaps/work/gaps.tsv \
    --out-dir rosetta_gaps/work \
    --rosetta-db <database path from step 0> \
    --loopmodel-bin <loopmodel binary from step 0> \
    --remodel-bin   <remodel binary from step 0> \
    --nstruct 500
#    Read rosetta_gaps/work/plan.tsv before submitting anything.

# 3. Stage 1, one task per structure.                [cluster, sbatch]
N=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="work_dir") c=i; next} {print $c}' \
      rosetta_gaps/work/jobs.tsv | sort -u | wc -l)
sbatch --array=1-$N rosetta_gaps/submit_insert.sbatch rosetta_gaps/work

# 4. Stage 1 check. The submit job does NOT run it: it needs gemmi and pandas
#    from the pixi environment, which a compute node's bare python3 lacks.
#                                                   [cluster, login node]
bash rosetta_gaps/bin/run_step.sh check_insert \
  python3 rosetta_gaps/bin/check_models.py \
    --work-dir rosetta_gaps/work/<structure_id> --stage insert

# 4a. ONLY if step 4 reports "residues outside every loop moved". That is one
#     number over the whole fixed set; this says which part of the fold
#     disagrees and therefore what to change.      [cluster, login node]
pixi run explain-drift -- --work-dir rosetta_gaps/work/<structure_id>

# 5. Stage 2, one task per jobs.tsv row.             [cluster, sbatch]
sbatch --array=1-$(( $(wc -l < rosetta_gaps/work/jobs.tsv) - 1 )) \
       rosetta_gaps/submit_ngk.sbatch rosetta_gaps/work

# 6. Validate, rank, and read the spread.           [cluster, login node;
#    see the note above if this runs long]
bash rosetta_gaps/bin/run_step.sh check_ngk \
  python3 rosetta_gaps/bin/check_models.py \
    --work-dir rosetta_gaps/work/<structure_id> --stage ngk

# 7. Promote ONE model. Lands where structures.tsv can point at it, with
#    <out>.flexible.tsv beside it: every rebuilt span in author numbering.
#    If spread_report.tsv calls any gap undetermined, --force needs a
#    --force-reason, which is recorded in that file.
#                                                   [cluster, login node]
bash rosetta_gaps/bin/run_step.sh promote \
  python3 rosetta_gaps/bin/promote.py \
    --work-dir rosetta_gaps/work/<structure_id> \
    --model rosetta_gaps/work/<structure_id>/runs/<task>/<model>.pdb.gz \
    --out data/structures/<structure_id>.repaired.cif
```

### Undetermined loops: flexible rather than promoted as-is

When the spread report calls a rebuilt gap undetermined, the top models
disagree and none of their conformations is supported by the data. Promoting
one as-is makes that conformation the AICG2+ native state. The alternative used
for 6CT9 is to keep the repaired chain for its sequence and starting
coordinates, and declare the rebuilt spans flexible: `promote.py` prints a
`flexible_auth` value (for example `253-260,290-304,364-370`) for the
`structures.tsv` row, and the CG build then drops native contacts and
structure-based angle and dihedral terms for those residues. See the main
README for what that changes in the force field.

Then put the printed line into `config/structures.tsv` in place of the row it
replaces, and run the pipeline as usual. **The WT reversion is not applied
here**: `prepare_structures.py` still does it, and that order is deliberate —
reverting before the repair would leave any substitution the rebuild introduced
undetected.

## What to check, and in what order

1. `plan.tsv` — the gaps, their merged loop definitions and their lengths.
   A gap you did not expect means `find_gaps.py` and your reading of the entry
   disagree; settle that before spending cluster time.
2. `insert_report.tsv` — every Remodel candidate, and why any was rejected.
3. `ngk_report.tsv` — every model, valid or not, with its total score.
4. `spread_report.tsv` — **the one to read before promoting.** Pairwise
   C-alpha RMSD of each rebuilt span across the top models, after superposing
   on the residues that were never rebuilt.

On the spread: in AICG2+ the reference structure defines the native contacts
and the equilibrium bond, angle and dihedral values, so whichever loop you
promote *becomes* the definition of the native state and nothing downstream can
penalise it. A gap whose top models agree is forced by the surrounding
structure. A gap whose top models disagree by several Angstrom is a modelling
assumption, and `promote.py` refuses it unless you pass `--force`. If you force
it, it belongs in the limitations of any claim that rests on that loop.

Three checks run on every model: the sequence must match
`expected_sequence.txt`, every consecutive C-N distance must be inside
`--bond-range`, and residues outside every loop must not have moved
(`--fixed-tol`).

The third check has three possible causes, which need opposite fixes, so
`explain_drift.py` tells them apart rather than leaving one RMSD to interpret:

- **pairing** — the paired positions hold residues of different identity, or
  the model is not the length `numbering.tsv` describes. The number is an
  artefact of the comparison; the loop file or the numbering is wrong.
- **hinge** — each fixed segment is internally rigid but they no longer
  superpose together. Remodel closed the loops by rotating the fold about
  them instead of building a loop that spans the gap. This is the dangerous
  one: `loopmodel` holds everything outside the loop fixed, so stage 2 cannot
  undo it, and the distorted fold would reach the force field looking clean.
- **rebuilt** — a fixed segment is internally distorted, so residues the
  blueprint marks `.` were not kept.

Do not raise `--fixed-tol` to get past this. The tolerance is 0.1 Å because
the residues are supposed to be untouched; a value of several Angstrom is not
a strict-threshold problem.

## Decisions baked in, and where to change them

| decision | default | flag |
| - | - | - |
| DNA and ions stay in the pose | keep | `--no-keep-nucleic`, `--no-keep-het` |
| models per structure | 500 | `--nstruct` |
| Remodel trajectories | 10 | `--num-trajectory` (Rosetta's own default) |
| Remodel models kept | 5 | `--save-top` |
| flank each side of a rebuilt span | 2 | `--flank` |
| shortest contiguous run of fixed residues | 4 | `--min-fixed-run` |
| two loops separated by a shorter run | refuse | `--merge-short-runs` |
| regenerating over a previous run's output | refuse | `--clean` |
| longest run to attempt | 12 residues | `--max-len` (on `find_gaps.py`) |
| method | NGK | `--compare-gap <id>` also runs KIC-with-fragments on one loop |

DNA is kept by default because a loop at a DNA interface modelled with the DNA
removed is built in the wrong state — the same reason an apo donor was ruled
out for the KRKR loop in the gap-closing plan. For a structure with no DNA the
flag does nothing.

### Regenerating a tree

`make_inputs.py` rewrites the inputs but has no reason to touch the outputs,
so a model from the previous blueprint survives in place. `check_models.py`
globs `[0-9]*.pdb`, so that model is then graded against the new numbering: on
6CT9 this reproduced an 18.78 Å drift failure and two centroid shifts digit
for digit after `--merge-short-runs` had in fact taken effect, because the
model was never rebuilt. Stage 2 reading a stale `insert_selected.pdb` is
worse, since nothing signals it. The step now refuses unless `--clean` is
given, and names what it would remove.

### Gaps that sit close together

Each run of fixed residues keeps its torsions, so it behaves as a rigid lever
anchored by the loop on either side, about 3.8 Å of reach per residue. One
residue is a single C-alpha: it pins a position and holds no orientation at
all, so Remodel can satisfy closure by rotating everything downstream about
that one atom. On 6CT9, gaps at auth 292-294 and 300-302 are five observed
residues apart, so at `--flank 2` exactly one fixed residue was left between
their loop spans; the model came back closed, correctly sequenced, and with
segments 145-203 and 211-361 displaced by 50 and 58 Å, each still internally
rigid. `--min-fixed` did not see it, because 332 residues were fixed in total.

`--min-fixed-run` now refuses that arrangement, and the choice of what to do
instead is a scientific one, not a setting to raise:

- **lower `--flank`** — keeps the observed residues between the gaps fixed, at
  the cost of less closure freedom on *every* loop, since `--flank` is global.
  Five observed residues give a run of 3 at `--flank 1`.
- **`--merge-short-runs`** — folds the starved run into one longer loop, so the
  anchors sit in long rigid segments. This rebuilds that run's observed
  residues rather than keeping their crystallographic conformation, which is
  why it is opt-in.

Two files describe the rebuilt region and the two stages read different ones:
stage 1 reads `insert.blueprint`, stage 2 reads `loops/all.loop`. They must
agree, so `tests/check_blueprint_spans.py` asserts that a residue is mobile in
the blueprint exactly when it lies inside a loop span. They disagreed once:
`--merge-short-runs` merged the loop file and `provenance.json` but not the
blueprint, so Remodel still saw two loops with one fixed residue between them
and hinged the fold about it, while every loop-file assertion passed.
- **use a different structure** — if the two gaps bracket the region the
  result depends on, a rebuilt interface is a modelling assumption wearing the
  clothes of a crystal structure.

Two things this does **not** attempt: terminal runs, because KIC holds a loop's
end C-alphas fixed and a terminal run has no anchor on one side; and runs longer
than `--max-len`. `find_gaps.py` lists both with the reason in the `reason`
column rather than dropping them silently.

The dimer is not modelled directly. Repair the monomer, then let
`prepare_structures.py` expand the assembly from the repaired file — which is
why `promote.py` preserves the deposited `_pdbx_struct_assembly*` categories.
A two-copy pose would double every gap, and Remodel's `-run:chain` takes one
chain at a time.

## Running this on a different cluster

Every Slurm setting here is tuned for one site, and a wrong one usually shows
up as a job that queues forever or is killed, not as an error naming the cause.

- **Wall time.** Both submit scripts set **no** time limit, by project rule.
  That holds only where the partition's `DefaultTime` is long enough, and an
  NGK array at `nstruct 500` is not quick. Read `DefaultTime` and `MaxTime`
  from `scontrol show partition <name>`. If the default is short, tasks are
  killed partway through and Rosetta reports nothing; you then have to add
  `--time` to both scripts, which departs from this project's rule, so record
  that you did.
- **Partition.** `--partition=defq` in both scripts. Replace it with one that
  exists on your cluster (`sinfo -s`).
- **CPU and memory.** One task, one CPU: Rosetta here is a single process per
  array task, and `ldd` on the binary in step 0 tells you whether your image
  is an MPI build. `--mem` is **8G** for insert and **12G** for NGK, the
  latter because `-loops:kic_rama2b` is documented to raise memory use to
  about 6G. Both are marked `# UNVERIFIED` in the scripts: read the real
  figure off the first array with
  `sacct -j <jobid> --format=JobID,MaxRSS,State` and lower them.
- **Array size.** One task per `jobs.tsv` row, which at `nstruct 500` with a
  `--chunk` of 25 is 20 tasks per structure per style. Check your site's
  limits with
  `sacctmgr show assoc where user=$USER format=user,maxsubmitjobs` and
  `scontrol show config | grep MaxArraySize`, and raise `--chunk` to make
  fewer, longer tasks if either is tight.
- **Mail user.** Both scripts mail a hard-coded address. Change
  `--mail-user`, or delete it with `--mail-type`.
- **Storage.** Run from a filesystem with file locking; both scripts refuse to
  start from NFS. Rosetta writes one directory per array task, so the job tree
  grows with `nstruct` — keep it on scratch, not on a quota'd home.
- **Container runtime.** `singularity`, after `module load singularity`. There
  is no `apptainer` alias here; if your site ships Apptainer under its own
  name, change the `module load` line and the `singularity exec` calls.

## Tests

```bash
bash rosetta_gaps/tests/run_tests.sh
```

42 assertions over gap enumeration and its refusal paths, job generation and
its numbering, the three model-validity checks, the spread arithmetic,
promotion with metadata preservation, and acceptance of the promoted file by
`bin/prepare_structures.py`. The fixture is a synthetic 20-residue peptide with
planted gaps and an author-numbering offset, so a script that confuses the
numbering systems fails visibly.

Rosetta itself is not exercised: no `remodel`, no `loopmodel`, no container, no
Slurm. The flag names come from the current Rosetta documentation, not from
`-help` on your image — which is what step 0 is for.
