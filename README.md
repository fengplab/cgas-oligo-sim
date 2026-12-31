# cgas-oligo-sim

Occupancy site calling, representative-pose selection and visualisation for
cGAS binding on candidate oligos.

**This is the cluster pipeline.** A laptop branch is maintained separately and
is not part of this tree.

---

## Status

| Component | State |
| - | - |
| `CALL_SITES` | implemented, tested on synthetic fixtures |
| `CLUSTER_POSES` | implemented, tested on synthetic fixtures |
| `MAKE_FIGURES` | implemented (figures 1, 2, 5), tested |
| `BUILD_INDEX` | implemented, tested |
| `CG_FREE_ASSOC` | **stub only** |
| `BUILD_NULL_PANEL`, `ASSEMBLE_NULL` | implemented: matched mononucleotide-shuffle null, simulated in the run; tested on synthetic fixtures and stub runs |
| Figure 4 (fold geometry) | not implemented - needs bend-angle output from the CG tier |
| Figure 6 (ChIP overlay) | not implemented - needs the ChIP dataset |

### Not implemented, and why

`CG_FREE_ASSOC` raises an error if run. The truncated and full-length
constructs cannot share a potential, so the choice of an IDR-capable engine
for the full-length construct is an open decision and its command will not be
written from memory.

### Starting positions and the box

`GENESIS_SETUP` merges the DNA (as built, along z) and the protein (crystal
frame) into one `.gro` that is **not** a starting structure: the two overlap.
Each `GENESIS_CG_RUN` replicate then places the protein itself
(`bin/place_protein.py`):

- the DNA is centred in the box;
- cGAS gets a random orientation and position, drawn from that replicate's
  seed, at least `cg_start_min_gap` from the DNA **and its periodic copies**
  (default: the Debye-Hueckel cutoff `cg_cutoffdist_ele`, 52 A). No
  electrostatic pair is inside the cutoff at step 0, so the first encounter
  comes from diffusion;
- with `cg_start_shell_max` set (default **80 A**), the start is confined to a
  **shell** between `cg_start_min_gap` and that distance, instead of anywhere
  in the box (see below);
- the draw (seed, rotation, position, gap achieved) is published as
  `genesis_cg_run/<prefix>_placement.tsv`, and also opens each replicate's log
  in the same directory.

`cg_box_size` defaults to **550 A**, about 10 uM for one cGAS and one oligo.
`GENESIS_SETUP` refuses a box in which the DNA or the protein would come within
`cg_start_min_gap` of its own periodic copy, and names the minimum box for that
oligo. An 80 bp oligo is about 265 A long. `cg_boundary` must be `PBC`.

#### Why the start is on a shell

The first pilot drew the start uniformly in the box, and most of the cost went
nowhere. In a 550 A box only about **1.4%** of the volume lies within 52 A of a
60-mer, so **82% of replicates never touched the DNA** and the arms could not be
told apart. The measured bound rate fell monotonically with starting distance
(45% below 60 A to 9% beyond 200 A over 1000 null replicates; Cochran-Armitage
z = -7.4, p = 1.5e-13), and applying those distance-matched rates to the
observed arm predicted 9.4 bound against 8 seen - no detectable difference.

A longer run is the wrong lever. Arrival times from the same run show the tail
decaying about x0.75 per 5 ns, so doubling `cg_nsteps` to 60 ns would lift the
bound rate from 17.2% to roughly 20% at twice the cost per run: 11.4 CPU h per
informative replicate against 6.5. A 52-80 A shell instead projects about 35%
bound at roughly 3.2 CPU h per informative replicate.

**This changes what Arm 1 measures.** A uniform-in-box start measures encounter
rate and occupancy together; a shell start measures **occupancy given an
encounter**. For a ChIP occupancy proxy that is the intended observable, since
ChIP does not report how long cGAS took to find a fragment. Set
`cg_start_shell_max = null` to reproduce the first pilot's behaviour.

The shell is sampled by rejection from the same uniform draw, so a start is
uniform over the *accessible region* of the shell rather than uniform in the gap
itself. Realised gaps therefore skew toward `cg_start_shell_max` (median about
67 A for a 60-mer in a 550 A box). 80 A rather than tighter because acceptance
falls steeply (6.3% of draws at 52-80 A, 1.6% at 52-60 A) while the projected
bound rate barely moves (35% to 38%).

The box stays at 550 A. Box size does not affect CG cost - the cutoffs do - and
once the start is on a shell the box only has to keep the periodic copies clear.

#### Smoke test before a campaign

`bin/check_placement.py` reads the published placement records back and refuses
a run whose starts did not land where they were meant to. Run a short job first
and check it before committing CPU hours:

Size it so that some replicates bind. At a ~35% bound rate five replicates
bind about twice, which proves the plumbing and tells you nothing downstream of
binding, so the checks below need roughly **30 observed replicates on one
oligo plus a few shuffles** — about 130 runs, a few hours' wall time against a
campaign of ten thousand.

```bash
# cluster, from the project directory on BeeGFS
nextflow run main.nf -profile slurm \
    --cg_replicates 30 --null_shuffles 5 --null_replicates 20 \
    --outdir <publish-dir>/smoke -work-dir work_smoke

# cluster, login node. Fails if the starts are not on the shell.
python3 bin/check_placement.py \
    --placement-dir <publish-dir>/smoke/genesis_cg_run \
    --occ-dir <publish-dir>/smoke/extract_occupancy \
    --expect-min 52 --expect-max 80 \
    2>&1 | tee logs/check_placement_$(date +%Y%m%d-%H%M%S).log

# cluster, login node. The faults that leave plausible output behind.
python3 bin/check_run_health.py \
    --run-dir <publish-dir>/smoke/genesis_cg_run \
    --occ-dir <publish-dir>/smoke/extract_occupancy \
    --bead-map <publish-dir>/smoke/genesis_setup/<prefix>_bead_map.tsv \
    --box-angstrom 550 --cutoff-ele 52 --contact-cutoff 12 \
    --equil-frac 0.2 --nsteps 3000000 --crdout-period 10000 \
    --out <publish-dir>/smoke/run_health.tsv \
    2>&1 | tee logs/check_run_health_$(date +%Y%m%d-%H%M%S).log
```

A separate `-work-dir` keeps the smoke run from seeding the campaign's cache
with thirty-replicate tasks.

#### What `check_run_health.py` looks for

Everything in the first pilot exited zero. These are the failures that leave
plausible output:

| check | why it is not caught elsewhere |
| - | - |
| **Duplex integrity** | nothing checks the oligo is still a duplex. Occupancy against a melted oligo looks normal. Pairs are compared against their own first-frame distance, so no literature constant is needed; terminal fraying is reported apart from interior melting |
| **Periodic self-interaction** | the 52 A gap holds only at step 0. Touching one periodic copy is physically fine; touching **two at once**, or the DNA touching its own image, is a finite-size artifact that produces an ordinary-looking trajectory |
| **Binding vs the equilibration cut** | with a 52-80 A shell start most arrivals land inside the discarded leading `equil_frac`, so replicates can be already bound when measurement begins and the observable shifts from "does it bind" to "does it stay bound" |
| **Output completeness** | a replicate missing a trajectory, log, placement record or summary shrinks n with no error |
| **Seed and start uniqueness** | a shared seed or identical start duplicates a trajectory and inflates apparent n |
| **Frame count** | `extract_occupancy` refuses only fewer than `min_frames_occ` analysed frames, so a trajectory truncated to half its length passes silently |

Bookkeeping faults always fail. The two physics checks fail only past
thresholds that are judgement calls — `--pair-break-factor`,
`--max-broken-frac`, `--max-multi-image-frac` — and the distributions print
either way, so the judgement stays yours.

#### Running the smoke test and the campaign as one job

`scripts/run_gated_campaign.sh` runs the smoke, applies the gates, and rolls
into the campaign only if they pass — so the two do not need a person between
them:

```bash
# cluster, from the project directory on BeeGFS
sbatch scripts/run_gated_campaign.sh \
    --smoke-oligos data/smoke_oligo.tsv \
    --oligos data/oligos.tsv \
    --prepared-structures data/prepared_structures.tsv \
    --panel data/panel.tsv \
    --structures config/structures.tsv \
    --outdir <publish-dir>/k4 \
    --work-dir work_k4 \
    --replicates 100 --shuffles 50 --null-replicates 20
```

The smoke's *panel* is derived from `--smoke-oligos` automatically.
`ENUMERATE_ARMS` enumerates arms from the panel, and `main.nf` fails the run if
any enumerated `(oligo, arm)` cannot be joined to `--oligos` — so handing a
four-oligo panel to a one-oligo smoke loses six of eight combinations and dies
after `BUILD_NULL_PANEL`. The launcher also refuses, before launching anything,
a `--panel` naming a `sequence_id` absent from `--oligos`. `--smoke-panel`
overrides the derived file.

`--smoke-oligos` is a **one-row** copy of `--oligos`: the smoke runs every
oligo in the sheet it is given, so a single row keeps 30 replicates at 30 runs
rather than 30 per oligo. The script refuses a longer sheet, and refuses a row
that does not appear verbatim in `--oligos`, because the campaign would then
re-simulate the smoke instead of resuming it.

What gates and what does not:

| stage | behaviour on failure |
| - | - |
| `check_placement` | **stops.** Starts off the shell invalidate the design |
| `check_run_health` | **stops.** A melted duplex, a periodic artifact, duplicate seeds or a truncated trajectory invalidate the data |
| bound rate below `--min-bound-rate` (default 0.20) | **stops.** Replicates where cGAS never touches the DNA carry no information about sequence, so the campaign would be underpowered however long it ran |
| `calibrate_thresholds` | **logs a warning and continues.** `contact_cutoff` and `footprint_min` enter only the analysis steps, so the surface can be read later and extraction re-run against the same trajectories with `-resume` |

The launcher passes `--simulate_only` by default, which stops after occupancy
extraction. Without it `main.nf` requires `params.rmsd_cutoff`, which has no
default because it can only be chosen *from* simulated poses — the campaign is
the run that produces them. To continue into pose clustering and the ChIP
comparison afterwards, re-run the same command without the flag and with
`-resume`; every simulation task is reused. `--full-pipeline` turns it off, in
which case supply `--rmsd_cutoff` after a bare `--`.

Nextflow will warn that `null_replicates` differs from `cg_replicates`. That is
deliberate — `R_null ≈ 20` is where the null's threshold noise flattens, so
matching them costs about five times the compute for roughly 0.01 of threshold.
The launcher says as much in its log so a returning reader does not take it for
a fault.

Both stages share one work directory, so the smoke's replicates become the
campaign's first replicates. **Do not clear `.nextflow/` or the work directory
between them** — that cache is what links the two. Clear once beforehand if you
want a fresh start. `--dry-run` prints every command without submitting
anything.

The header asks for `--mail-type=END`, the project convention. To be told
specifically when a gate stops the job, submit with
`sbatch --mail-type=END,FAIL`.

#### Setting the measurement thresholds from the smoke run

`contact_cutoff` is marked `UNVERIFIED` in `nextflow.config` and `footprint_min`
has never been calibrated, yet both gate every occupancy number downstream.
`bin/calibrate_thresholds.py` reports what each choice would produce:

```bash
# cluster, login node
python3 bin/calibrate_thresholds.py \
    --run-dir <publish-dir>/smoke/genesis_cg_run \
    --bead-map <publish-dir>/smoke/genesis_setup/<prefix>_bead_map.tsv \
    --box-angstrom 550 --equil-frac 0.2 \
    --out-grid docs/threshold_surface.tsv \
    --out-distances docs/contact_distances.tsv \
    2>&1 | tee logs/calibrate_thresholds_$(date +%Y%m%d-%H%M%S).log
```

It gives three things: the protein–DNA contact-distance distribution, which is
what a cutoff has to be chosen against; the footprint-size distribution at each
candidate cutoff, since footprint depends on the cutoff and the two cannot be
chosen independently; and the **occupancy surface** over the
`contact_cutoff × footprint_min` grid — the pipeline's headline number at each
pair. A threshold the result is insensitive to needs no argument; one it is
sensitive to needs a recorded reason.

The sweep is not a reimplementation: it imports `contiguous_runs` and
`load_frames` from `extract_occupancy`, and the test suite asserts each grid
cell equals what `extract_occupancy` actually computes at that pair, at nine
threshold pairs. If the two ever diverge the suite fails.

It also reports whether contact measured on raw coordinates — which is what
`extract_occupancy` does — ever disagrees with contact under the minimum-image
convention. A protein that wanders across a periodic boundary and binds a copy
of the DNA is currently scored as **not in contact**. Whether that is a defect
or intended is a scientific question; the number is reported so it can be
settled from data.

#### Where footprint_min should come from

`footprint_min` is the least grounded parameter in the pipeline: on the smoke run
it sits at the median of the observed footprint distribution, so it discards
about half the contact frames. The defensible basis is cGAS's real footprint on
DNA, measured from a complex:

```bash
# cluster, login node. First check the prepared structure still has its DNA.
python3 bin/native_footprint.py --structure <prepared 6CT9 cif> --list-chains
python3 bin/native_footprint.py --structure <prepared 6CT9 cif> \
    --out docs/native_footprint.tsv \
    2>&1 | tee logs/native_footprint_$(date +%Y%m%d-%H%M%S).log
```

It reports, per protein chain, the nucleotides contacted and the longest
contiguous run of them — the same quantity `extract_occupancy` computes — at a
range of heavy-atom cutoffs. Two warnings it raises for itself:

- **It is not the pipeline's bead distance.** A 4 Å heavy-atom contact and a
  12 Å bead-centre contact measure the same interface differently, and the bead
  footprint is normally wider. Treat this as the structural floor; `--help-cg`
  prints how to get the number in bead units.
- **A crystal construct can censor it.** If the contacted run reaches either end
  of the duplex, the footprint is a lower bound rather than a measurement, and
  the script says so per chain.

It counts per `(protein chain, nucleic chain)` pair, because cGAS dimerises on
DNA while the pipeline simulates a monomer — a footprint summed over both
protomers would be roughly twice what the simulation can produce.

It then reports the **duplex-pooled** footprint, which is the quantity
`extract_occupancy` actually computes: that code takes `nt_index` from every
contacted bead with no strand distinction, and `merge_cg_system.py` numbers the
second strand in reverse, so a pipeline footprint is a run of consecutive **base
pairs** pooled across both strands. Pooling can only lengthen the run — contacts
on opposite strands at neighbouring base pairs join into one footprint where the
per-strand figures show two short ones. Base pairs are identified from C1'–C1'
distance rather than assumed from residue numbering, because deposited strands
differ in length and numbering (in 6CT9, one runs 4..16 and the other 1..16).
**Compare `footprint_min` against the pooled row, not the per-strand rows.**

#### Interface RMSD, and why it is not in that script

`rmsd_cutoff` has no default and the config says it must be set.
`bin/cluster_poses.py --report-only` already emits pairwise-RMSD percentiles and
a nine-point cutoff sweep, so this needs wiring rather than new arithmetic:

```bash
# cluster, login node. --rmsd-cutoff is required even in report-only mode;
# the value is ignored while reporting.
python3 bin/cluster_poses.py --report-only \
    --npz <pose.npz> --site-id <site> --sequence-id <seq> \
    --contacts <contacts.tsv> --rmsd-cutoff 1 --min-frames 10 \
    --out-pdb /dev/null --out-clusters /dev/null \
    --out-summary docs/rmsd_sweep.json \
    2>&1 | tee logs/rmsd_sweep_$(date +%Y%m%d-%H%M%S).log
```

**This cannot be driven from a simulation smoke run.** Poses enter the pipeline
through the `--poses` samplesheet as an independent input; no step converts a
trajectory into a pose `npz`, and the two contacts schemas differ
(`cluster_poses` expects `site_id` and `position`, `extract_occupancy` writes
`sequence_id`, `arm`, `replicate` and `nt_position`). So the RMSD sweep runs on
whatever pose set you supply. Turning simulation trajectories into poses would
be a new step and a scientific decision about which frames constitute a pose —
not a calibration.

It fails if any start sits outside its own recorded window, if the shell is not
the one you expected (`--expect-max` catches a run whose `cg_start_shell_max`
was silently unset), or if there are no placement records at all. With
`--occ-dir` it also reports the bound fraction, which is the number a replicate
budget is built from.

### The matched null

Each oligo is shuffled `null_shuffles` times (mononucleotide: composition kept,
arrangement randomised; seeded per oligo and shuffle, so raising the count
keeps the existing shuffles). The shuffles run in **every arm**, through the
same setup, simulation and extraction as the oligos, under the id
`<sequence_id>__sh<k>`; an oligo id containing `__sh` is refused. Per arm,
`ASSEMBLE_NULL` turns them into `assemble_null/null_occupancy_<arm>.tsv`
(`sequence_id, shuffle_id, replicate, position, dwell_frac`, keyed on the
original oligo), refusing if any shuffle lacks a replicate, and `CALL_SITES`
thresholds that arm against it. Shuffles never enter the observed occupancy
tables, contacts, poses or figures.

The mononucleotide decision, its rationale and its limitation (it also changes
dinucleotide steps, which 3SPN.2C reads as DNA shape) are recorded in the
header of `modules/local/build_null_panel/main.nf`.

#### Extending the null panel later

A campaign can be launched at one shuffle count and deepened afterwards without
paying for the first batch again. `shuffle_panel.py` draws shuffle *k* from a
generator seeded by `(seed, sequence_id, k)`, independent of `S`, so shuffles
1..S are the same sequences whatever `S` becomes; `GENESIS_SETUP` carries
`cache 'deep'` so Nextflow matches them by content rather than by timestamp.
Raise `--null_shuffles` and resume **in the same work directory**:

```bash
nextflow run main.nf -profile slurm -resume \
    --null_shuffles 200 ... -work-dir <same work dir as before>
```

Only the new shuffles simulate. The same holds for raising `--null_replicates`,
since a replicate's seed is keyed on its index rather than on the total.

Two conditions: the work directory must still be there (it holds the
trajectories, so budget for it on BeeGFS and do not clear it if you intend to
extend), and the simulation parameters must be unchanged — altering
`cg_nsteps`, `cg_box_size`, `cg_start_shell_max` or anything else the run task
reads invalidates every trajectory, as it should.

`null_replicates` defaults to `cg_replicates`. The threshold is a percentile of
per-position **means**, so a null with fewer replicates is noisier, wider, and
its percentile higher; a mismatched value is allowed with a warning.

#### Could oligos share a null panel?

Because every oligo gets its own shuffles, the null panel is the great bulk of
a campaign's cost. Sharing one panel between similar oligos is the largest
saving available, but it is only legitimate if a shuffle of oligo A is a valid
null for oligo B. Under a **mononucleotide** shuffle that means their A/C/G/T
counts must match — dinucleotide differences cannot affect exchangeability,
because the shuffle randomises dinucleotides anyway.

`bin/panel_composition.py` measures the mismatch a shared panel would
introduce. It reports which oligos share an identical count vector (those can
share a panel with no approximation at all), and for a proposed number of
GC-binned panels the worst within-bin mismatch in **bases out of the oligo
length** — the honest unit, since a shared panel means the null carries that
many bases of the wrong type. It also reports dinucleotide distances against a
sampling **noise floor**, because a 60-mer has only 59 dinucleotide steps over
16 categories, so two samples of one distribution are already far apart by
chance.

```bash
# cluster, login node, from the project directory on BeeGFS
python3 bin/panel_composition.py \
    --fasta <publish-dir>/prepare_sequences/*.fa \
    --out docs/panel_composition.tsv \
    --pairs-out docs/panel_composition_pairs.tsv \
    2>&1 | tee logs/panel_composition_$(date +%Y%m%d-%H%M%S).log
```

It reports and decides nothing: whether a given mismatch is acceptable is a
scientific judgement.

**Cost.** `cg_replicates x (1 + null_shuffles)` simulations per oligo per arm:
100 x 101 = 10,100 at the defaults, so 202,000 per arm for 20 oligos. Choose
`cg_replicates` from a pilot first (below, *Choosing the replicate count*).

`--null_occupancy <tsv>` replaces the in-run null for **every** arm and skips
the shuffle simulations; without `--oligos` it is required.

---

## Before the first run

1. **Nothing to set for images.** Every process runs in a published image
   named in `docs/containers.tsv` (see Containers below), and the run stops
   before any task starts if a required image is missing. A GENESIS step runs
   from a local install **only** if your config sets `julia_exe`
   (`GENESIS_SETUP`) or `genesis_bin` (`GENESIS_CG_RUN`).
2. **Confirm the GPU GRES string** in the `gpu` label in `nextflow.config`.
   It is marked `# UNVERIFIED:` and is a guess at `--gres=gpu:1`. The `gpu`
   label is unused by this branch but will be wrong for the simulation tiers
   if left unchecked.
3. **Choose `params.rmsd_cutoff` from your own data.** It has no default, on
   purpose. A cutoff below the data's noise floor silently yields one cluster
   per frame; above it, one cluster holding everything. Both produce a
   confident-looking PDB. Run the diagnostic first:

   ```
   cluster_poses.py --npz <a representative site>.npz --site-id X \
       --sequence-id Y --contacts contacts.tsv --min-frames 50 \
       --rmsd-cutoff 1 --report-only \
       --out-pdb /dev/null --out-clusters /dev/null --out-summary rmsd_report.json
   ```

   Pick a cutoff on the plateau where cluster count is low *and* the top
   cluster is a real majority.

---

## Parameters

| Param | Default | Meaning |
| - | - | - |
| `null_percentile` | 90 | percentile of the matched shuffle null used as the occupancy threshold |
| `dwell_min` | 0.05 | within one replicate, the fraction of post-equilibration frames with cGAS resident at a position for that replicate to count as occupying it |
| `replicate_min` | **unset** | optional gate: fraction of replicates that must occupy a site before it is rendered. Unset means no gate - every site clearing the null is rendered, and `replicate_frac` is reported per site so a value can be chosen from real data |
| `rmsd_cutoff` | **unset** | gromos clustering cutoff, Angstrom. Must be set; see above |
| `min_top_pop_frac` | 0.05 | fail a site whose largest cluster is smaller than this |
| `min_frames` | 50 | fail a site with fewer pooled frames |
| `bootstrap_n` | 2000 | bootstrap resamples for the occupancy CI |
| `seed` | 20261120 | recorded in the run report |
| `vendor_js` | false | false = 3Dmol.js from CDN; true = inline it (needs `js_bundle`) |

### Choosing `replicate_min`

`tiers.tsv` reports, for each sequence, how many positions clear the null at
replicate-fraction tiers 0.2 / 0.4 / 0.6 / 0.8, **and how many the shuffle null
itself produces at each tier**. That second column is the specificity curve:
pick the tier where the null's count collapses. On the synthetic fixture the
null yields ~6 positions per shuffle at 0.2, 0.2 at 0.4, and 0.0 at 0.6+.
Do this against real data, not the fixture.

---

## Input contracts

`occupancy` (TSV): `sequence_id, replicate, position, dwell_frac`
`null_occupancy` (TSV): `sequence_id, shuffle_id, replicate, position, dwell_frac`
`poses` (TSV samplesheet): `sequence_id, site_id, npz_path`
`contacts` (TSV): `sequence_id, site_id, residue, position, contact_frac`

Pose NPZ must contain `coords` (frames, beads, 3), `bead_labels` (DNA beads
prefixed `DNA`), and `replicate` (one per frame).

### Coordinates

`position` is a **1-based index into the oligo sequence** naming the anchor of
the cGAS register. It is not a genomic coordinate. `sites.tsv` also carries
`bed_start` / `bed_end` as **0-based half-open** so the table can be
intersected with ChIP output without an implicit conversion. Anything crossing
into genomic space must be lifted onto the project's genome build first; that
is not done here.

### Prepared structures and flexible spans

`prepare_structures.py` writes `<out-dir>/prepared_structures.tsv`, which is
what `--prepared_structures` takes: `structure_id, pdb` plus three optional
columns, `flexible_beads, flexible_seq, n_protein_beads`. Generate it; do not
hand-edit it. The bead indices are positions in the exact file named in `pdb`
and mean nothing for any other file.

They come from the `flexible_auth` column of `structures.tsv` (author
numbering, e.g. `253-260,290-304,364-370`). In `GENESIS_SETUP` those beads are
declared `AICG2p_IDR_local` and `AICG2p_IDR_nonlocal` through
`aa_2_cg.jl --config`, which, in genesis_cg_tool `52b13a3a`:

- drops every Gō native contact involving them, and
- drops the structure-based Gaussian angle (type 21) and dihedral (type 21/41/43)
  terms involving them, keeping the sequence-based flexible local potential
  (angle 22, dihedral 22/52) that every residue has.

Bonds, charges and excluded volume stay, so a basic loop still interacts with
DNA electrostatically; what goes is any preference for the conformation the
input file happens to hold. This is used for loops rebuilt by `rosetta_gaps`
whose spread report calls them undetermined: promoting one model's loops as-is
would make that conformation the native state, and nothing downstream could
penalise it.

After the build, `bin/check_flexible_itp.py` reads `cgas_cg.itp` and fails the
task unless the bead count matches, the selected beads spell the expected
sequence, no native contact touches them, and every angle and dihedral that
touches them is a flexible type. The setting is verified in the output, not
assumed from the input.

`params.pwmcos` together with flexible spans is refused at launch: whether
the PWMcos term honours the IDR selection has not been verified.

### Site identity

`site_id` comes from the sites table, never from filename order. Pose
extraction must be keyed on it. `BUILD_INDEX` fails if any rendered site has no
structure, or any structure matches no site.

---

## Failure semantics

Hard failures (the upstream step did not produce what it claims):
empty input; `dwell_frac` outside [0,1]; a sequence with no matched shuffle
null; all-zero occupancy; zero contact rows for a site; fewer pooled frames
than `min_frames`; a clustering cutoff below the data's noise floor; a
site/pose join that drops a site.

**Not** a failure: zero called sites. That is the null result. It exits 0,
writes a header-only `sites.tsv`, says so on stdout, and the HTML index
explains it.

Flagged, not failed: a single cluster holding every frame. That can be genuine
convergence or a cutoff that absorbed all variation, so it is surfaced in the
summary, on stdout, and on the card.

---

## Running

```bash
# From the project directory on BeeGFS. Never from NFS: no file locking.
sbatch run_pipeline.sh
```

Head-job script: see the project's standard header. Publish `--outdir` to NFS
so the report opens from the laptop.

First run, before trusting anything:

```bash
nextflow lint .
nextflow run main.nf -profile slurm,stub_local -stub-run \
    --occupancy x --null_occupancy x --poses x --contacts x --outdir results
head -20 work/<hash>/.command.run   # expect -p, --ntasks, --cpus-per-task, --mem; no -t
```

### Gate interpreter

The gate scripts (`check_placement.py`, `check_run_health.py`,
`calibrate_thresholds.py`) import numpy, scipy and gemmi. The head job
provisions none of them - `module load nextflow singularity` gives neither pixi
nor a Python environment - so the launcher runs them through
`pixi run python3` by default, which `pixi.toml` pins all three for.

If pixi is not available in your batch environment, pass a container instead:

```bash
--python-cmd "singularity exec -B $PWD -B <publish dir root> \
  oras://docker.io/bradlem9/cgas-python:<tag> python3"
```

Bind the publish directory as well as the project directory: the gates read the
published outputs, and Singularity binds only the current directory by default.

Stage 0 proves the interpreter can import all three before the smoke is
simulated. Without it the failure lands at stage 3, after the smoke has already
cost its full wall time.

### Smoke run only

`scripts/run_gated_campaign.sh --smoke-only` runs the smoke, evaluates all
three gates and the threshold report, then stops. Re-running without the flag,
over the same `--work-dir`, resumes: the smoke's replicates become the
campaign's first replicates rather than throwaway work, so do not clear the
work directory or `.nextflow/` in between.

Add `--site-reference-structure <prepared cGAS structure>` and the smoke also
reports the per-site contact breakdown, pooled across replicates, with the
per-replicate tables kept under `<outdir>/site_occupancy/`.

### Contact by binding site (optional)

Occupancy is one number per frame and says nothing about *where* on cGAS the
DNA sits. `SITE_OCCUPANCY` runs alongside `EXTRACT_OCCUPANCY` on the same
trajectory and bead map and reports two things per replicate:

* how much of each binding site is bound, as the fraction of that site's
  published key residues with a bead in contact;
* how contact is partitioned - the share of contacting protein beads in a
  site's key residues, in an annotated structural element, and outside
  everything. Judge on-surface by the **element** row: the key residues are a
  sparse marker set, so they read low even for a native complex.

The definitions live in `docs/cgas_sites.tsv`, one row per site or structural
element with its provenance, in human UniProt Q8N884 numbering. Edit that file
rather than any script to change what counts as a site.

It is **off by default**. Both parameters must be set:

```bash
--site_table docs/cgas_sites.tsv \
--site_reference_structure <the prepared cGAS structure the beads were built from>
```

The structure is needed because the bead map from `GENESIS_SETUP` carries no
author numbering - `merge_cg_system.py` never sees it - so residue numbers are
recovered at analysis time. Adding them upstream would change `GENESIS_SETUP`'s
inputs, and under `cache 'deep'` that rehashes and re-runs every setup task,
so enabling this on a campaign already in flight costs nothing upstream.

That mapping is validated by residue COUNT only, because the bead map has no
residue names; the output says so on every run. A structure with the right
number of residues and the wrong sequence would map silently, so point it at
the structure the run actually used.

`extract_occupancy.py` is untouched by this feature, so no number a run has
already produced can move.

### First real run: simulations only

A full run needs `--rmsd_cutoff`, which is chosen from real poses.
`--simulate_only` runs the arm matrix - oligos and their shuffles - through
`GENESIS_SETUP`, `GENESIS_CG_RUN` and `EXTRACT_OCCUPANCY`, assembles the null
per arm, and stops.

Published under `--outdir`:

| path | what |
| - | - |
| `genesis_setup/` | per (oligo, arm) topology, bead map and `_setup.log` (which records the flexible spans and the `check_flexible_itp` verdict) |
| `genesis_cg_run/` | trajectories, GENESIS logs and `_placement.tsv` (seed, orientation, realised start gap), one of each per replicate |
| `extract_occupancy/` | per-replicate occupancy, contacts, orientation |
| `site_occupancy/` | per-replicate contact broken down by cGAS binding site, when `--site_reference_structure` is set (see below) |
| `occupancy/occupancy_<arm>.tsv` | one long-format table per arm: `sequence_id, replicate, position, dwell_frac` |
| `occupancy/contacts_all.tsv` | contacts pooled across arms, arm kept as a column (oligos only) |
| `build_null_panel/` | per-oligo shuffle sheet and the shuffled FASTAs |
| `assemble_null/null_occupancy_<arm>.tsv` | the matched null for that arm |

`genesis_cg_run/` and `extract_occupancy/` hold shuffle runs too, as
`<sequence_id>__sh<k>_*`. Trajectories are published for every run, so their
volume on NFS scales with the full run count above.

Later, run the same command **without** `--simulate_only`, with
`--rmsd_cutoff` and `-resume`. Every setup, simulation and
extraction task is reused from the work directory; only site calling, poses,
clustering and the report run. This needs the same work directory and
unchanged inputs: change a parameter that a simulation task reads and that
task reruns.

### DNA shape: what the sequence alone predicts

`scripts/run_dna_shape.sh` reports the intrinsic curvature and bendability of
each oligo from 3SPN.2C, with no simulation and no protein. It characterises
H0 - that a positional preference is explained by sequence-dependent mechanics
rather than base readout - and predicts no binding.

```bash
bash scripts/run_dna_shape.sh \
    --fasta-dir data/panel_fasta \
    --publish-dir /path/on/nfs \
    --setup-dir /path/on/nfs/<run>/genesis_setup      # optional: reuse builds
```

Both scripts take `--clean`; see *Stale outputs from a previous run*.

Each oligo is built once with `build_dna.jl -C -t 1` (~26 s, ~0.8 GB).
Anything already built by `GENESIS_SETUP` is reused rather than rebuilt. A
full panel is ~9 minutes, past what a login node should carry, so the script
refuses more than `--max-login-builds` (3) outside Slurm; submit it with
`sbatch` using the standard header for a whole panel.
Each oligo is built once with `build_dna.jl -C -t 1`. Measured on a 60-mer:
**25.9 s wall, 841 MB peak, 95-98% of one core** per oligo, then 0.5 s and
39 MB to analyse 20 of them. Anything already built by `GENESIS_SETUP` is
reused rather than rebuilt.

A full panel is therefore about 9 minutes of sequential building, past what a
login node should carry, so the script refuses more than
`--max-login-builds` (3) outside Slurm. Submit the whole panel instead:

```bash
sbatch scripts/submit_dna_shape.sh --fasta-dir ... --publish-dir ...
```

`scripts/submit_dna_shape.sh` requests **1 task, 1 CPU, 2 GB, partition
`defq`, and no time limit**, and pins `JULIA_NUM_THREADS`,
`OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS` to 1 so nothing oversubscribes
the single allocated core. Its header comments record where each number came
from. On another cluster, change the partition and `--mail-user`, and check
that the partition's `DefaultTime` covers the run - see *Running this on a
different cluster*.

Outputs land in `<publish-dir>/dna_shape/`:

| File | What it holds |
| - | - |
| `dna_shape_index.html` | the gallery: every oligo, sortable, open this first |
| `dna_shape_summary.tsv` | one row per oligo |
| `dna_shape_per_bp.tsv` | one row per base pair |
| `oligos/<id>_shape.html` | rotatable 3D model, coloured by curvature or bendability |
| `oligos/<id>_shape.pdb` | the model, with both values in the B-factor column |

Two curvature numbers per oligo, because they can disagree: **net bend** is
the direction change from one end to the other, so it measures how *coherent*
the bending is, while **total bend** adds up every per-base-pair bend
regardless of direction. A high total with a low net is a wavy oligo that ends
up straight. On test sequences, A-tracts phased at ~10.5 bp gave a net bend of
58.6 deg against 11.5 deg for the same bases shuffled, while their totals were
975 and 1017.

Bendability is the DS-DP-DS angle force constant from the topology; lower is
floppier. The summary also counts A-tracts (runs of A.T base pairs with no TpA
step) and scores how well they are phased with the helical repeat, which is
the mechanism most likely to make an oligo intrinsically curved.

Per-base-pair bend is unbiased but grainy: a `.gro` stores 0.01 A coordinates,
which costs +/-0.23 deg per base pair, so small differences between
neighbouring base pairs are not meaningful. The whole-oligo numbers average
this out.

The 3D pages carry their own copy of `assets/3Dmol-3.0.0.min.js`, so they open
from a mounted share with no network. The script checks its SHA-256 before
using it.

### Stale outputs from a previous run

Several setup steps name their outputs after their inputs - one file per
structure, per sequence, per motif, per oligo. When the input list changes,
the files for the dropped entries stay behind. Nothing overwrites them and
nothing reads them, but they are indistinguishable from current output: on
2026-12-15 two `.wt.cif` files from an older samplesheet read as two extra
structures being prepared, which cost real debugging time.

So these steps **refuse to run** when their output directory holds files the
current run does not name, and list them:

| Step | Outputs checked |
| - | - |
| `bin/prepare_structures.py` | `structures/*.wt.cif` |
| `bin/prepare_sequences.py` | `<out-fasta-dir>/*.fa` |
| `bin/convert_motifs.py` | `<outdir>/*.pfm` |
| `bin/dna_shape.py` | `oligos/*_shape.pdb`, `oligos/*_shape.html` |
| `rosetta_gaps/bin/make_inputs.py` | each work directory's Rosetta stage output |

Pass `--clean` to remove them, or remove them yourself - the error message
gives the exact `rm` command. Re-running the **same** inputs never needs
`--clean`, because those files are overwritten anyway, and a file the step
does not itself write (a note you left in the directory) is never touched.

### Choosing the replicate count

Run one oligo in one arm with more replicates than you expect to need
(`--simulate_only --cg_replicates 50 --null_shuffles 20`), then profile it:

```bash
python3 bin/replicate_pilot.py \
    --occupancy <outdir>/occupancy/occupancy_baseline.tsv \
    --null-occupancy <outdir>/assemble_null/null_occupancy_baseline.tsv \
    --grid 5,10,20,30,40,50 --seed 1 --out-dir <dir>
```

`replicate_pilot_by_R.tsv` gives, per replicate count R: the observed
standard error per position, the share of the null's spread that is
replicate noise rather than real differences between shuffles, the threshold
and its spread over subsamples, and how well calls at R agree with calls at
the full count. `replicate_pilot_variance.tsv` gives the variance components
and the R at which the noise share falls to 10% and 5% (reference marks, not
a recommendation). The script's `--help` states its limits; the main one is
that call agreement is optimistic as R approaches the count that ran.

### Running this on a different cluster

Every Slurm setting here is tuned for one site. Check all of these before the
first submission, because the usual symptom of a wrong one is a job that
queues forever or is killed, not an error that names the cause.

- **Wall time.** This pipeline sets **no** time limit anywhere, by project
  rule: no `time` directive in any process, label or profile, and no `-t` in
  any submission. That works only where the partition's `DefaultTime` is long
  enough. Run `scontrol show partition <name>` and read `DefaultTime` and
  `MaxTime`. If `DefaultTime` is short, your jobs will be killed partway
  through with no error from the tool, and you must add a `time` directive to
  the `slurm` profile — a deliberate departure from this project's rule, so
  record it.
- **Partition.** `queue = 'defq'` in the `slurm` profile, and
  `--partition=defq` in the head-job script. Replace both with a partition
  that exists on your cluster; `sinfo -s` lists them.
- **CPU and memory requests.** Each process sets its own `cpus` and `memory`,
  sized for the tool rather than copied across the pipeline. They are not
  calibrated against your nodes. If a request exceeds what a node offers, the
  job is never scheduled rather than rejected. Compare against
  `sinfo -o '%P %c %m'`, then size from a real run with
  `bin/summarize_resources.py` against the trace.
- **Mail user.** The head-job script sends mail to a hard-coded address.
  Change `--mail-user` to your own, or delete it along with `--mail-type`.
- **Submission throughput.** The `slurm` profile sets `queueSize 500` and
  `submitRateLimit '50/1min'`. Check your site's `MaxSubmitJobs` with
  `sacctmgr show assoc where user=$USER format=user,maxsubmitjobs` and lower
  them if it is smaller, or submissions will start failing mid-run.
- **Storage.** The launch directory, `workDir` and the Singularity cache must
  be on a filesystem **with** file locking. Here that means BeeGFS and never
  NFS. Publish final outputs to shared storage with `mode: 'copy'`; symlinks
  into a scratch filesystem are dead from anywhere else.
- **Container runtime.** `singularity`, loaded with `module load singularity`.
  There is no `apptainer` alias here. If your site ships Apptainer under its
  own name, change the `beforeScript` and the `singularity` scope.
## Containers

Every process runs in a published image looked up by name from
`docs/containers.tsv`; no process holds an address. Pulling needs nothing but
Singularity — no Seqera account and no token.

| name | image | used by |
| - | - | - |
| `cgas-python` | `oras://docker.io/bradlem9/cgas-python:5461eff619c9109f` | the nine processes that run Python |
| `genesis-cg` | `oras://docker.io/bradlem9/genesis-cg:27b4bd21cdc49d47` | `GENESIS_SETUP`, `GENESIS_CG_RUN` |

The `genesis-cg` image above predates the recipe change that added `python3`,
which `GENESIS_SETUP` needs; until it is rebuilt and recorded, a containerised
`GENESIS_SETUP` fails at the merge step. This table is updated from
`docs/containers.tsv` after each build.

**Local installs are off unless set.** `julia_exe` (with `genesis_cg_tool`)
runs `GENESIS_SETUP` locally; `genesis_bin` runs `GENESIS_CG_RUN` locally. With
neither set, both use `genesis-cg`. `julia_depot`, `julia_project` or
`genesis_cg_tool` without `julia_exe` is refused, not ignored. The Python
processes have no local mode. The old `container_python` / `container_genesis`
params are refused if set.

One third-party image is used directly rather than built here:
`docker://rosettacommons/rosetta:serial`, by the gap-closing step in
`rosetta_gaps/`. Its tag is mutable; see `docs/containers.md`.

## Environment

Python and Bioconda software come from pixi. `pixi.lock` is committed and
covers `linux-64` and `osx-arm64`, so the same lock serves the cluster and the
laptop.

```bash
pixi install                 # build the environment from the lock
pixi run test                # the suite below
pixi run check-mdanalysis    # the one import the suite cannot reach
```

`nextflow`, `julia`, GENESIS and Rosetta are **not** in it: those come from
`module load` or a container on the cluster.

Changing `pixi.toml` means regenerating `pixi.lock` with `pixi lock` and
committing both together. `tests/check_environment.py` fails the suite if the
manifest and the code's imports drift apart, which is the failure that
otherwise only shows up for the next person to build the environment.

## Tests

```bash
pixi run test            # or: bash tests/run_tests.sh, inside the environment
```

Generates synthetic fixtures, then runs the full downstream chain on them:
site calling against a shuffle null, gromos pose clustering, figures and the
interactive report. Two sites are planted in `SEQ_A` and `SEQ_B` is left as
background, so both the positive and the null path are exercised.

This exercises the `bin/` scripts directly. It is **not** a test of Nextflow,
Slurm or Singularity. Synthetic data calibrates the method, never the biology.

`tests/examples/` holds hand-written exemplars of the expected input shapes -
an oligo FASTA, the lineage metadata TSV, a minimal-MEME motif file and an
IUPAC consensus list. Those are tracked; generated fixtures are not.

---

## Building the panel

The usual entry point. Your FASTA carries its own coordinates, so no lookup
against another project is needed.

```bash
python3 bin/build_panel.py \
    --fasta   my_oligos.fasta \
    --mutants mutants.tsv \
    --out-fasta oligos.fasta --out-metadata metadata.tsv --out-summary panel.json
```

`--mutants` is optional; without it no mutant is generated and the panel is
the FASTA alone.

Then validate it and write the two sheets the pipeline reads:

```bash
python3 bin/prepare_sequences.py \
    --fasta oligos.fasta --metadata metadata.tsv \
    --out-samplesheet sequences.tsv --out-lineages lineages.tsv \
    --out-summary sequences.json \
    --out-oligos oligos.tsv --out-fasta-dir oligo_fasta
```

- `--panel` takes **`metadata.tsv`** (keyed on `sequence_id`), not
  `panel.json`, which is `build_panel.py`'s run summary.
- `--oligos` takes **`oligos.tsv`**: `sequence_id, lineage_id, fasta`, one
  FASTA file per oligo. It must be one per file: genesis_cg_tool's
  `build_dna.jl` concatenates every record in the file it reads, so a
  multi-record FASTA silently becomes one duplex of all oligos end to end.
  `main.nf` refuses, at launch, a file with more than one record, a blank
  line, or anything but uppercase ACGT.

### FASTA header

The oligo name is the first token; the rest is annotation.

```
>rank1 chr1:130352560-130352639 summit=130352599 track=HSV-1 Infected THP1 Cells (Cytosolic Fraction - 1 HPI)
```

| field | meaning |
| - | - |
| `rank1` | the oligo name used everywhere downstream |
| `chr1:130352560-130352639` | locus, **0-based half-open**, + strand |
| `summit=` | optional, genomic coordinate |
| `track=` | optional free text, runs to end of line |

`end - start` must equal the sequence length, and that is asserted per record.
All sequences are taken to be + strand, so no reverse-complement handling
exists anywhere in the pipeline. Contigs must be UCSC-style: a RefSeq
(`NC_060925.1`) or GenBank (`CP068277.2`) name is rejected, because it would
fail to join the T2T BAMs later.

`lineage=`, `role=` and `mutation=` are also honoured as header keys, so a
control or a pre-grouped lineage can be declared in the FASTA without a
separate table. Any other `key=value` is kept verbatim in `notes`.

`build_panel.py` holds the only FASTA-header parser in the repository. Do not
add a second one: two parsers disagree eventually, and the disagreement
surfaces as a coordinate that is wrong rather than as an error.

### Mutant table

Three columns. One row per mutant.

| column | meaning |
| - | - |
| `name` | label for the mutant in results |
| `oligo` | name of the parent sequence it derives from |
| `mutation` | `30T>G`, or several separated by `;`: `30T>G;50A>C` |

**Mutation positions are 1-based into the oligo**, because "the 30th base
pair" is an ordinal, while locus coordinates are 0-based half-open. Two
conventions in one panel is where off-by-one errors breed, so every
mutation's reference base is checked against the parent. If `30T>G` names a
position that is not `T`, the run fails and reports whether the 0-based
reading would have matched:

```
ERROR: bad1: 30T>A says the reference base at position 30 of rank1 is 'T',
but it is 'A'. Position 30 is 'A', but 31 is 'T': this looks like a 0-based
position in a 1-based field.
```

Also fatal: an unknown parent, a position past the end of the parent, the
same position mutated twice (the result would depend on order), a mutation
changing a base to itself, and a mutant name colliding with a parent.

Mutants carry no coordinates of their own. They take `lineage_id` = the
parent and inherit its locus, which is the only correct placement for a
sequence that no longer matches the genome. The genomic position of every
change is still recorded in the summary JSON for audit.
