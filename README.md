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
| `BUILD_NULL_PANEL` | **stub only** |
| Figure 4 (fold geometry) | not implemented - needs bend-angle output from the CG tier |
| Figure 6 (ChIP overlay) | not implemented - needs the ChIP dataset |

### Not implemented, and why

`CG_FREE_ASSOC` and `BUILD_NULL_PANEL` raise an error if run. Both depend on
open scientific decisions, and neither command will be written from memory:

- **CG engine.** GENESIS (AICG2+ / 3SPN.2C), CafeMol, COFFEE, or an
  IDR-capable model if the full-length construct is used. The truncated and
  full-length constructs cannot share a potential, so they are separate
  experiments with separate nulls.
- **Shuffle method.** Mononucleotide vs dinucleotide-preserving, and which
  algorithm. The sequence-preference test is only interpretable if this is
  chosen deliberately: a preference that survives a dinucleotide-preserving
  shuffle is evidence of base readout; one that does not is mechanics.

The shuffle method **has** since been decided: mononucleotide, recorded with
its rationale and its limitation in the header of
`modules/local/build_null_panel/main.nf`. The process itself is still
unwritten.

`BUILD_NULL_PANEL` is reachable as an optional secondary workflow rather than
sitting as a module nothing includes:

```bash
nextflow run main.nf -entry BUILD_NULL -profile slurm \
    --null_panel_sheet <sheet.tsv> --outdir <dir>   # sequence_id, fasta
```

It refuses until the process is written, and `-stub-run` of that entry works,
so the wiring is exercised meanwhile. The default run is unaffected and still
requires `--null_occupancy`. Nothing feeds the result into `CALL_SITES` yet:
how the null joins the occupancy comparison is a scientific decision, and
wiring it now would settle that by accident.

Until then, supply `--occupancy` and `--null_occupancy` directly.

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

### First real run: simulations only

A full run needs `--null_occupancy` and `--rmsd_cutoff`, and both come from
simulations: the null is the occupancy of shuffled oligos, and the cutoff is
chosen from real poses. `--simulate_only` runs the arm matrix through
`GENESIS_SETUP`, `GENESIS_CG_RUN` and `EXTRACT_OCCUPANCY` and stops, needing
neither.

Published under `--outdir`:

| path | what |
| - | - |
| `genesis_setup/` | per (oligo, arm) topology, bead map and `_setup.log` (which records the flexible spans and the `check_flexible_itp` verdict) |
| `genesis_cg_run/` | trajectories and GENESIS logs, one per replicate |
| `extract_occupancy/` | per-replicate occupancy, contacts, orientation |
| `occupancy/occupancy_<arm>.tsv` | one long-format table per arm: `sequence_id, replicate, position, dwell_frac` |
| `occupancy/contacts_all.tsv` | contacts pooled across arms, arm kept as a column |

Later, run the same command **without** `--simulate_only`, with
`--null_occupancy`, `--rmsd_cutoff` and `-resume`. Every setup, simulation and
extraction task is reused from the work directory; only site calling, poses,
clustering and the report run. This needs the same work directory and
unchanged inputs: change a parameter that a simulation task reads and that
task reruns.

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
