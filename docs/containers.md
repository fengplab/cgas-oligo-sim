# Containers

Every image this pipeline uses is a Singularity image published as a public
ORAS artifact. Processes never hold an image address: `docs/containers.tsv` is
the single source of truth, read once at launch into `params.containers`
(`nextflow.config`), and a process names its image by key.

## Published images

From `docs/containers.tsv`; updated after each build.

| name | image | built (UTC) |
| - | - | - |
| `cgas-python` | `oras://docker.io/bradlem9/cgas-python:5461eff619c9109f` | 2026-12-10T19:52:34Z |
| `genesis-cg` | `oras://docker.io/bradlem9/genesis-cg:27b4bd21cdc49d47` | 2026-11-30T19:43:06Z — predates the `python3` fix; rebuild |

Every process names its image by key. `required_containers` in `main.nf` holds
`cgas-python` always and `genesis-cg` whenever a GENESIS step is not set to a
local install; the check there stops the run before any task starts if a name
is missing, because a missing name would leave `container` null and run the
task outside Singularity with no error.

## Recipes

| recipe | contents | pins |
| - | - | - |
| `.singularity/recipes/cgas-python.def` | the `pixi.lock` Python environment: python 3.13.18, numpy, pandas, scipy, matplotlib-base, gemmi, biopython, MDAnalysis, pytest | `pixi.toml` and `pixi.lock` at a commit SHA, each checked by SHA-256 |
| `.singularity/recipes/genesis-cg.def` | GENESIS `atdyn` and the 43 analysis tools, built without MPI at `-march=x86-64-v3`; `genesis_cg_tool`; Julia 1.10.14 with ArgParse 1.2.0 | GENESIS and `genesis_cg_tool` at commit SHAs, asserted after checkout; Julia verified against its own published checksum file; ArgParse pinned to an exact version |

`genesis-cg` is deliberately **not** project-specific: it holds the engine and
the model-building tool, no project data and no project scripts. `cgdyn` and
`spdyn` are absent, because GENESIS's own `configure.ac` sets
`enable_cgdyn=no` whenever `enable_mpi=no`. For `cgdyn`, build a second image
with MPI.

## Third-party images

Not built here and not in `docs/containers.tsv`; referenced directly where they
are used.

| image | used by | note |
| - | - | - |
| `docker://rosettacommons/rosetta:serial` | `rosetta_gaps/submit_*.sbatch`, `rosetta_gaps/bin/probe_container.sh` | **mutable tag.** A rebuild upstream changes what runs without changing anything here — a deliberate, recorded departure from pinning. To pin, resolve the digest once and use `docker://rosettacommons/rosetta@sha256:<digest>`. |

Singularity pulls a registry reference into its cache on first use, so warm it
once with `singularity pull` before submitting an array; otherwise every task
fetches the same image at the same time and races on one cache entry. The cache
belongs inside the project on BeeGFS, which is what
`SINGULARITY_CACHEDIR="$PWD/.singularity/cache"` sets.

**Recipes have a size limit.** Wave refuses a container file over 10000 bytes,
and a 9533-byte `genesis-cg.def` was rejected — 9533 base64-encodes to 12712,
so the limit is very likely applied to the encoded payload, putting the raw
budget near 7500 bytes. Long explanation goes in a companion `.md` beside the
recipe (see `.singularity/recipes/genesis-cg.md`), never into the `.def`.
`tests/test_recipe_size.py` fails below that margin, so this is caught in the
suite rather than after a build round-trip.

Recipes build unprivileged, so they are single-stage and copy no local files:
`pixi.toml` and `pixi.lock` are downloaded from this repository at a pinned
commit and verified against checksums written into the recipe, which means the
image can only be built from that exact lock file.

## For maintainers

Builds happen on a separate platform with the `wave` CLI; the pipeline and its
external users need no Seqera account and no token.

```bash
bash scripts/build_containers.sh --list     # recipes
bash scripts/build_containers.sh --check    # what is out of date
bash scripts/build_containers.sh cgas-python
```

`--check` reports `UP TO DATE`, `REBUILD`, `NOT BUILT` or `STALE PIN` and exits
non-zero if anything is out of date. `STALE PIN` means a recipe pins a
`pixi.toml`/`pixi.lock` that no longer match the repository; builds are refused
until the commit and both checksums are updated. `tests/test_build_containers.py`
fails on the same condition, so a stale pin cannot be committed quietly.

Rebuild after any change to a recipe — including a comment-only edit, which
changes its SHA-256 — or to a file a recipe pins. Then commit the updated
`docs/containers.tsv`; processes pick the new address up on the next run with no
module edits, and under `-resume` only the tasks using that image rerun.

Stub runs use `--containers_tsv tests/data/containers.tsv`, a fixture of
placeholder addresses, so they never depend on a published image.
