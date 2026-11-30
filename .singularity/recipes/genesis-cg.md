# genesis-cg: why the recipe is the way it is

Companion to `genesis-cg.def`. The recipe itself has to stay under a size limit
(below), so the reasoning lives here.

## Size limit on the recipe

Wave refuses a container file over **10000 bytes**:

```
Wave invalid response: [400] {"message":"Container file size exceeds the
maximum allowed size of 10000 bytes"}
```

A 9533-byte version of `genesis-cg.def` was refused, and 9533 base64-encodes to
12712 bytes. So the limit is very likely applied to the **encoded** payload
rather than the file on disk, which puts the raw budget at about **7500 bytes**.
That is inferred from the one observation, not read out of Wave's source.

`tests/test_recipe_size.py` fails below that, so the next recipe to grow is
caught in the test suite rather than after a build round-trip.

## Contents, all pinned

| component | version |
| - | - |
| GENESIS `atdyn` + 43 analysis tools | commit `7c7425ce` (v2.2 line) |
| `genesis_cg_tool` | commit `52b13a3a` |
| Julia | 1.10.14 (LTS) |
| ArgParse.jl | 1.2.0 |

`cgdyn` and `spdyn` are **absent**. GENESIS's `configure.ac` sets
`enable_cgdyn=no` whenever `enable_mpi=no`, and `--disable-mpi` is kept because
the workload is tens of thousands of independent short trajectories — one per
Slurm task, fanned out by Nextflow. There is nothing for MPI to do inside one
trajectory at that size. `atdyn` is the engine the CG work needs anyway:
multi-basin is `atdyn`-only and the CG objects live in it. For `cgdyn`, build a
second image with MPI.

## Three traps the recipe asserts around

**A build that succeeds with `atdyn` missing.** `--enable-mixed`,
`--enable-single` and `--enable-gpu` each set `enable_atdyn=no` in
`configure.ac` — and the CGDYN `INSTALL` documents `--enable-mixed`. The recipe
builds default double precision and then greps the generated `src/Makefile` for
`ATDYN_DIR = atdyn` before spending the compile.

**`--without-lapack` is unusable.** It configures cleanly and fails at link on
`ddot_`, `dgesv_` and friends from `at_rpath_mep.f90` and `at_vibration.f90`,
which compile regardless of the LAPACK setting. OpenBLAS satisfies BLAS and
LAPACK together.

**`autoconf` alone is not enough.** `src/Makefile.in` is not committed, so
`autoreconf -i` — and therefore automake — is required.

## The analysis tree does not build in parallel

`make -j"$(nproc)"` fails in `src/analysis/converter/remd_convert`: it compiles
`rc_control.f90` twice concurrently and the two processes collide renaming the
module file.

```
f951: Fatal Error: Cannot rename module file 'rc_control_mod.mod0' to
      'rc_control_mod.mod': No such file or directory
```

The next file then fails with `Cannot open module file 'rc_control_mod.mod'`.
It is a race, so it fires only sometimes — which is the reason not to leave it
to chance in an image that gets rebuilt rarely. `src/lib` and `src/atdyn`
parallelise cleanly, so the recipe uses `-j` for those and builds the analysis
tree serially.

Note for anyone debugging a repeat: once a parallel run has failed this way, a
serial retry **also** fails, because the stale `rc_control.o` makes `make`
think the file is up to date while the `.mod` it should have produced is
missing. Remove the objects in that directory before retrying.

## Deliberate differences from the module-based cluster build

**No `-rpath` flags.** The cluster build needs them because libgfortran and
libopenblas live under `/cm/shared`. In the image both are in the default
search path — confirmed with `ldd`, which resolves all eight libraries from
`/lib/x86_64-linux-gnu`.

**gfortran 13.3, not gcc 15.2.0.** Matching 15.2.0 mattered for libgfortran ABI
agreement with the cluster's OpenBLAS *module*; inside the image both come from
the same distro, so the reason is gone. 13.3 is also the toolchain the build was
exercised on. `-O3 -ffast-math` is GENESIS's default and permits
reassociation, so no two builds are bit-identical regardless of compiler: "same
seed, same result" holds for one image, which is why downstream should pin the
image.

**`-march=x86-64-v3`, never `native`.** The image is built on one machine and
run on another; a native build dies with an illegal instruction on an older
host. v3 (AVX2/FMA, Haswell and later) covers the Cascade Lake nodes this was
sized for while keeping the image portable.

## The baked Julia depot is read-only, and that matters

`/opt/julia-depot` is inside the image, so it cannot be written at run time.
Julia writes a precompilation cache to the **first** depot on
`JULIA_DEPOT_PATH` and reads from the rest, so any cache miss against a
read-only depot is fatal:

```
ERROR: LoadError: IOError: open("/opt/julia-depot/compiled/v1.10/ArgParse/
  apuSZ_gFADj.ji.pidfile", 194, 292): read-only file system (EROFS)
```

Observed on the published image with
`julia /opt/genesis_cg_tool/src/aa_2_cg.jl -h`. The cache is built in `%post`,
so in principle it should hit — but *why* it missed is not established, and a
recipe should not depend on it hitting. Two changes, belt and braces:

- `%environment` prepends a writable scratch
  (`/tmp/julia-depot-$(id -u):/opt/julia-depot`) unless the caller sets
  `JULIA_DEPOT_PATH`, so interactive use works out of the box.
- `GENESIS_SETUP` prepends `$PWD/.julia-depot`, the task's own work directory:
  writable, private to the task, and discarded with the task. It appends the
  inherited value rather than replacing it, so in the container the result is
  `$PWD/.julia-depot:/opt/julia-depot` and with a local julia and no
  `params.julia_depot` it is `$PWD/.julia-depot:`, whose trailing colon is
  Julia's own notation for "then the default depots".

The cost of a miss is then a few seconds of recompilation per task instead of a
dead task.

## `%test` is not run by Wave

`singularity build` executes `%test` at the end of a build. The Wave build
service does not, so that section is documentation. It gave false assurance
once already: it contains `julia /opt/genesis_cg_tool/src/aa_2_cg.jl --help`,
which is exactly the command that later failed with the EROFS error above. Run
it by hand against a pulled image — `singularity test <image>.sif` — before
trusting a new build.

## Julia and the CG tool's dependency

The cluster's Julia module is a juliaup launcher whose depot is admin-owned, so
it cannot install anything; the official portable tarball is used instead,
verified against **Julia's own published checksum file** for that version rather
than a constant written into the recipe, so there is no hand-copied hash to go
stale.

`genesis_cg_tool` ships no `Project.toml` or `Manifest.toml`, and its
`opt/dependency.jl` is a bare `Pkg.add("ArgParse")` — which resolves to whatever
is current on the day of the build. The recipe creates a project environment
with the version pinned and bakes the resulting `Manifest.toml` into the image,
so the dependency is fixed for the life of the image.

## What was verified, and where

Run in a cloud session that is itself Ubuntu 24.04 with gfortran 13.3, i.e. the
recipe's own base:

- clone and checkout of `7c7425ce`, HEAD asserted; the commit is dated
  2026-10-21, "Merge branch 'main' of ../genesis-RC into genesis-v2.2"
- `autoreconf -i`, then the recipe's `configure` line: exit 0, with
  `ATDYN_DIR = atdyn`, `ANALYSIS_DIR = analysis`, `CGDYN_DIR`/`SPDYN_DIR` empty
  and `-march=x86-64-v3` in `FCFLAGS`
- staged `make`, then `make install`: 44 binaries in `/opt/genesis/bin`
- `atdyn` is 9,961,320 bytes and prints its usage banner when run
- `ldd` resolves every library from the image's default paths
- ArgParse 1.2.0 confirmed current in the Julia General registry

**Never exercised:** the Julia layer. `julialang-s3.julialang.org` is
unreachable from the cloud session, so the download, the checksum step, the
extraction and the `Pkg.add` have never run. Expect that to be the first thing
to fail. `docker.io` is unreachable too, so the `ubuntu:24.04` tag is unchecked.
