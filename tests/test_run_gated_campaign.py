"""Tests for scripts/run_gated_campaign.sh, using fakes on PATH.

The script's whole job is to refuse to start a multi-day campaign when a gate
fails, and to start it when they pass. That is behaviour no amount of reading
confirms, so each test fakes `nextflow` and the check scripts, runs the real
launcher, and asserts whether the campaign invocation happened.

Nothing here touches Slurm, a container, or a real trajectory: `module` is
faked too, and --profile is set to something inert.
"""
import os
import pathlib
import shutil
import stat
import subprocess
import sys

import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPT = os.path.join(REPO, "scripts", "run_gated_campaign.sh")
BASH = shutil.which("bash")

FAKE_NEXTFLOW = """#!/usr/bin/env bash
printf '%s\\n' "$*" >> "$FAKE_NF_CALLS"
# Publish just enough for the gates to have something to read.
out=""; prev=""
for a in "$@"; do [ "$prev" = "--outdir" ] && out="$a"; prev="$a"; done
mkdir -p "$out/genesis_cg_run" "$out/extract_occupancy" "$out/genesis_setup"
# A one-oligo smoke sets up TWO sequences: the oligo and its shuffle, which
# runs as <sequence_id>__sh<k>. The earlier fake wrote only the observed map,
# which is exactly why it could not catch the launcher refusing every real run
# for finding two.
for seq in seqA seqA__sh1; do
    if [ ! -f "$out/genesis_setup/${seq}_baseline_bead_map.tsv" ]; then
        printf 'bead_index\\trole\\tnt_index\\tstrand\\tcopy\\n0\\tdna\\t1\\t1\\t1\\n' \\
            > "$out/genesis_setup/${seq}_baseline_bead_map.tsv"
    fi
done
exit "${FAKE_NF_EXIT:-0}"
"""

# The launcher invokes these with `python3 bin/<name>.py`, as it must for the
# real ones, so the fakes are Python rather than shell.
FAKE_CHECK = """#!/usr/bin/env python3
import os
import sys

name = os.path.basename(sys.argv[0])
if name.endswith(".py"):
    name = name[:-3]
with open(os.environ["FAKE_CHECK_CALLS"], "a") as fh:
    fh.write(name + " " + " ".join(sys.argv[1:]) + "\\n")
print(name + " ran")
sys.exit(int(os.environ.get("FAKE_" + name + "_EXIT", "0")))
"""

FAKE_MODULE = "#!/usr/bin/env bash\nexit 0\n"


def write_exec(path, body):
    path.write_text(body)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)


@pytest.fixture
def env(tmp_path):
    """A project directory with the launcher, fake tools, and fake samplesheets."""
    root = tmp_path / "proj"
    (root / "scripts").mkdir(parents=True)
    (root / "bin").mkdir()
    (root / "data").mkdir()
    (root / "logs").mkdir()
    shutil.copy(SCRIPT, root / "scripts" / "run_gated_campaign.sh")

    bindir = tmp_path / "fakebin"
    bindir.mkdir()
    write_exec(bindir / "nextflow", FAKE_NEXTFLOW)
    write_exec(bindir / "module", FAKE_MODULE)
    for name in ("check_placement.py", "check_run_health.py",
                 "calibrate_thresholds.py"):
        write_exec(root / "bin" / name, FAKE_CHECK)

    # One oligo in the smoke sheet, and the same row in the campaign sheet.
    header = "sequence_id\tlineage_id\tfasta\n"
    row_a = "seqA\tlinA\t/tmp/a.fa\n"
    row_b = "seqB\tlinB\t/tmp/b.fa\n"
    (root / "data" / "smoke.tsv").write_text(header + row_a)
    (root / "data" / "oligos.tsv").write_text(header + row_a + row_b)
    for name in ("prepared.tsv", "structures.tsv"):
        (root / "data" / name).write_text("x\n")
    # The campaign panel must name only oligos present in --oligos, or the run
    # loses those arms at the join and main.nf fails.
    (root / "data" / "panel.tsv").write_text("sequence_id\nseqA\nseqB\n")

    environ = dict(os.environ)
    environ["PATH"] = f"{bindir}:{environ['PATH']}"
    environ["FAKE_NF_CALLS"] = str(tmp_path / "nf_calls.txt")
    environ["FAKE_CHECK_CALLS"] = str(tmp_path / "check_calls.txt")
    return root, tmp_path, environ


def run(env, extra=None, occupancy=None):
    root, tmp_path, environ = env
    outdir = tmp_path / "out"
    args = [BASH, "scripts/run_gated_campaign.sh",
            "--smoke-oligos", "data/smoke.tsv",
            "--oligos", "data/oligos.tsv",
            "--prepared-structures", "data/prepared.tsv",
            "--panel", "data/panel.tsv",
            "--structures", "data/structures.tsv",
            "--outdir", str(outdir),
            "--work-dir", str(tmp_path / "work"),
            "--profile", "test"]
    # The gate scripts import numpy, scipy and gemmi, and stage 0 proves the
    # interpreter can before the smoke is simulated. There is no pixi on PATH
    # here, so tests name this interpreter unless they are testing stage 0
    # itself.
    if ((not extra or "--python-cmd" not in extra)
            and not (extra and "--dry-run" in extra)):
        args += ["--python-cmd", sys.executable]
    if extra:
        args += extra
    if occupancy is not None:
        # Pre-create the summaries the bound-rate gate reads. The fake
        # nextflow makes the directory; this fills it.
        occ = outdir / "extract_occupancy"
        occ.mkdir(parents=True, exist_ok=True)
        import json
        for i, bound in enumerate(occupancy):
            (occ / f"seqA_baseline_rep{i}_occupancy_summary.json").write_text(
                json.dumps({"sequence_id": "seqA", "arm": "baseline",
                            "replicate": i, "no_binding_events": not bound}))
    return subprocess.run(args, cwd=root, env=environ, capture_output=True,
                          text=True)


def nf_calls(env):
    path = env[2]["FAKE_NF_CALLS"]
    return open(path).read().splitlines() if os.path.exists(path) else []


def test_help_hides_sbatch_directives(env):
    root, _, environ = env
    r = subprocess.run([BASH, "scripts/run_gated_campaign.sh", "--help"],
                       cwd=root, env=environ, capture_output=True, text=True)
    assert r.returncode == 0
    assert "SBATCH" not in r.stdout
    assert "Smoke run, then gates" in r.stdout


def test_happy_path_runs_smoke_then_campaign(env):
    r = run(env, occupancy=[True] * 10 + [False] * 10)   # 50% bound
    assert r.returncode == 0, r.stdout + r.stderr
    calls = nf_calls(env)
    assert len(calls) == 2, f"expected a smoke and a campaign call, got {calls}"
    smoke, campaign = calls
    assert "--cg_replicates 30" in smoke and "data/smoke.tsv" in smoke
    assert "-resume" not in smoke, "the smoke must not resume anything"
    assert "--cg_replicates 100" in campaign and "data/oligos.tsv" in campaign
    assert "-resume" in campaign, "the campaign must resume the smoke's work"
    # Both must share a work directory, or the smoke is wasted.
    def work_dir(call):
        return call.split("-work-dir ")[1].split()[0]
    assert work_dir(smoke) == work_dir(campaign)


@pytest.mark.parametrize("gate", ["check_placement", "check_run_health"])
def test_a_failed_gate_stops_before_the_campaign(env, gate):
    env[2][f"FAKE_{gate}_EXIT"] = "1"
    r = run(env, occupancy=[True] * 10)
    assert r.returncode != 0
    assert len(nf_calls(env)) == 1, \
        f"{gate} failed but the campaign was still launched"


def test_calibration_failure_does_not_stop_the_campaign(env):
    # contact_cutoff and footprint_min enter only the analysis steps, so the
    # campaign is not invalidated by a failed calibration.
    env[2]["FAKE_calibrate_thresholds_EXIT"] = "1"
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    assert len(nf_calls(env)) == 2, "calibration is a report, not a gate"
    assert "WARNING: calibrate_thresholds failed" in r.stdout


def test_low_bound_rate_stops_before_the_campaign(env):
    r = run(env, occupancy=[True] + [False] * 19,        # 5% bound
            extra=["--min-bound-rate", "0.20"])
    assert r.returncode != 0
    assert "below --min-bound-rate" in r.stderr
    assert len(nf_calls(env)) == 1, "an underpowered campaign was launched"


def test_bound_rate_counts_only_observed_replicates(env):
    # Shuffles must not dilute the observed rate: 10 bound observed and 40
    # unbound shuffles is 100%, not 20%.
    root, tmp_path, environ = env
    occ = tmp_path / "out" / "extract_occupancy"
    occ.mkdir(parents=True)
    import json
    for i in range(10):
        (occ / f"seqA_baseline_rep{i}_occupancy_summary.json").write_text(
            json.dumps({"sequence_id": "seqA", "arm": "baseline",
                        "replicate": i, "no_binding_events": False}))
    for i in range(40):
        (occ / f"seqA__sh1_baseline_rep{i}_occupancy_summary.json").write_text(
            json.dumps({"sequence_id": "seqA__sh1", "arm": "baseline",
                        "replicate": i, "no_binding_events": True}))
    r = run(env, extra=["--min-bound-rate", "0.50"])
    assert r.returncode == 0, r.stdout + r.stderr
    assert "bound rate 1.0000 (10 of 10 observed replicates)" in r.stdout


def test_smoke_sheet_with_two_oligos_is_refused(env):
    root, _, _ = env
    (root / "data" / "smoke.tsv").write_text(
        "sequence_id\tlineage_id\tfasta\nseqA\tlinA\t/tmp/a.fa\n"
        "seqB\tlinB\t/tmp/b.fa\n")
    r = run(env)
    assert r.returncode != 0
    assert "exactly ONE oligo" in r.stderr
    assert nf_calls(env) == [], "nothing should run before the sheets check out"


def test_smoke_row_absent_from_campaign_sheet_is_refused(env):
    root, _, _ = env
    (root / "data" / "smoke.tsv").write_text(
        "sequence_id\tlineage_id\tfasta\nseqZ\tlinZ\t/tmp/z.fa\n")
    r = run(env)
    assert r.returncode != 0
    assert "does not appear verbatim" in r.stderr
    assert nf_calls(env) == []


def test_nfs_work_dir_is_refused(env):
    r = run(env, extra=["--work-dir", "/home/bradlem9/isilon/cGAS/work"])
    assert r.returncode != 0
    assert "must be on BeeGFS" in r.stderr
    assert nf_calls(env) == []


def test_simulate_only_is_passed_by_default(env):
    # Without it main.nf requires params.rmsd_cutoff, which has no default
    # because it can only be chosen FROM simulated poses. A real run died 12
    # seconds in for exactly this reason; the fake nextflow cannot catch it,
    # since it validates nothing, so the flag is asserted here instead.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = nf_calls(env)
    assert len(calls) == 2
    for call in calls:
        assert "--simulate_only" in call, f"missing --simulate_only in: {call}"


def test_full_pipeline_drops_simulate_only(env):
    r = run(env, occupancy=[True] * 10, extra=["--full-pipeline"])
    assert r.returncode == 0, r.stdout + r.stderr
    for call in nf_calls(env):
        assert "--simulate_only" not in call
    assert "will require --rmsd_cutoff" in r.stdout


def test_passthrough_reaches_both_invocations(env):
    r = run(env, occupancy=[True] * 10, extra=["--", "--rmsd_cutoff", "3.5"])
    assert r.returncode == 0, r.stdout + r.stderr
    calls = nf_calls(env)
    assert len(calls) == 2
    for call in calls:
        assert "--rmsd_cutoff 3.5" in call


def test_smoke_gets_a_one_oligo_panel(env):
    # ENUMERATE_ARMS enumerates from the panel; handing the campaign's panel to
    # a one-oligo smoke loses the other oligos' arms and kills the run. A real
    # run died this way after BUILD_NULL_PANEL.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    smoke, campaign = nf_calls(env)
    smoke_panel = smoke.split("--panel ")[1].split()[0]
    assert smoke_panel != "data/panel.tsv", \
        "the smoke was handed the campaign's panel"
    body = open(os.path.join(str(env[0]), smoke_panel)).read().split()
    assert body == ["sequence_id", "seqA"], f"smoke panel holds {body}"
    assert campaign.split("--panel ")[1].split()[0] == "data/panel.tsv"


def test_panel_naming_an_absent_oligo_is_refused(env):
    # The mirror of the bug above, for the campaign's own sheets.
    root, _, _ = env
    (root / "data" / "panel.tsv").write_text("sequence_id\nseqA\nseqZ\n")
    r = run(env)
    assert r.returncode != 0
    assert "would lose those arms at the join" in r.stderr
    assert "seqZ" in r.stderr
    assert nf_calls(env) == [], "nothing should run before the sheets check out"


def test_bead_map_discovery_picks_the_observed_oligo(env):
    # The smoke always publishes at least two bead maps - the oligo and its
    # shuffle - so "exactly one map" was never true. A real run finished its
    # whole smoke (75 tasks, 38 CPU hours) and then died here.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = open(env[2]["FAKE_CHECK_CALLS"]).read()
    health = [l for l in calls.splitlines() if l.startswith("check_run_health")]
    assert health, "the health check never ran"
    bead_map = health[0].split("--bead-map ")[1].split()[0]
    assert bead_map.endswith("seqA_baseline_bead_map.tsv"), bead_map
    assert "__sh" not in bead_map, \
        f"the shuffle's bead map was chosen over the observed oligo's: {bead_map}"


def test_an_explicit_bead_map_overrides_discovery(env):
    root, tmp_path, _ = env
    chosen = tmp_path / "mine_bead_map.tsv"
    chosen.write_text("bead_index\trole\tnt_index\tstrand\tcopy\n")
    r = run(env, occupancy=[True] * 10, extra=["--bead-map", str(chosen)])
    assert r.returncode == 0, r.stdout + r.stderr
    calls = open(env[2]["FAKE_CHECK_CALLS"]).read()
    assert f"--bead-map {chosen}" in calls


def test_dry_run_launches_nothing(env):
    r = run(env, extra=["--dry-run"])
    assert r.returncode == 0, r.stdout + r.stderr
    assert nf_calls(env) == []
    assert "stage 1/5" in r.stdout and "starting the campaign" in r.stdout


def test_unknown_argument_is_refused(env):
    r = run(env, extra=["--not-a-flag"])
    assert r.returncode != 0
    assert "unknown argument" in r.stderr


def test_pipeline_parameters_reach_nextflow(env):
    # These four used to be read ONLY by check_run_health and
    # calibrate_thresholds, never by `nextflow run`, so the pipeline silently
    # used nextflow.config's values. They agree at the defaults, which is why
    # nothing looked wrong until one was overridden.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = nf_calls(env)
    assert len(calls) == 2
    for call in calls:
        for flag in ("--cg_nsteps", "--cg_crdout_period", "--contact_cutoff",
                     "--equil_frac", "--footprint_min"):
            assert flag in call, f"missing {flag} in: {call}"


def test_footprint_min_defaults_to_the_calibrated_value(env):
    # nextflow.config still carries footprint_min = 12, and the native 6CT9
    # footprint is 10 bp at 12 A: the occupancy surface reads 0.000 at
    # (12 A, fp=12), so the native complex fails that gate. Running the
    # campaign at 12 would reject native-like binding in every replicate.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    for call in nf_calls(env):
        assert "--footprint_min 10" in call, call


def test_overridden_equil_frac_reaches_the_pipeline(env):
    # The trap this fixes: setting --equil-frac moved only what the GATES
    # measured, while occupancy was still extracted at the config default.
    r = run(env, occupancy=[True] * 10, extra=["--equil-frac", "0.02"])
    assert r.returncode == 0, r.stdout + r.stderr
    for call in nf_calls(env):
        assert "--equil_frac 0.02" in call, call


def test_site_reference_structure_is_forwarded_and_optional(env):
    ref = env[0] / "data" / "ref.pdb"
    ref.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n")
    r = run(env, occupancy=[True] * 10,
            extra=["--site-reference-structure", str(ref)])
    assert r.returncode == 0, r.stdout + r.stderr
    for call in nf_calls(env):
        assert f"--site_reference_structure {ref}" in call, call


def test_site_reference_structure_is_absent_by_default(env):
    # SITE_OCCUPANCY is gated in main.nf; an empty flag would otherwise reach
    # Nextflow as `--site_reference_structure ` and enable the process with no
    # structure. A separate env because nf_calls() accumulates across runs.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    for call in nf_calls(env):
        assert "--site_reference_structure" not in call, call


def test_missing_site_reference_structure_is_refused_before_simulating(env):
    r = run(env, extra=["--site-reference-structure", "/nope/ref.pdb"])
    assert r.returncode != 0
    assert "no such file" in r.stderr
    # Nothing may have been simulated: Nextflow's own checkIfExists would only
    # fail after the smoke had already run.
    assert nf_calls(env) == []


def test_smoke_only_stops_before_the_campaign(env):
    r = run(env, occupancy=[True] * 10, extra=["--smoke-only"])
    assert r.returncode == 0, r.stdout + r.stderr
    calls = nf_calls(env)
    assert len(calls) == 1, f"expected the smoke invocation alone, got {calls}"
    assert "--cg_replicates 30" in calls[0], calls[0]
    assert "stopping before the campaign" in r.stdout
    # The work directory must be kept, or re-running without --smoke-only
    # would re-simulate instead of resuming.
    assert "Do NOT clear" in r.stdout


def test_gate_interpreter_is_checked_before_simulating(env):
    # The real failure this prevents: check_run_health.py died with
    # ModuleNotFoundError at stage 3, AFTER the smoke had simulated for 46
    # minutes and 40 CPU hours, because the head job provisions no Python
    # environment. Two seconds of import check replaces that.
    r = run(env, occupancy=[True] * 10, extra=["--python-cmd", "/bin/false"])
    assert r.returncode != 0
    assert "cannot run" in r.stderr and "numpy" in r.stderr
    assert nf_calls(env) == [], \
        "the smoke must not be simulated when the gates cannot run"


def test_gate_interpreter_defaults_to_pixi(env):
    # pixi.toml pins numpy, scipy and gemmi and is this project's route for
    # standalone steps, so it is the default rather than a bare python3.
    r = run(env, extra=["--dry-run"])
    assert r.returncode == 0, r.stdout + r.stderr
    assert "pixi run python3 -c 'import numpy, scipy, gemmi'" in r.stdout


def test_checks_run_under_the_configured_interpreter(env):
    # Not just the preflight: every gate script has to use it too, or the
    # import check would pass and the checks would still run under the wrong
    # interpreter.
    r = run(env, occupancy=[True] * 10)
    assert r.returncode == 0, r.stdout + r.stderr
    for name in ("check_placement.py", "check_run_health.py"):
        assert f"{sys.executable} bin/{name}" in r.stdout, \
            f"{name} did not run under the configured interpreter"
    # calibrate_thresholds is called directly rather than through run(), so it
    # is never echoed and cannot be checked from stdout. Asserted at the
    # source instead, so a future edit cannot quietly put a bare python3 back.
    body = (pathlib.Path(__file__).resolve().parents[1]
            / "scripts" / "run_gated_campaign.sh").read_text()
    assert "$PY_CMD bin/calibrate_thresholds.py" in body, \
        "calibrate_thresholds is not using the configured interpreter"
    assert "python3 bin/" not in body, \
        "a bare `python3 bin/...` call remains; the head job has no numpy"
