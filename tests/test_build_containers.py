"""Tests for scripts/build_containers.sh, using a fake `wave` on PATH.

Each test copies the script into a temporary repository layout with synthetic
recipes, so nothing touches the real docs/containers.tsv or any registry.
"""
import hashlib
import os
import re
import shutil
import stat
import subprocess

import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPT = os.path.join(REPO, "scripts", "build_containers.sh")
BASH = shutil.which("bash")

FAKE_WAVE = """#!/usr/bin/env bash
if [ "${1:-}" = "--version" ]; then echo "wave 1.9.0-fake"; exit 0; fi
printf '%s\\n' "$*" >> "$FAKE_WAVE_CALLS"
if [ "${FAKE_WAVE_EXIT:-0}" != "0" ]; then echo "Container provisioning did not complete successfully" >&2; exit "$FAKE_WAVE_EXIT"; fi
repo=""
while [ "$#" -gt 0 ]; do [ "$1" = "--build-repo" ] && repo="$2"; shift; done
if [ -n "${FAKE_WAVE_OUT:-}" ]; then echo "$FAKE_WAVE_OUT"; else echo "oras://$repo:${FAKE_WAVE_TAG:-tag1}"; fi
"""


def sha(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    (root / "scripts").mkdir(parents=True)
    (root / ".singularity" / "recipes").mkdir(parents=True)
    (root / "docs").mkdir()
    shutil.copy(SCRIPT, root / "scripts" / "build_containers.sh")
    (root / "pixi.toml").write_text("[workspace]\nname = 'x'\n")
    (root / "pixi.lock").write_text("version: 6\n")
    pinned = (
        "Bootstrap: docker\nFrom: x\n%post -c /bin/bash\n"
        + "    PTM_PIXI_TOML_SHA256=" + sha(root / "pixi.toml") + "\n"
        + "    PTM_PIXI_LOCK_SHA256=" + sha(root / "pixi.lock") + "\n"
    )
    (root / ".singularity" / "recipes" / "alpha.def").write_text(pinned)
    (root / ".singularity" / "recipes" / "beta.def").write_text("Bootstrap: docker\nFrom: y\n")
    fakebin = tmp_path / "bin"
    fakebin.mkdir()
    wave = fakebin / "wave"
    wave.write_text(FAKE_WAVE)
    wave.chmod(wave.stat().st_mode | stat.S_IEXEC)
    return root, fakebin, tmp_path / "calls.txt"


def run(repo, *args, token=True, **env_extra):
    root, fakebin, calls = repo
    env = {"PATH": "%s:%s" % (fakebin, os.environ["PATH"]), "FAKE_WAVE_CALLS": str(calls),
           "HOME": str(root)}
    if token:
        env["TOWER_ACCESS_TOKEN"] = "secret-token-value"
    env.update(env_extra)
    p = subprocess.run([BASH, str(root / "scripts" / "build_containers.sh")] + list(args),
                       cwd="/", env=env, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def records(repo):
    path = repo[0] / "docs" / "containers.tsv"
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    assert lines[0] == "name\timage\trecipe_sha256\tbuilt_utc\twave_cli"
    return [dict(zip(lines[0].split("\t"), l.split("\t"))) for l in lines[1:]]


def wave_calls(repo):
    return repo[2].read_text().splitlines() if repo[2].exists() else []


def test_list(repo):
    rc, out = run(repo, "--list")
    assert rc == 0 and out.split() == ["alpha", "beta"]


def test_check_before_any_build(repo):
    rc, out = run(repo, "--check")
    assert rc == 1
    assert "NOT BUILT   alpha" in out and "NOT BUILT   beta" in out


def test_build_selected_only(repo):
    rc, out = run(repo, "alpha", "--namespace", "docker.io/test")
    assert rc == 0, out
    assert wave_calls(repo) == [
        "-f .singularity/recipes/alpha.def --singularity --freeze --build-repo docker.io/test/alpha --await"]
    rec = records(repo)
    assert [r["name"] for r in rec] == ["alpha"]
    assert rec[0]["image"] == "oras://docker.io/test/alpha:tag1"
    assert rec[0]["recipe_sha256"] == sha(repo[0] / ".singularity" / "recipes" / "alpha.def")
    assert rec[0]["wave_cli"] == "wave 1.9.0-fake"
    rc, out = run(repo, "--check")
    assert rc == 1
    assert "UP TO DATE  alpha -> oras://docker.io/test/alpha:tag1" in out
    assert "NOT BUILT   beta" in out
    # log written, token never printed
    logs = list((repo[0] / "logs").glob("build_containers_*.log"))
    assert len(logs) == 1 and "secret-token-value" not in logs[0].read_text()


def test_default_builds_all_and_check_passes(repo):
    rc, out = run(repo)
    assert rc == 0, out
    assert len(wave_calls(repo)) == 2
    assert run(repo, "--check")[0] == 0


def test_changed_recipe_needs_rebuild_and_rebuild_replaces_row(repo):
    assert run(repo, "alpha")[0] == 0
    with open(repo[0] / ".singularity" / "recipes" / "alpha.def", "a") as fh:
        fh.write("%labels\n    changed yes\n")
    rc, out = run(repo, "--check", "alpha")
    assert rc == 1 and "REBUILD     alpha" in out
    assert run(repo, "alpha", FAKE_WAVE_TAG="tag2")[0] == 0
    rec = records(repo)
    assert len(rec) == 1 and rec[0]["image"].endswith(":tag2")
    assert run(repo, "--check", "alpha")[0] == 0


def test_stale_pixi_pin_blocks_build(repo):
    (repo[0] / "pixi.lock").write_text("version: 6\nchanged: true\n")
    rc, out = run(repo, "--check", "alpha")
    assert rc == 1 and "STALE PIN   alpha" in out
    rc, out = run(repo, "alpha")
    assert rc == 1 and "pins outdated pixi files" in out
    assert wave_calls(repo) == [] and records(repo) == []


@pytest.mark.parametrize("args", [["gamma"], ["../alpha"], ["al*"]])
def test_unknown_or_invalid_name(repo, args):
    rc, out = run(repo, *args)
    assert rc == 1 and "ERROR" in out
    assert wave_calls(repo) == []


def test_missing_token(repo):
    rc, out = run(repo, "alpha", token=False)
    assert rc == 1 and "TOWER_ACCESS_TOKEN" in out
    assert wave_calls(repo) == [] and records(repo) == []


def test_wave_failure_not_recorded(repo):
    rc, out = run(repo, "alpha", FAKE_WAVE_EXIT="1")
    assert rc == 1 and "FAILED alpha" in out
    assert records(repo) == []


def test_unexpected_wave_output_not_recorded(repo):
    rc, out = run(repo, "alpha", FAKE_WAVE_OUT="docker.io/test/alpha:tag1")
    assert rc == 1 and "unexpected wave output" in out
    assert records(repo) == []


def test_dry_run_runs_no_wave(repo):
    rc, out = run(repo, "--dry-run", "beta", token=False)
    assert rc == 0
    assert "wave -f .singularity/recipes/beta.def --singularity --freeze --build-repo docker.io/bradlem9/beta --await" in out
    assert wave_calls(repo) == []


def test_real_recipes_pin_current_pixi_files():
    """Every recipe that pins pixi.toml / pixi.lock must pin the committed files."""
    recipes = os.path.join(REPO, ".singularity", "recipes")
    for name in sorted(os.listdir(recipes)):
        if not name.endswith(".def"):
            continue
        text = open(os.path.join(recipes, name)).read()
        for var, fname in (("PTM_PIXI_TOML_SHA256", "pixi.toml"), ("PTM_PIXI_LOCK_SHA256", "pixi.lock")):
            m = re.search(r"^\s*%s=([0-9a-f]{64})\s*$" % var, text, re.M)
            if m:
                assert m.group(1) == sha(os.path.join(REPO, fname)), \
                    "%s: %s does not match %s; update the recipe pins" % (name, var, fname)
