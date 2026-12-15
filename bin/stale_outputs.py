#!/usr/bin/env python3
"""Refuse to leave a previous run's outputs beside this run's, or clear them.

A setup step that names its outputs after its inputs - one file per structure,
per sequence, per motif - leaves orphans behind when the input list changes.
Nothing overwrites them, nothing reads them, and they look exactly like
current output. On 2026-12-15 that cost real debugging time: `work/struct`
held cgas_apo_human2.wt.cif and cgas_apo_human3.wt.cif from a sheet that no
longer listed them, and they read as two extra structures being prepared.

The check is deliberately narrower than "the directory is not empty". A file
this run is about to write is not stale - it gets overwritten - so re-running
the same inputs must not demand --clean. Only a file that matches the step's
own naming AND is absent from this run is reported.

What this does NOT protect against: another process writing the same
directory at the same time. These steps are single-run and single-threaded,
so the window does not arise; a step that ever runs concurrently needs a lock
instead of this.
"""
from __future__ import annotations

import sys
from pathlib import Path


def find_orphans(directory: Path, patterns, expected) -> list[Path]:
    """Files matching the step's own naming that this run will not write.

    `patterns` are globs the step itself writes (e.g. "*.wt.cif"), so an
    unrelated file a person parked in the directory is never touched.
    `expected` are the file NAMES this run writes.
    """
    if not directory.is_dir():
        return []
    expected = set(expected)
    found: set[Path] = set()
    for pattern in patterns:
        found |= {p for p in directory.glob(pattern) if p.is_file()}
    return sorted(p for p in found if p.name not in expected)


def handle_orphans(directory, patterns, expected, what: str, clean: bool,
                   consequence: str = "") -> None:
    """Report-and-die, or remove, depending on --clean.

    `consequence` says what a stale file would actually do, because "there are
    extra files here" is not on its own a reason to stop and the person needs
    to judge whether it matters to them.
    """
    directory = Path(directory)
    orphans = find_orphans(directory, patterns, expected)
    if not orphans:
        return
    names = ", ".join(p.name for p in orphans)
    if not clean:
        tail = f" {consequence}" if consequence else ""
        sys.stderr.write(
            f"ERROR: {directory} holds {len(orphans)} {what} from a previous "
            f"run that this one does not name: {names}.{tail} Pass --clean to "
            f"remove them, or remove them yourself:\n"
            f"    rm -f {' '.join(str(p) for p in orphans)}\n")
        sys.exit(1)
    for path in orphans:
        path.unlink()
    print(f"[clean] removed {len(orphans)} stale {what}: {names}")
