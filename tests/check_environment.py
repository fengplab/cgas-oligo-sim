#!/usr/bin/env python3
"""Fail if pixi.toml and the code's imports have drifted apart.

An environment manifest is only useful while it matches what the code imports.
The two drift silently: a new import works for whoever added it, because their
shell already has the package, and breaks for everyone who builds the
environment from the manifest. This check closes that gap.

Two things changed when the project moved from conda to pixi:

  * pixi.toml is parsed with tomllib, which is in the standard library from
    3.11, so correct parsing costs no new dependency. The previous version
    regex-scraped environment.yml precisely to avoid adding PyYAML.
  * the standard-library list is sys.stdlib_module_names rather than a set
    maintained by hand. The hand-maintained set was already missing gzip and
    importlib, both of which the code imports, and a missing entry here makes
    the check demand a conda package that does not exist.
"""
from __future__ import annotations

import glob
import pathlib
import re
import sys
import tomllib

# Import name -> conda package name, where the two differ.
IMPORT_TO_CONDA = {
    "Bio": "biopython",
    "MDAnalysis": "mdanalysis",
    "matplotlib": "matplotlib-base",
    "yaml": "pyyaml",
    "sklearn": "scikit-learn",
    "PIL": "pillow",
}
# Packages allowed to be present without being imported anywhere.
ALLOWED_UNUSED = {"python"}

# Optional tooling: imported by one file that detects their absence and skips
# itself, so the environment is complete without them. Keyed by the file
# allowed to import them, because "optional" has to be a property of a
# specific guarded import and not a blanket exemption - an unguarded import
# of one of these anywhere else must still be reported.
#
# playwright and pillow drive tests/check_dna_shape_html.py, which renders a
# generated viewer page in a browser. They are deliberately NOT in pixi.toml:
# the cluster environment should not carry a browser, and adding them would
# change pixi.toml's checksum and force a container rebuild for a test-only
# dependency.
OPTIONAL_IMPORTS = {
    "tests/check_dna_shape_html.py": {"playwright", "pillow"},
}

# Every directory whose Python the environment has to support. rosetta_gaps is
# included because its one-off steps run through `pixi run`, so its imports are
# this environment's problem too.
SOURCE_GLOBS = (
    "bin/*.py",
    "tests/*.py",
    "rosetta_gaps/bin/*.py",
    "rosetta_gaps/tests/*.py",
)


def manifest_deps(path: str) -> set[str]:
    """Dependency names from [dependencies] and any [feature.*.dependencies]."""
    with open(path, "rb") as fh:
        doc = tomllib.load(fh)
    names = set(doc.get("dependencies", {}))
    for feature in doc.get("feature", {}).values():
        names |= set(feature.get("dependencies", {}))
    if not names:
        sys.exit(f"FAIL: {path} declares no dependencies. Either the manifest "
                 "is wrong or this check is reading the wrong file; both are "
                 "worse than a drift.")
    return names


def imported(paths: list[str]) -> dict[str, set[str]]:
    # A module that exists as a .py file in this repo is a sibling import, not
    # a package to install. tests/check_dupchain.py imports its fixture builder
    # that way, and without this the check demands a conda package named after
    # a local file.
    local = {pathlib.Path(p).stem for p in paths}
    out: dict[str, set[str]] = {}
    # `from X import` requires the trailing keyword, and `import X` must end
    # the clause. Matching "from" plus one word also matches English, and a
    # docstring reading "from the deposition" was reported as a missing
    # package named "the".
    patterns = (
        re.compile(r"^\s*import\s+([A-Za-z_][A-Za-z0-9_.]*)", re.M),
        re.compile(r"^\s*from\s+([A-Za-z_][A-Za-z0-9_.]*)\s+import\b", re.M),
    )
    for f in paths:
        text = pathlib.Path(f).read_text()
        for pattern in patterns:
            for match in pattern.findall(text):
                top = match.split(".")[0]
                if top in sys.stdlib_module_names or top in local:
                    continue
                name = IMPORT_TO_CONDA.get(top, top)
                if name in OPTIONAL_IMPORTS.get(f, ()):
                    continue
                out.setdefault(name, set()).add(f)
    return out


def main() -> None:
    files = sorted(f for pattern in SOURCE_GLOBS for f in glob.glob(pattern))
    if not files:
        sys.exit("FAIL: no Python files found; run this from the repo root")
    deps = manifest_deps("pixi.toml")
    used = imported(files)

    missing = sorted(set(used) - deps)
    unused = sorted(deps - set(used) - ALLOWED_UNUSED)

    if missing:
        for m in missing:
            where = ", ".join(sorted(used[m])[:3])
            print(f"  imported but absent from pixi.toml: {m}  ({where})")
    if unused:
        print(f"  in pixi.toml but imported nowhere: {', '.join(unused)}")
    if missing or unused:
        sys.exit("FAIL: pixi.toml and the code's imports have drifted. Anyone "
                 "building the environment from the lock would get a "
                 "different result from whoever last ran the tests.")
    print(f"  OK pixi.toml matches {len(used)} third-party import(s) "
          f"across {len(files)} file(s)")


if __name__ == "__main__":
    main()
