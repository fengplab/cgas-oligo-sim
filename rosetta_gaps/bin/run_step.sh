#!/bin/bash
# Run one gap-closing step and leave a log that says what it did.
#
#     bash rosetta_gaps/bin/run_step.sh <step-name> <command> [args...]
#
# The gap-closing workflow is a one-off step, not a pipeline, so its Python
# stages run on the cluster LOGIN NODE from the project directory on BeeGFS.
# They are single-threaded, hold well under 4 GB and download nothing. The two
# Rosetta stages are the exception and are submitted with sbatch, because
# nstruct 500 of loopmodel is neither single-threaded-for-a-few-minutes nor
# polite on a login node.
#
# Writes <project-dir>/logs/<step>_<YYYYmmdd-HHMMSS>.log with stdout and
# stderr combined, preceded by the inputs, the tool versions and the exact
# command. One file per invocation: a step re-run after a fix does not
# overwrite the evidence of what the first run did.
set -euo pipefail

STEP="${1:?usage: run_step.sh <step-name> <command> [args...]}"
shift
[ "$#" -gt 0 ] || { echo "run_step.sh: no command given" >&2; exit 2; }

case "$PWD" in
    /home/*/isilon/*|/Volumes/*)
        echo "run_step.sh: run from the project directory on BeeGFS, not NFS." >&2
        exit 1 ;;
esac

PROJECT="$PWD"
mkdir -p "$PROJECT/logs"
LOG="$PROJECT/logs/${STEP}_$(date +%Y%m%d-%H%M%S).log"

{
    echo "step:      $STEP"
    echo "started:   $(date -Is)"
    echo "host:      $(hostname)"
    echo "directory: $PROJECT"
    echo "command:   $*"
    echo
    echo "--- tool versions"
    python3 -V
    # Printed per package rather than as a frozen environment dump: these four
    # are what the gap-closing scripts actually import, and a version change in
    # any of them can change coordinates or parsing without any error.
    python3 - <<'PY'
import importlib
for name in ("gemmi", "pandas", "numpy", "Bio"):
    try:
        mod = importlib.import_module(name)
        print(f"{name} {getattr(mod, '__version__', 'unknown')}")
    except Exception as exc:
        print(f"{name} NOT IMPORTABLE: {exc}")
PY
    echo
    echo "--- output"
} > "$LOG"

# Both streams into the log and onto the terminal. set -o pipefail would report
# tee's status, so the command's own status is read out of PIPESTATUS.
set +e
"$@" 2>&1 | tee -a "$LOG"
STATUS=${PIPESTATUS[0]}
set -e

{
    echo
    echo "--- exit status $STATUS"
    echo "finished:  $(date -Is)"
} >> "$LOG"

echo "log: $LOG"
exit "$STATUS"
