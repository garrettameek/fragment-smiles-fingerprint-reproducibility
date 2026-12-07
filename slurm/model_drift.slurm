#!/bin/bash
#SBATCH --job-name=mhfp_model_drift
#SBATCH --partition=gpu          # beans is in the gpu partition; no --gres=gpu is requested
#SBATCH --nodelist=beans
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4        # the random forests use every core of the job; the result does not depend on the number
#SBATCH --mem=30G                # as run_all.slurm; peak not measured for this step alone
#SBATCH --time=06:00:00          # not measured; all of run_all.sh took about 250 minutes on two cores
#SBATCH --output=model_drift_%j.log  # in the folder sbatch is called from; stderr goes to the same file

# ---------------------------------------------------------------------------
# scripts/08_model_drift.py alone, on beans: the model test of steps 8 and 12 of run_all.sh,
# rerun to add the spread over the folds and the bootstrap intervals to the result files.
#
#   git pull
#   DRY_RUN=1 bash slurm/model_drift.slurm    # the checks below only, on the node you are on
#   sbatch slurm/model_drift.slurm            # from the repository root
#   squeue -u "$USER" -n mhfp_model_drift ; tail -n 20 model_drift_<jobid>.log
#
# The script reads the encoded compounds that steps 8 and 12 of run_all.sh leave in
# build/drift/<release>/ and does not use RDKit. If those folders are missing, run
# run_all.sh (sbatch slurm/run_all.slurm), which encodes the compounds and then runs this
# script itself.
#
# It overwrites results/model_drift_2025.09.3_to_2025.09.4.json and
# results/model_drift_2024.09.2_to_2024.09.3.json. After the run, every value that the
# committed files hold is compared with the new files: the folds and the forests are
# seeded, so the earlier values must come back unchanged. The log says so, or lists the
# keys that differ, and the exit status is 1 if any does.
#
# The environment is build/env_2025.9.3, as in run_all.sh, rebuilt from
# environments/env_2025.9.3.txt.
#
# Before the run, this script checks what it needs and stops with a message if something
# is missing: uv; the script and the environment file; the encoded compounds; network
# access to PyPI from the node; and no uncommitted change to the script, the environment
# files or run_all.sh, so that the output can be tied to one commit. ALLOW_DIRTY=1 skips
# the last check.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"       # where the uv installer puts uv

V=2025.9.3
MAIN=results/model_drift_2025.09.3_to_2025.09.4.json
CONTROL=results/model_drift_2024.09.2_to_2024.09.3.json
MAIN_RANDOM=results/model_drift_random_splits_2025.09.3_to_2025.09.4.json
CONTROL_RANDOM=results/model_drift_random_splits_2024.09.2_to_2024.09.3.json

fail() { echo "ERROR: $*" >&2; exit 2; }

[[ -f run_all.sh && -f scripts/08_model_drift.py ]] \
    || fail "run this from the repository root (sbatch slurm/model_drift.slurm)"
command -v uv >/dev/null \
    || fail "uv is not on PATH. Install: curl -LsSf https://astral.sh/uv/install.sh | sh"
[[ -f "environments/env_$V.txt" ]] || fail "environments/env_$V.txt is missing"
PYTHON=$(sed -n 's/^PYTHON=//p' run_all.sh | head -n 1)
[[ -n "$PYTHON" ]] || fail "could not read the Python version (PYTHON=) from run_all.sh"

for R in 2025.09.3 2025.09.4 2024.09.2 2024.09.3; do
    N=$(find "build/drift/$R" -maxdepth 1 -name '*.json.gz' 2>/dev/null | wc -l)
    [[ "$N" -gt 0 ]] || fail "build/drift/$R holds no encoded compounds; run run_all.sh first (steps 8 and 12)"
    echo "encoded   build/drift/$R: $N targets"
done

for url in https://pypi.org/simple/scikit-learn/ https://files.pythonhosted.org/; do
    curl -sS -o /dev/null -m 30 "$url" \
        || fail "no network access to $url from $(hostname); the environment needs it"
done

if [[ "${ALLOW_DIRTY:-0}" != 1 ]]; then
    DIRTY=$(git status --porcelain --untracked-files=no -- scripts/08_model_drift.py environments run_all.sh)
    [[ -z "$DIRTY" ]] || fail "uncommitted changes (commit them, or set ALLOW_DIRTY=1):"$'\n'"$DIRTY"
fi

echo "commit    $(git rev-parse HEAD)"
echo "host      $(hostname)"
echo "system    $(uname -srm)"
echo "os        $(. /etc/os-release 2>/dev/null && echo "${PRETTY_NAME:-unknown}")"
echo "uv        $(uv --version)"
echo "python    $PYTHON"
echo "cores     ${SLURM_CPUS_PER_TASK:-$(nproc)}"
echo "started   $(date -u +%Y-%m-%dT%H:%M:%SZ)"

if [[ "${DRY_RUN:-0}" == 1 ]]; then
    echo "DRY_RUN=1: the checks passed; nothing was run"
    exit 0
fi

uv venv -q --clear -p "$PYTHON" "build/env_$V"
uv pip install -q --python "build/env_$V/bin/python" --no-deps -r "environments/env_$V.txt"
PY="build/env_$V/bin/python"

run() {
    if [[ -x /usr/bin/time ]]; then /usr/bin/time -v "$@"; else "$@"; fi
}

START=$(date +%s)
echo
echo "MHFP6, MAP4C and MAP4 across 2025.09.4"
run "$PY" scripts/08_model_drift.py build/drift/2025.09.3 build/drift/2025.09.4 "$MAIN"
echo
echo "Morgan control with chirality across 2024.09.3"
run "$PY" scripts/08_model_drift.py build/drift/2024.09.2 build/drift/2024.09.3 "$CONTROL" morgan_chiral
echo
echo "The same two with random splits (the earlier design, kept for Additional file 1)"
run "$PY" scripts/08_model_drift.py build/drift/2025.09.3 build/drift/2025.09.4 "$MAIN_RANDOM" --random-splits
run "$PY" scripts/08_model_drift.py build/drift/2024.09.2 build/drift/2024.09.3 "$CONTROL_RANDOM" --random-splits morgan_chiral

echo
echo "finished  $(date -u +%Y-%m-%dT%H:%M:%SZ), $(( ($(date +%s) - START) / 60 )) minutes"
echo "MD5 of scripts/08_model_drift.py and of the output files:"
md5sum scripts/08_model_drift.py "$MAIN" "$CONTROL" "$MAIN_RANDOM" "$CONTROL_RANDOM"

echo
echo "Comparison with the committed result files:"
STATUS=0
for F in "$MAIN" "$CONTROL" "$MAIN_RANDOM" "$CONTROL_RANDOM"; do
    git show "HEAD:$F" > "build/committed_$(basename "$F")"
    "$PY" - "build/committed_$(basename "$F")" "$F" <<'PYEOF' || STATUS=1
import json
import sys


def differences(old, new, path=""):
    if isinstance(old, dict) and isinstance(new, dict):
        found = []
        for key in old:
            if key not in new:
                found.append(path + "/" + key + " (missing)")
            else:
                found += differences(old[key], new[key], path + "/" + key)
        return found
    return [] if old == new else [f"{path}: {old!r} became {new!r}"]


found = differences(json.load(open(sys.argv[1])), json.load(open(sys.argv[2])))
print(f"{sys.argv[2]}: " + ("unchanged" if not found else f"{len(found)} value(s) differ"))
for line in found[:40]:
    print("   ", line)
sys.exit(1 if found else 0)
PYEOF
done
exit "$STATUS"
