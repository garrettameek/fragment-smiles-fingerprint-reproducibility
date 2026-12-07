#!/bin/bash
#SBATCH --job-name=mhfp_tree_sensitivity
#SBATCH --partition=gpu          # beans is in the gpu partition; no --gres=gpu is requested
#SBATCH --nodelist=beans
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4        # the random forests use every core of the job; the result does not depend on the number
#SBATCH --mem=30G                # as model_drift.slurm; peak not measured for this step alone
#SBATCH --time=06:00:00          # not measured
#SBATCH --output=tree_sensitivity_%j.log  # in the folder sbatch is called from; stderr goes to the same file

# ---------------------------------------------------------------------------
# Does the model test depend on the number of trees of the random forest? On beans:
# scripts/08_model_drift.py rerun with 100 and with 500 trees in place of the 200 of the
# article (MHFP6 and MAP4C, scaffold-grouped folds), then scripts/08_tree_sensitivity.py,
# which compares both runs with the committed result of the model test.
# These are the three commands that step 8 of run_all.sh adds for this question, run alone so
# that the whole of run_all.sh need not be repeated.
#
#   git pull
#   DRY_RUN=1 bash slurm/tree_sensitivity.slurm    # the checks below only, on the node you are on
#   sbatch slurm/tree_sensitivity.slurm            # from the repository root
#   squeue -u "$USER" -n mhfp_tree_sensitivity ; tail -n 20 tree_sensitivity_<jobid>.log
#
# The script reads the encoded compounds that step 8 of run_all.sh leaves in
# build/drift/<release>/ and does not use RDKit. If those folders are missing, run
# run_all.sh (sbatch slurm/run_all.slurm) first.
#
# It writes results/model_drift_trees_100_2025.09.3_to_2025.09.4.json,
# results/model_drift_trees_500_2025.09.3_to_2025.09.4.json and
# results/model_drift_trees_summary.json. It does not write the result file of the model
# test itself (results/model_drift_2025.09.3_to_2025.09.4.json), which it only reads.
#
# The environment is build/env_2025.9.3, as in run_all.sh, rebuilt from
# environments/env_2025.9.3.txt.
#
# Before the run, this script checks what it needs and stops with a message if something
# is missing: uv; the scripts and the environment file; the encoded compounds; the result
# file of the model test; network access to PyPI from the node; and no uncommitted change
# to the scripts, the environment files or that result file, so that the output can be
# tied to one commit. ALLOW_DIRTY=1 skips the last check.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"       # where the uv installer puts uv

V=2025.9.3
OLD=build/drift/2025.09.3
NEW=build/drift/2025.09.4
MAIN=results/model_drift_2025.09.3_to_2025.09.4.json
SUMMARY=results/model_drift_trees_summary.json
TREES="100 500"
FINGERPRINTS="mhfp6 mapc"

fail() { echo "ERROR: $*" >&2; exit 2; }

[[ -f run_all.sh && -f scripts/08_model_drift.py && -f scripts/08_tree_sensitivity.py ]] \
    || fail "run this from the repository root (sbatch slurm/tree_sensitivity.slurm)"
command -v uv >/dev/null \
    || fail "uv is not on PATH. Install: curl -LsSf https://astral.sh/uv/install.sh | sh"
[[ -f "environments/env_$V.txt" ]] || fail "environments/env_$V.txt is missing"
[[ -f "$MAIN" ]] || fail "$MAIN is missing"
PYTHON=$(sed -n 's/^PYTHON=//p' run_all.sh | head -n 1)
[[ -n "$PYTHON" ]] || fail "could not read the Python version (PYTHON=) from run_all.sh"

for DIR in "$OLD" "$NEW"; do
    N=$(find "$DIR" -maxdepth 1 -name '*.json.gz' 2>/dev/null | wc -l)
    [[ "$N" -gt 0 ]] || fail "$DIR holds no encoded compounds; run run_all.sh first (step 8)"
    echo "encoded   $DIR: $N targets"
done

for url in https://pypi.org/simple/scikit-learn/ https://files.pythonhosted.org/; do
    curl -sS -o /dev/null -m 30 "$url" \
        || fail "no network access to $url from $(hostname); the environment needs it"
done

if [[ "${ALLOW_DIRTY:-0}" != 1 ]]; then
    DIRTY=$(git status --porcelain --untracked-files=no -- \
        scripts/08_model_drift.py scripts/08_tree_sensitivity.py environments run_all.sh "$MAIN")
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
OUTPUTS=()
for N in $TREES; do
    OUT="results/model_drift_trees_${N}_2025.09.3_to_2025.09.4.json"
    echo
    echo "Model test with $N trees ($FINGERPRINTS)"
    # shellcheck disable=SC2086
    run "$PY" scripts/08_model_drift.py "$OLD" "$NEW" "$OUT" --trees "$N" $FINGERPRINTS
    OUTPUTS+=("$OUT")
done

echo
echo "Comparison with the model test as reported"
"$PY" scripts/08_tree_sensitivity.py "$MAIN" "$SUMMARY" "${OUTPUTS[@]}"

echo
echo "finished  $(date -u +%Y-%m-%dT%H:%M:%SZ), $(( ($(date +%s) - START) / 60 )) minutes"
echo "MD5 of the scripts and of the output files:"
md5sum scripts/08_model_drift.py scripts/08_tree_sensitivity.py "${OUTPUTS[@]}" "$SUMMARY"
