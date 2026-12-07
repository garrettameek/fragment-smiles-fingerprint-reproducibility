#!/bin/bash
#SBATCH --job-name=mhfp_rooting
#SBATCH --partition=gpu          # beans is in the gpu partition; no --gres=gpu is requested
#SBATCH --nodelist=beans
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1        # scripts/11_trace_rooting.py is serial
#SBATCH --mem=8G                 # peak not measured; the log reports it where GNU time is installed
#SBATCH --time=00:30:00          # about ten seconds per release in a container
#SBATCH --output=rooting_%j.log  # in the folder sbatch is called from; stderr goes to the same file

# ---------------------------------------------------------------------------
# scripts/11_trace_rooting.py under RDKit 2025.09.4 and 2026.03.6, on beans.
#
#   git pull
#   DRY_RUN=1 bash slurm/rooting.slurm    # the checks below only, on the node you are on
#   sbatch slurm/rooting.slurm            # from the repository root
#   squeue -u "$USER" -n mhfp_rooting ; tail -n 20 rooting_<jobid>.log
#
# The same calls are part of step 11 of run_all.sh. This script runs them alone, in about a
# minute. It writes the strings of each release to build/rooting/, which is not stored, and
# the comparison to results/rooting_summary.json, which is.
#
# The two environments are the ones of run_all.sh: build/env_<release>, installed from
# environments/env_<release>.txt with the Python version named in run_all.sh. An existing
# environment of that name is rebuilt from its file.
#
# Before the run, this script checks what it needs and stops with a message if something
# is missing: uv; the script, the input and the environment files; network access to PyPI
# from the node; and no uncommitted change to the script, the input or the environment
# files, so that the output can be tied to one commit. ALLOW_DIRTY=1 skips the last check.
#
# The log ends with the summary and the MD5 digest of the script and of the output file, for
# comparison with a run elsewhere. Exit status: 0 if both releases ran and were compared.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"       # where the uv installer puts uv

RELEASES="2025.9.4 2026.3.6"
SMI=data/chembl37_approved_smallmol.smi
OUT=build/rooting
SUMMARY=results/rooting_summary.json

fail() { echo "ERROR: $*" >&2; exit 2; }

[[ -f run_all.sh && -f scripts/11_trace_rooting.py && -f "$SMI" ]] \
    || fail "run this from the repository root (sbatch slurm/rooting.slurm)"
command -v uv >/dev/null \
    || fail "uv is not on PATH. Install: curl -LsSf https://astral.sh/uv/install.sh | sh"
for V in $RELEASES; do
    [[ -f "environments/env_$V.txt" ]] || fail "environments/env_$V.txt is missing"
done
PYTHON=$(sed -n 's/^PYTHON=//p' run_all.sh | head -n 1)
[[ -n "$PYTHON" ]] || fail "could not read the Python version (PYTHON=) from run_all.sh"

for url in https://pypi.org/simple/rdkit/ https://files.pythonhosted.org/; do
    curl -sS -o /dev/null -m 30 "$url" \
        || fail "no network access to $url from $(hostname); the environments need it"
done

if [[ "${ALLOW_DIRTY:-0}" != 1 ]]; then
    DIRTY=$(git status --porcelain --untracked-files=no -- scripts/11_trace_rooting.py "$SMI" environments run_all.sh)
    [[ -z "$DIRTY" ]] || fail "uncommitted changes (commit them, or set ALLOW_DIRTY=1):"$'\n'"$DIRTY"
    git ls-files --error-unmatch scripts/11_trace_rooting.py >/dev/null 2>&1 \
        || fail "scripts/11_trace_rooting.py is not committed (commit it, or set ALLOW_DIRTY=1)"
fi

echo "commit    $(git rev-parse HEAD)"
echo "host      $(hostname)"
echo "system    $(uname -srm)"
echo "os        $(. /etc/os-release 2>/dev/null && echo "${PRETTY_NAME:-unknown}")"
echo "uv        $(uv --version)"
echo "python    $PYTHON"
echo "started   $(date -u +%Y-%m-%dT%H:%M:%SZ)"

if [[ "${DRY_RUN:-0}" == 1 ]]; then
    echo "DRY_RUN=1: the checks passed; nothing was run"
    exit 0
fi

mkdir -p "$OUT" results
START=$(date +%s)
FILES=()
for V in $RELEASES; do
    uv venv -q --clear -p "$PYTHON" "build/env_$V"
    uv pip install -q --python "build/env_$V/bin/python" --no-deps -r "environments/env_$V.txt"
    T=$("build/env_$V/bin/python" -c "import rdkit; print(rdkit.__version__)")
    echo
    echo "RDKit $T"
    if [[ -x /usr/bin/time ]]; then
        /usr/bin/time -v "build/env_$V/bin/python" scripts/11_trace_rooting.py "$SMI" "$OUT/rooting_$T.json.gz"
    else
        "build/env_$V/bin/python" scripts/11_trace_rooting.py "$SMI" "$OUT/rooting_$T.json.gz"
    fi
    FILES+=("$OUT/rooting_$T.json.gz")
done

echo
echo "comparison"
"build/env_2026.3.6/bin/python" scripts/11_trace_rooting.py --compare "${FILES[0]}" "${FILES[1]}" "$SUMMARY"

echo
echo "finished  $(date -u +%Y-%m-%dT%H:%M:%SZ), $(( ($(date +%s) - START) / 60 )) minutes"
echo "MD5 of scripts/11_trace_rooting.py and of the output file:"
md5sum scripts/11_trace_rooting.py "$SUMMARY"
