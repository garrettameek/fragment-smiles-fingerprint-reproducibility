#!/bin/bash
#SBATCH --job-name=mhfp_tag_audit
#SBATCH --partition=gpu          # beans is in the gpu partition; no --gres=gpu is requested
#SBATCH --nodelist=beans
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1        # scripts/15_tag_audit.py is serial
#SBATCH --mem=8G                 # peak not measured; the log reports it where GNU time is installed
#SBATCH --time=01:00:00          # about two minutes per release in a container
#SBATCH --output=tag_audit_%j.log  # in the folder sbatch is called from; stderr goes to the same file

# ---------------------------------------------------------------------------
# scripts/15_tag_audit.py under RDKit 2025.09.3, 2025.09.4 and 2026.09.2, on beans.
#
#   git pull
#   DRY_RUN=1 bash slurm/tag_audit.slurm    # the checks below only, on the node you are on
#   sbatch slurm/tag_audit.slurm            # from the repository root
#   squeue -u "$USER" -n mhfp_tag_audit ; tail -n 20 tag_audit_<jobid>.log
#
# The audit is also part of steps 15 and 16 of run_all.sh, which write the same three files
# to results/. This script runs it alone, in about three minutes, and writes to
# build/tag_audit/, which is not stored. The MD5 digests at the end of the log should equal
# those of results/tag_audit_*.json.
#
# The three environments are the ones of run_all.sh: build/env_<release>, installed from
# environments/env_<release>.txt with the Python version named in run_all.sh. An existing
# environment of that name is rebuilt from its file.
#
# Before the run, this script checks what it needs and stops with a message if something
# is missing: uv; the script, the input and the environment files; network access to PyPI
# from the node; and no uncommitted change to the script, the input or the environment
# files, so that the output can be tied to one commit. ALLOW_DIRTY=1 skips the last check.
#
# The log ends with the one-line summary of each release and the MD5 digest of each output
# file, for comparison with a run elsewhere. Exit status: 0 if all three releases ran.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"       # where the uv installer puts uv

RELEASES="2025.9.3 2025.9.4 2026.9.2"
SMI=data/chembl37_approved_smallmol.smi
OUT=build/tag_audit

fail() { echo "ERROR: $*" >&2; exit 2; }

[[ -f run_all.sh && -f scripts/15_tag_audit.py && -f "$SMI" ]] \
    || fail "run this from the repository root (sbatch slurm/tag_audit.slurm)"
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
    DIRTY=$(git status --porcelain --untracked-files=no -- scripts/15_tag_audit.py "$SMI" environments run_all.sh)
    [[ -z "$DIRTY" ]] || fail "uncommitted changes (commit them, or set ALLOW_DIRTY=1):"$'\n'"$DIRTY"
    git ls-files --error-unmatch scripts/15_tag_audit.py >/dev/null 2>&1 \
        || fail "scripts/15_tag_audit.py is not committed (commit it, or set ALLOW_DIRTY=1)"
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

mkdir -p "$OUT"
START=$(date +%s)
for V in $RELEASES; do
    uv venv -q --clear -p "$PYTHON" "build/env_$V"
    uv pip install -q --python "build/env_$V/bin/python" --no-deps -r "environments/env_$V.txt"
    T=$("build/env_$V/bin/python" -c "import rdkit; print(rdkit.__version__)")
    echo
    echo "RDKit $T"
    if [[ -x /usr/bin/time ]]; then
        /usr/bin/time -v "build/env_$V/bin/python" scripts/15_tag_audit.py "$SMI" "$OUT/tag_audit_$T.json"
    else
        "build/env_$V/bin/python" scripts/15_tag_audit.py "$SMI" "$OUT/tag_audit_$T.json"
    fi
done

echo
echo "finished  $(date -u +%Y-%m-%dT%H:%M:%SZ), $(( ($(date +%s) - START) / 60 )) minutes"
echo "MD5 of scripts/15_tag_audit.py and of the output files:"
md5sum scripts/15_tag_audit.py "$OUT"/tag_audit_*.json
