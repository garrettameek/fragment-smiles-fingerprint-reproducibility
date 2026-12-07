#!/bin/bash
#SBATCH --job-name=mhfp_run_all
#SBATCH --partition=gpu          # beans is in the gpu partition; no --gres=gpu is requested
#SBATCH --nodelist=beans
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2        # run_all.sh is serial; the second core is headroom
#SBATCH --mem=30G                # enforced on beans; job 1310: largest process 5,156,420 kB resident (about 5 GB)
#SBATCH --time=24:00:00          # jobs 1308 and 1310 took 247 and 252 minutes
#SBATCH --output=run_all_%j.log  # in the folder sbatch is called from; stderr goes to the same file

# ---------------------------------------------------------------------------
# One complete run of run_all.sh on beans, from a clean checkout.
#
#   git pull
#   DRY_RUN=1 bash slurm/run_all.slurm      # the checks below only, on the node you are on
#   sbatch slurm/run_all.slurm              # from the repository root
#   squeue -u "$USER" -n mhfp_run_all ; tail -n 20 run_all_<jobid>.log
#
# Before run_all.sh starts, this script checks what the run needs and stops with a
# message if something is missing: uv, curl and git; glibc 2.28 or later (every RDKit
# wheel from 2024.09.2 on is manylinux_2_28); network access to PyPI and GitHub from the
# node (run_all.sh installs 19 environments and fetches two third-party sources); and no
# uncommitted change to a tracked file other than a built PDF, so that the
# results can be tied to one commit. ALLOW_DIRTY=1 skips the last check.
#
# It then prints the platform (for the "Software and input" paragraph of the article),
# runs run_all.sh with one thread per process, and lists the result files that differ
# from the committed ones. Where GNU time is installed, the run is wrapped in
# "/usr/bin/time -v", which prints the peak memory of the largest process ("Maximum
# resident set size") into the log.
#
# Exit status: that of run_all.sh. Where the checks on the manuscript are present, its last
# step is check_consistency.py, which exits with 1 while a \pending{} placeholder is in the manuscript. With "0 failed" and
# "0 in the article, 0 in the Supporting Information" in the last lines of the log, a
# status of 1 means placeholders only.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"       # where the uv installer puts uv

fail() { echo "ERROR: $*" >&2; exit 2; }

[[ -f run_all.sh && -d scripts && -d data ]] \
    || fail "run this from the repository root (sbatch slurm/run_all.slurm)"
for tool in uv curl git; do
    command -v "$tool" >/dev/null \
        || fail "$tool is not on PATH. uv: curl -LsSf https://astral.sh/uv/install.sh | sh"
done

GLIBC=$(getconf GNU_LIBC_VERSION 2>/dev/null | awk '{print $2}')
[[ -n "$GLIBC" ]] || fail "could not read the glibc version (getconf GNU_LIBC_VERSION)"
[[ "$(printf '%s\n' 2.28 "$GLIBC" | sort -V | head -n 1)" == 2.28 ]] \
    || fail "glibc $GLIBC is older than 2.28; the RDKit wheels from 2024.09.2 on will not install"

for url in https://pypi.org/simple/rdkit/ https://files.pythonhosted.org/ https://github.com/rdkit/benchmarking_platform \
           https://raw.githubusercontent.com/reymond-group/map4/ea88e77605f7dc9517b3cb769a7c535413b81823/map4/map4.py; do
    curl -sS -o /dev/null -m 30 "$url" \
        || fail "no network access to $url from $(hostname); run_all.sh needs it"
done

if [[ "${ALLOW_DIRTY:-0}" != 1 ]]; then
    DIRTY=$(git status --porcelain --untracked-files=no -- . ':(exclude)manuscript/*.pdf')
    [[ -z "$DIRTY" ]] || fail "uncommitted changes (commit them, or set ALLOW_DIRTY=1):"$'\n'"$DIRTY"
fi

echo "commit    $(git rev-parse HEAD)"
echo "host      $(hostname)"
echo "system    $(uname -srm)"
echo "os        $(. /etc/os-release 2>/dev/null && echo "${PRETTY_NAME:-unknown}")"
echo "glibc     $GLIBC"
echo "cpu       $(grep -m 1 'model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2 | sed 's/^ //')"
echo "uv        $(uv --version)"
echo "started   $(date -u +%Y-%m-%dT%H:%M:%SZ)"

if [[ "${DRY_RUN:-0}" == 1 ]]; then
    echo "DRY_RUN=1: the checks passed; run_all.sh was not started"
    exit 0
fi

# One thread per process, so that the numerical libraries add in the same order on every run.
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

START=$(date +%s)
STATUS=0
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v bash run_all.sh || STATUS=$?
else
    bash run_all.sh || STATUS=$?
fi

echo
echo "finished  $(date -u +%Y-%m-%dT%H:%M:%SZ), $(( ($(date +%s) - START) / 60 )) minutes, run_all.sh exit status $STATUS"
echo "files that differ from commit $(git rev-parse --short HEAD) (none listed means the run reproduced them):"
git status --short -- results manuscript/tables manuscript/figures
exit "$STATUS"
