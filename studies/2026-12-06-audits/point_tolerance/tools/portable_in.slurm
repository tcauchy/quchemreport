#!/bin/bash
# usage: sbatch slow_in.slurm WORKTREE   (slow tests, incl. snapshots, of a frozen checkout)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# AVX2 required: on cn05-cn08 (no AVX2) a library of the conda env dies with SIGILL (return code -4; job 60355, 29/11/2026)
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
cd "$1" || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
echo "checkout: $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified"
# Full pytest output kept beside the summary (%x-%j.full.log): on 03/12/2026 job 61112 gave "9 failed"
# with only the last 6 lines kept, and the failures had to be re-run to be read (job 61314). -rfEs lists
# every failure, error and skip; with --tb=short each assertion message (first 30 differences) is kept.
FULL=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.full.log
SECONDS=0; tests/run_tests.sh all -q -rfEs --tb=short -m slow -k test_report_matches_its_snapshot 2>&1 | grep -v pkg_resources > "$FULL"
grep -E '^(FAILED|ERROR|SKIPPED)' "$FULL"; tail -3 "$FULL"; echo "full output: $FULL"; echo "done in $SECONDS s on $(hostname)"
