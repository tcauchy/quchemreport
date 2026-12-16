#!/bin/bash
# usage: sbatch -J c2-<tag> --array=0-11 check_c2.slurm WORKTREE TAG NEW_FIELD...   (one snapshot case per task)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_completeness/commit2/%x-%A_%a.out
D=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_completeness/commit2
cd "$1" || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$PWD:/applis/cclib/lib/python3.12/site-packages OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
CASES=($(ls tests/snapshots)); c=${CASES[$SLURM_ARRAY_TASK_ID]}
echo "checkout: $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified, node $(hostname)"
R=$D/runs_$2/$c; rm -rf $R; mkdir -p $R
xvfb-run -a /applis/conda_envs/quchemreport/bin/python -W ignore $D/check_c2.py $c $R "${@:3}" 2>&1 | grep -v pkg_resources
