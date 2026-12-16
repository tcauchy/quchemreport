#!/bin/bash
# usage: sbatch --array=0-8 check_snapshots.slurm WORKTREE   (one snapshot case per task)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/../audits_20261206/point_E4/snapshots/check-%A_%a.out
D=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/snapshots
cd "$1" || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$PWD:/applis/cclib/lib/python3.12/site-packages OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
CASES=($(ls tests/snapshots)); c=${CASES[$SLURM_ARRAY_TASK_ID]}
echo "checkout: $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified, node $(hostname)"
rm -rf $D/runs/$c; xvfb-run -a /applis/conda_envs/quchemreport/bin/python -W ignore $D/check_snapshots.py $c $D/runs/$c 2>&1 | grep -v pkg_resources
