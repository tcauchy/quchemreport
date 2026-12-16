#!/bin/bash
# usage: sbatch -J regen-<case> regen_one.slurm WORKTREE CASE   (regenerate one snapshot case, new or not)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_layout/%x-%j.out
set -euo pipefail
cd "$1"
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
echo "checkout $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified, case $2, $(hostname)"
tests/run_tests.sh --snapshots-regenerate "$2"
