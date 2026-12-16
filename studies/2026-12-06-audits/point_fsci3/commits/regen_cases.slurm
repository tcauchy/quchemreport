#!/bin/bash
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_fsci3/commits/%x-%A_%a.out
set -euo pipefail
cd "$1"
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
mapfile -t cases < <(find tests/snapshots -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
case_name=${cases[$SLURM_ARRAY_TASK_ID]}
echo "checkout $(git rev-parse --short HEAD), case $case_name"
tests/run_tests.sh --snapshots-regenerate "$case_name"
