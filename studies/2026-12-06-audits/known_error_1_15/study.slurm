#!/bin/bash
# usage: sbatch study.slurm WORKTREE   (known error 1.15 study, 15/12/2026)
#SBATCH -J ke115-study
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 6:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/known_error_1_15_20261215/%x-%j.out
S=/home/mcadmin/quchemreport_qmckl_20261119/validation/known_error_1_15_20261215
cd "$1" || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$PWD:/applis/cclib/lib/python3.12/site-packages OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
echo "checkout $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified on $(hostname)"
SECONDS=0; python -W ignore $S/study.py $S/study_$SLURM_JOB_ID.tsv 10; echo "done in $SECONDS s"
