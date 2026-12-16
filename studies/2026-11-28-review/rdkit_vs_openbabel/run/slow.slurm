#!/bin/bash
#SBATCH -J rdkit_slow
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH -t 1:30:00
#SBATCH --exclude=cn07,cn08
#SBATCH -o slow-%j.out
cd /home/mcadmin/quchemreport_qmckl_20261119
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
tests/run_tests.sh all -m slow -q 2>&1 | tail -8
