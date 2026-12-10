#!/bin/bash
# usage: sbatch -J red-CASE-kK run.slurm CHECKOUT CASE K   (one report of the grid-reduction study)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --constraint=avx2
#SBATCH -t 6:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/studies/2026-12-09-grid-reduction/runs/%x-%j.out
S=/home/mcadmin/quchemreport_qmckl_20261119/studies/2026-12-09-grid-reduction
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
R=$S/runs/$2_k$3
echo "checkout: $(git -C "$1" rev-parse --short HEAD) $(git -C "$1" status --short --untracked-files=no | wc -l) modified; case $2, k=$3; $(hostname)"
rm -rf "$R"; python "$S/tools/make_config.py" "$1" "$2" "$3" "$R" || exit 1
cd "$R" && xvfb-run -a python -W ignore "$S/tools/run_case.py" "$1" "$R/report.yaml" "$R" > run.log 2>&1
echo "exit $?"; tail -n 1 run.log
