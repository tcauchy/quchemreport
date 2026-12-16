#!/bin/bash
# Completeness commit 2: compare_nto.py on line SLURM_ARRAY_TASK_ID of cases.txt.
# usage: sbatch --array=0-6 compare_nto.slurm
#SBATCH -J nto0001
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_completeness/cut_0001/results/nto/%x-%A_%a.out
D=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_completeness/cut_0001
read -r CASE PROGRAM ALL DEF < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $D/cases.txt)
cd /applis/quchemreport   # installed ab30d67: example.yaml, package
echo "$CASE on $(hostname), quchemreport $(git rev-parse --short HEAD)"; SECONDS=0
OMP_NUM_THREADS=4 NPROC=4 PYTHONPATH=. /applis/conda_envs/quchemreport/bin/python -I $D/compare_nto.py "$CASE" "$ALL" > $D/results/nto/$CASE.jsonl.tmp
rc=$?; grep '^ROW ' $D/results/nto/$CASE.jsonl.tmp | sed 's/^ROW //' > $D/results/nto/$CASE.jsonl
echo "rc=$rc in $SECONDS s"
