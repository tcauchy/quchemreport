#!/bin/bash
# Point TDA/ORCA: compare_tda.py on line SLURM_ARRAY_TASK_ID of cases.txt. usage: sbatch --array=0-8 compare_tda.slurm
#SBATCH -J tda-cmp
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --constraint=avx2
#SBATCH -t 4:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_tda/results/%x-%A_%a.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_tda
read -r CASE PROGRAM LOG < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $P/cases.txt)
cd /applis/quchemreport   # installed ab30d67: example.yaml, package
echo "$CASE on $(hostname), quchemreport $(git rev-parse --short HEAD)"; SECONDS=0
OMP_NUM_THREADS=4 NPROC=4 /applis/conda_envs/quchemreport/bin/python -I $P/compare_tda.py "$CASE" "$P/$LOG" "$PROGRAM" > $P/results/$CASE.jsonl.tmp
rc=$?; grep '^ROW ' $P/results/$CASE.jsonl.tmp | sed 's/^ROW //' > $P/results/$CASE.jsonl
echo "rc=$rc in $SECONDS s"
