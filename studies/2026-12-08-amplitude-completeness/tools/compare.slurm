#!/bin/bash
# Point 2b, part 2: compare.py on the case of line SLURM_ARRAY_TASK_ID of cases.txt (comments skipped).
# usage: sbatch --array=0-10 compare.slurm
#SBATCH -J p2b-cmp
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --constraint=avx2
#SBATCH -t 12:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_2b/results/%x-%A_%a.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_2b
read -r CASE PROGRAM ALL DEF < <(grep -v '^#' $P/cases.txt | sed -n "$((SLURM_ARRAY_TASK_ID+1))p")
cd /home/mcadmin/quchemreport_qmckl_20261119   # example.yaml, package
abs() { case $1 in /*) echo $1;; *) echo $P/$1;; esac; }
echo "$CASE on $(hostname)"; SECONDS=0
OMP_NUM_THREADS=4 NPROC=4 PYTHONPATH=. /applis/conda_envs/quchemreport/bin/python $P/compare.py "$CASE" "$(abs $ALL)" "$PROGRAM" "$(abs $DEF)" > $P/results/$CASE.jsonl
echo "rc=$? in $SECONDS s"
