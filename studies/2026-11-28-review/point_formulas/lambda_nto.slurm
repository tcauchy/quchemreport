#!/bin/bash
# F4 / F6: lambda_nto.py on line SLURM_ARRAY_TASK_ID of cases.txt (case program all-printed-log). sbatch --array=0-10
#SBATCH -J lam-nto
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --constraint=avx2
#SBATCH -t 12:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_formulas/results/%x-%A_%a.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_formulas
read -r CASE PROGRAM LOG < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $P/cases.txt)
cd /home/mcadmin/quchemreport_qmckl_20261119
echo "$CASE on $(hostname), code $(git rev-parse --short HEAD)"; SECONDS=0
OMP_NUM_THREADS=4 NPROC=4 PYTHONPATH=. /applis/conda_envs/quchemreport/bin/python $P/lambda_nto.py "$CASE" "$LOG" "$PROGRAM" > $P/results/$CASE.jsonl
echo "rc=$? in $SECONDS s"
