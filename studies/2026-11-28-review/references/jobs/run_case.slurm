#!/bin/bash
# usage: sbatch -w NODE -J ref_CASE_RUN jobs/run_case.slurm CASE RUN [cov]
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -t 5:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
CASE=$1; RUN=$2; REPO=/home/mcadmin/quchemreport_qmckl_20261119; R=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH
if [ "$3" = cov ]; then
  export COVERAGE_CORE=sysmon COVERAGE_PROCESS_START=${COVRC:-$R/coverage/coveragerc} PYTHONPATH=$R/coverage/startup:/home/mcadmin/outils/pylib_coverage
fi
D=$R/runs/$CASE/$RUN; rm -rf "$D"; mkdir -p "$D"
$R/tools/env_record.sh $REPO > "$D/env.txt" 2>&1
cd "$D" && xvfb-run -a python -W ignore $R/tools/snapshot_run.py $REPO $R/cases/$CASE.yaml "$D" > "$D/run.log" 2>&1
echo "exit $? on $(hostname)" | tee -a "$D/run.log"
