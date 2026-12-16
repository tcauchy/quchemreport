#!/bin/bash
#SBATCH -J rdkit_ref
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH -t 1:00:00
#SBATCH --exclude=cn07,cn08
#SBATCH -o reports-%j.out
# Acetone report with the code before (08f9220, Open Babel) and after (RDKit bonds and formula),
# on the same node, same environment and threads, to compare the .tex and the pictures.
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/rdkit_vs_openbabel/run
export PATH=/applis/conda_envs/quchemreport/bin:$PATH OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
hostname; date
for v in old new; do
  if [ $v = old ]; then CODE=/home/mcadmin/quchemreport_old_08f9220_tmp; else CODE=/home/mcadmin/quchemreport_qmckl_20261119; fi
  echo "=== $v ($CODE)"; SECONDS=0
  xvfb-run -a python -W ignore $CODE/cli.py -c acetone_$v.yaml > log_$v.txt 2>&1; echo "exit $?"
  echo "=== $v done in $SECONDS s"
done
