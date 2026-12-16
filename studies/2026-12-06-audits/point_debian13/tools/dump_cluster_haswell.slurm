#!/bin/bash
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_debian13/%x-%j.out
# usage: sbatch -J dump-<case> dump_cluster.slurm CHECKOUT CASE OUT_DIR
set -euo pipefail
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_CORETYPE=Haswell
python -I -c "import numpy, threadpoolctl; print([(d['internal_api'], d.get('architecture')) for d in threadpoolctl.threadpool_info()])"
echo "checkout $(git -C "$1" rev-parse --short HEAD) $(git -C "$1" status --short --untracked-files=no | wc -l) modified; case $2; $(hostname)"
SECONDS=0
xvfb-run -a python -W ignore /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_debian13/tools/dump_case_arrays.py "$1" "$2" "$3" ${4:+"$4"} > "$3.log" 2>&1
echo "exit $?; $SECONDS s"; ls -la "$3"/arrays.npz; python -c "import json,sys; d=json.load(open(sys.argv[1])); print(len(d), 'arrays')" "$3"/arrays_index.json
