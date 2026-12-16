#!/bin/bash
# Point "solvent" (04/12/2026): runs measure_solvent.py on the quchemreport working copy (code = be3cc09).
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_solvent/%x-%j.out
cd /home/mcadmin/quchemreport_qmckl_20261119 || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$PWD:/applis/cclib/lib/python3.12/site-packages OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
echo "checkout: $(git rev-parse --short HEAD), node $(hostname)"
python -W ignore validation/revue_complete_20261128/point_solvent/measure_solvent.py 2>&1 | grep -v pkg_resources
