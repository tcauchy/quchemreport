#!/bin/bash
# usage: sbatch -J try-CASE try_case.slurm CASE   (runs one snapshot case of the working copy, no comparison)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/camphor/%x-%j.out
cd /home/mcadmin/quchemreport_qmckl_20261119 || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
D=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/camphor/run_$1; rm -rf "$D"
SECONDS=0
xvfb-run -a python -c "
import sys; from tests.snapshot import run_case
rc, out = run_case(sys.argv[1], sys.argv[2]); print(out); print('exit', rc)" "$1" "$D"
echo "done in $SECONDS s on $(hostname)"
