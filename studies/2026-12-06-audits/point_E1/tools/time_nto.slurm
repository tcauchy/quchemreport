#!/bin/bash
# usage: sbatch -J NAME time_nto.slurm CHECKOUT CASE RUN_DIR   (NTO on, grid reductions of a user's report)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E1/%x-%j.out
TOOLS=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E1/tools
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
echo "checkout: $(git -C "$1" rev-parse --short HEAD) $(git -C "$1" status --short --untracked-files=no | wc -l) modified; case $2; $(hostname)"
rm -rf "$3"; python "$TOOLS/make_config.py" "$1" "$2" on "$3" || exit 1
cd "$3" && xvfb-run -a python -W ignore "$TOOLS/time_nto.py" "$1" "$3/report.yaml" > run.log 2>&1
echo "exit $?"; sed -n '/^pair /,$p' run.log
