#!/bin/bash
# usage: sbatch -J NAME memory.slurm CHECKOUT CASE on|off RUN_DIR
# Peak memory of one report (audit point E1, commit 2: NTO grids held in data_enrichment).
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
unset PYTHONPATH
echo "checkout: $(git -C "$1" rev-parse --short HEAD) $(git -C "$1" status --short --untracked-files=no | wc -l) modified; case $2, NTO $3; $(hostname)"
rm -rf "$4"; python "$TOOLS/make_config.py" "$1" "$2" "$3" "$4" || exit 1
cd "$4" && xvfb-run -a python "$TOOLS/peak_memory.py" "$1" "$4/report.yaml" > run.log 2>&1
tail -1 run.log
grep -c "Generating NTO images" run.log | sed 's/^/NTO pairs drawn: /'
grep -m1 "Grid of step" output/*/quchemreport.log
