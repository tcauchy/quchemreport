#!/bin/bash
# usage: sbatch -J NAME rss_by_stage.slurm CHECKOUT YAML RUN_DIR LOG_PATH
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --constraint=avx2
#SBATCH -t 6:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_memory/%x-%j.out
TOOLS=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_memory/tools
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
echo "checkout: $(git -C "$1" rev-parse --short HEAD) $(git -C "$1" status --short --untracked-files=no | wc -l) modified; $2; $(hostname)"
rm -rf "$3"; mkdir -p "$3" && cd "$3" || exit 1
xvfb-run -a python "$TOOLS/rss_by_stage.py" "$1" "$2" "$4" > run.log 2>&1
sed -n '/^exit /,$p' run.log
