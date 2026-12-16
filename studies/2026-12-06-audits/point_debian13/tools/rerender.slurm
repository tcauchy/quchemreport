#!/bin/bash
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_debian13/%x-%j.out
# usage: sbatch -J rerender-<case> rerender.slurm CHECKOUT CASE OTHER_RUN_DIR OUT_DIR
set -euo pipefail
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
echo "checkout $(git -C "$1" rev-parse --short HEAD) $(git -C "$1" status --short --untracked-files=no | wc -l) modified; case $2; $(hostname)"
xvfb-run -a python -W ignore /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_debian13/tools/rerender_with_office.py "$@" > "$4.log" 2>&1
echo "exit $?"; grep GRAFT "$4.log"
xvfb-run -a python -c "import vtk; w=vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.Render(); print(w.ReportCapabilities())" 2>&1 | grep -i -E 'renderer|version|vendor' | head -5
