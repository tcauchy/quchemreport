#!/bin/bash
# usage: sbatch -J NAME audit_in.slurm WORKTREE AUDIT_SCRIPT   (runs every snapshot case of a frozen checkout and lists the differences)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# AVX2 required (SIGILL of the VTK OpenGL context on cn05-cn08, 29/11/2026)
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
cd "$1" || exit 1
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
echo "checkout: $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified"
SECONDS=0; xvfb-run -a python -W ignore "$2" 2>&1 | grep -v pkg_resources; echo "done in $SECONDS s on $(hostname)"
