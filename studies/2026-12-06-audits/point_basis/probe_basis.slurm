#!/bin/bash
#SBATCH -J basis-probe
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_basis/%x-%j.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_basis
cd /home/mcadmin/quchemreport_wt_79e51fa   # frozen checkout (tests/data, helpers)
echo "checkout $(git rev-parse --short HEAD) on $(hostname)"; SECONDS=0
PYTHONDONTWRITEBYTECODE=1 /applis/conda_envs/quchemreport/bin/python $P/probe_basis.py > $P/probe_basis.tsv 2> $P/probe_basis.err
echo "rc=$? in $SECONDS s"
