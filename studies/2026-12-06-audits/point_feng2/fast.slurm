#!/bin/bash
#SBATCH -J fast
#SBATCH -p general
#SBATCH -n1
#SBATCH -c4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_feng2/%x-%j.out
export PATH=/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
WT=$1; cd $WT || exit 1
echo "checkout $(git rev-parse --short HEAD) $(git status --porcelain | wc -l) modified on $(hostname)"
tests/run_tests.sh -q 2>&1 | tail -5
