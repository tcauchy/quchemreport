#!/bin/bash
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_debian13/%x-%j.out
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_debian13
for c in o2_g09:o2_g09_run1 hcfclbr_g09:hcfclbr_g09; do
  echo "== ${c%%:*} (A = cluster, B = office)"
  python -I $P/tools/compare_arrays.py $P/cluster_9e549c1/${c%%:*}/arrays.npz $P/office_9e549c1/qcr_debian13_dump/${c##*:}/arrays.npz
done
