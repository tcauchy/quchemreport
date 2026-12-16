#!/bin/bash
# Point A3 (06/12/2026): biphenyl (twisted minimum, TD, planar and perpendicular frozen torsions, TD planar):
# conformational chirality and its torsion barriers, run with regenerate.sh (logs kept here).
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 4:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A3/%x-%j.out
export PATH=/usr/bin:$PATH
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A3/biphenyl
./regenerate.sh gaussian/biphenyl
echo "done on $(hostname)"
